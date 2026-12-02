"""Validate the explicit 100-digit ECM extension and its saved grant."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

from v2.ecm.reference_native import wide_descendant
from v2.ecm.reference_native.build import build_directory
from v2.ecm.reference_native.executor import ReferenceECMExecutor
from v2.ecm.reference_native.owner import NativeECM
from v2.ecm.workers import WorkerRun
from v2.execution.allocation import (
    WIDE_100_DESCENDANT_PRETEST,
    ECMAllocation,
    PretestBudget,
)
from v2.execution.budget import Budget, BudgetExhaustedError
from v2.execution.portfolio_config import PortfolioConfig
from v2.portfolio import factorize_bounded
from v2.qs import auto

ROOT = int(
    "72049287442672871483796435697893727562187653185086"
    "66888445014534191993704647191701300108717019708693"
)
CHILD = int(
    "7036058425244752631195416347063008140812804480"
    "974901612497614600873333123021957"
)
DIVISOR = 5450462997734505269
SEED = 12907938291675624597
LINEAGE = f"{ROOT}/{CHILD}/1"
MODE = WIDE_100_DESCENDANT_PRETEST
CONFIG = PortfolioConfig(
    allocation=ECMAllocation(mode=MODE, pretest_work=2**60)
)


class WideDescendantTests(unittest.TestCase):
    def test_resume_retains_paid_pretest_ceiling(self):
        reference = ReferenceECMExecutor(
            seed=SEED, workers=4, stage_one="prac-arm64"
        )
        policy = ECMAllocation(mode=MODE, pretest_work=10)
        config = PortfolioConfig(
            allocation=policy, ecm_tiers=wide_descendant.TIERS
        )
        prefix = WorkerRun(
            None,
            "curves_exhausted",
            None,
            {"ecm_execution": {"build": {"library_sha256": "0" * 64}}},
        )

        def pause(_, __, budget, **options):
            budget.consume(7)
            raise BudgetExhaustedError("cancelled")

        with (
            Budget() as root,
            patch.object(reference, "run", return_value=prefix),
            patch.object(wide_descendant, "NativeECM", pause),
        ):
            stopped = wide_descendant.run(
                CHILD,
                config=config,
                budget=PretestBudget(root, policy, fallback=True),
                lineage=LINEAGE,
                checkpoint=None,
                reference=reference,
                include=True,
            )
            self.assertEqual(root.used, 7)
            paid = root.charges()

        def require_four(_, __, budget, **options):
            budget.consume(4)
            self.fail("Resume enlarged the original cofactor's grant.")

        with (
            Budget() as resumed,
            patch.object(reference, "run") as prefix_run,
            patch.object(wide_descendant, "NativeECM", require_four),
        ):
            resumed.restore_charges(
                work=paid["work"], wall=paid["wall"], cpu=paid["cpu"]
            )
            output = wide_descendant.run(
                CHILD,
                config=config,
                budget=resumed,
                lineage=LINEAGE,
                checkpoint=stopped.checkpoint,
                reference=reference,
                include=False,
            )
            prefix_run.assert_not_called()
            self.assertEqual(resumed.used, 7)

        self.assertEqual(output.reason, "pretest_work")
        self.assertTrue(output.stats["pretest_handoff"])
        self.assertIsNone(output.checkpoint)


@unittest.skipUnless(
    all(
        (
            build_directory(arm64_prac=True, polynomial=wide) / "manifest.json"
        ).is_file()
        for wide in (False, True)
    ),
    "ordinary ARM64 reference ECM images",
)
class NativeWideDescendantTests(unittest.TestCase):
    def test_resume_native_batch_after_the_paid_ordinary_prefix(self):
        reference = ReferenceECMExecutor(
            seed=SEED, workers=4, stage_one="prac-arm64"
        )

        def interrupt(b1, b2, budget, **options):
            start = budget.used
            root = (
                budget.budget if isinstance(budget, PretestBudget) else budget
            )
            root.cancelled = lambda: root.used > start + 8_000
            return NativeECM(b1, b2, budget, **options)

        with (
            Budget(seconds=12, cpu_seconds=25) as budget,
            patch.object(wide_descendant, "NativeECM", interrupt),
        ):
            stopped = factorize_bounded(
                ROOT,
                config=CONFIG,
                ecm_executor=reference,
                budget=budget,
                seed=SEED,
            )
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(stopped.result.reconstruct(), ROOT)
        current = stopped.checkpoint["payload"]["state"]["current"]
        self.assertEqual(current["n"], CHILD)
        saved = current["worker_checkpoint"]
        self.assertEqual(saved["version"], wide_descendant.VERSION)
        self.assertEqual(
            saved["payload"]["search"]["payload"]["identity"][
                "polynomial_codec"
            ],
            "rns",
        )

        with (
            Budget(seconds=12, cpu_seconds=25) as budget,
            patch.object(reference, "run") as prefix,
        ):
            result = factorize_bounded(
                ROOT,
                ecm_executor=reference,
                budget=budget,
                checkpoint=stopped.checkpoint,
            )
            prefix.assert_not_called()

        self.assertTrue(result.result.complete)
        self.assertEqual(result.result.reconstruct(), ROOT)
        self.assertIn(DIVISOR, {f.value for f in result.result.factors})
        executed = [
            j for j in result.ecm_execution["jobs"] if j["n"] == CHILD
        ][-1]
        self.assertTrue(
            all(t["progress"] == "saved" for t in executed["tier_decisions"])
        )
        self.assertEqual(executed["extension"]["completed"], 5)
        self.assertEqual(executed["extension"]["factor_stage"], 2)

    def test_resume_before_native_handoff_preserves_the_seed(self):
        root = int(
            "48267364602247714267196835622105825813112541199566"
            "93333238169856827255667167713556804083497497441813"
        )
        target = int(
            "5140926072935353744760247652033748572089695388"
            "208567235591739072650413799"
        )
        divisor = 2874286853751255021698419201
        seed = 10466625144561860740
        reference = ReferenceECMExecutor(
            seed=seed, workers=4, stage_one="prac-arm64"
        )
        with (
            Budget(seconds=12, cpu_seconds=25) as budget,
            patch(
                "v2.portfolio._advance_native_qs",
                side_effect=BudgetExhaustedError("cancelled"),
            ),
        ):
            stopped = factorize_bounded(
                root,
                config=CONFIG,
                ecm_executor=reference,
                budget=budget,
                seed=seed,
            )

        current = stopped.checkpoint["payload"]["state"]["current"]
        self.assertEqual(current["stage"], "siqs")
        self.assertEqual(current["n"], target)
        self.assertNotIn("siqs_seed", current)
        calls = []

        def admit(n, config, budget, *, seed, **options):
            mode = options["off_anchor_mode"]
            calls.append((n, seed, auto._off_anchor_recipe(n, mode)))
            return (None, None), None

        factors = (divisor, target // divisor)
        with (
            Budget(seconds=12, cpu_seconds=25) as budget,
            patch.object(auto, "admit", admit),
            patch.object(
                auto, "run", return_value=SimpleNamespace(factors=factors)
            ),
            patch.object(reference, "run") as prefix,
        ):
            result = factorize_bounded(
                root,
                ecm_executor=reference,
                budget=budget,
                checkpoint=stopped.checkpoint,
            )
            prefix.assert_not_called()
        self.assertTrue(result.result.complete)
        self.assertEqual(result.result.reconstruct(), root)
        self.assertEqual(
            calls, [(target, 7529856677266843214, ("larger", 10))]
        )

        def interrupt_collection(owner, selected, budget, receipt):
            receipt.update(backend="native-siqs-neon")
            raise BudgetExhaustedError("cancelled")

        with (
            Budget(seconds=12, cpu_seconds=25) as budget,
            patch.object(auto, "admit", admit),
            patch.object(auto, "run", interrupt_collection),
        ):
            aborted = factorize_bounded(
                root,
                ecm_executor=reference,
                budget=budget,
                checkpoint=stopped.checkpoint,
            )
        self.assertTrue(aborted.qs_execution["collection_discarded"])
        with (
            Budget(seconds=12) as budget,
            self.assertRaisesRegex(ValueError, "discarded native SIQS"),
        ):
            factorize_bounded(
                root,
                ecm_executor=reference,
                budget=budget,
                checkpoint=aborted.checkpoint,
            )
