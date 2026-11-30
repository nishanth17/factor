"""Check the explicit late ECM policy at the tail's resume boundaries."""

import unittest
from unittest.mock import patch

from v2.ecm.reference_native import late_child_tail
from v2.ecm.reference_native.build import build_directory
from v2.ecm.reference_native.owner import NativeECM, SearchResult
from v2.ecm.workers import WorkerRun
from v2.execution.allocation import (
    LATE_CHILD_REFERENCE_ECM_TAIL,
    ECMAllocation,
)
from v2.execution.budget import Budget, BudgetExhaustedError
from v2.portfolio import PortfolioConfig, factorize_bounded

ROOT = int(
    "5114325834597130075568127604605450476435"
    "22707967070414036642466047107508787143584"
)
CHILD = int(
    "2719460308510469880236583080549946016481"
    "21228925828661538966770073525548681"
)
FACTOR = 12177314165064763271841989
SEED = 10118797823596343935
LINEAGE = f"{ROOT}/{CHILD}/1"
CONFIG = PortfolioConfig(
    allocation=ECMAllocation(
        mode=LATE_CHILD_REFERENCE_ECM_TAIL, pretest_work=0, pretest_seconds=0
    )
)


class LateECMTailTests(unittest.TestCase):
    def test_prefix_hit_bypasses_tail_preparation(self):
        expected = WorkerRun(FACTOR, "factor", None, {"ecm_execution": {}})
        with (
            Budget(seconds=5) as budget,
            patch.object(
                late_child_tail.late_child, "run", return_value=expected
            ),
            patch.object(late_child_tail, "NativeECM") as build,
        ):
            result = late_child_tail.run(
                CHILD,
                config=CONFIG,
                budget=budget,
                seed=SEED,
                lineage=LINEAGE,
                checkpoint=None,
            )
        self.assertEqual(result.divisor, FACTOR)
        self.assertNotIn("extension", result.stats["ecm_execution"])
        build.assert_not_called()

    def test_budget_stop_before_open_saves_the_exhausted_prefix(self):
        compiled = {"library_sha256": "0" * 64}
        expected = WorkerRun(
            None,
            "curves_exhausted",
            None,
            {"ecm_execution": {"build": compiled}},
        )
        with (
            Budget(seconds=5) as budget,
            patch.object(
                late_child_tail.late_child, "run", return_value=expected
            ),
            patch.object(
                late_child_tail,
                "NativeECM",
                side_effect=BudgetExhaustedError("cancelled"),
            ),
        ):
            stopped = late_child_tail.run(
                CHILD,
                config=CONFIG,
                budget=budget,
                seed=SEED,
                lineage=LINEAGE,
                checkpoint=None,
            )
        self.assertEqual(stopped.reason, "cancelled")
        self.assertIsNone(stopped.checkpoint["payload"]["search"])

        with (
            Budget(seconds=5) as budget,
            patch.object(late_child_tail.late_child, "run") as prefix,
            patch.object(late_child_tail, "NativeECM") as build,
        ):
            with self.assertRaisesRegex(ValueError, "tail checkpoint"):
                late_child_tail.run(
                    CHILD,
                    config=CONFIG,
                    budget=budget,
                    seed=SEED + 1,
                    lineage=LINEAGE,
                    checkpoint=stopped.checkpoint,
                )
            build.assert_not_called()
            owner = build.return_value.__enter__.return_value
            owner.run.return_value = SearchResult(
                None, CHILD, 16, 0, None, "curves_exhausted"
            )
            owner.entries = owner.discarded_actions = owner.peak_workers = 0
            resumed = late_child_tail.run(
                CHILD,
                config=CONFIG,
                budget=budget,
                seed=SEED,
                lineage=LINEAGE,
                checkpoint=stopped.checkpoint,
            )
            prefix.assert_not_called()
        self.assertEqual(resumed.reason, "curves_exhausted")
        self.assertEqual(resumed.stats["ecm_execution"]["build"], compiled)
        self.assertIsNone(resumed.checkpoint)


@unittest.skipUnless(
    all(
        (
            build_directory(arm64_prac=True, polynomial=wide) / "manifest.json"
        ).is_file()
        for wide in (False, True)
    ),
    "ordinary ARM64 reference ECM images",
)
class NativeLateECMTailTests(unittest.TestCase):
    def test_portfolio_resumes_the_real_late_stage_two_factor(self):
        def interrupt_tail(b1, b2, budget, **options):
            started = budget.used
            budget.cancelled = lambda: budget.used > started + 8_000
            return NativeECM(b1, b2, budget, **options)

        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch.object(late_child_tail, "NativeECM", interrupt_tail),
        ):
            stopped = factorize_bounded(
                ROOT, config=CONFIG, budget=budget, seed=SEED
            )
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(stopped.result.reconstruct(), ROOT)
        current = stopped.checkpoint["payload"]["state"]["current"]
        self.assertEqual(current["n"], CHILD)
        checkpoint = current["worker_checkpoint"]
        self.assertEqual(checkpoint["version"], late_child_tail.VERSION)
        search = checkpoint["payload"]["search"]
        self.assertEqual(
            search["payload"]["identity"]["polynomial_codec"],
            late_child_tail.CODEC,
        )

        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch.object(late_child_tail.late_child, "run") as prefix,
        ):
            resumed = factorize_bounded(
                ROOT, budget=budget, checkpoint=stopped.checkpoint
            )
            prefix.assert_not_called()
        self.assertTrue(resumed.result.complete)
        self.assertEqual(resumed.result.reconstruct(), ROOT)
        self.assertIn(FACTOR, {f.value for f in resumed.result.factors})
        final = [
            job for job in resumed.ecm_execution["jobs"] if job["n"] == CHILD
        ][-1]
        self.assertTrue(
            all(
                tier["progress"] == "saved" for tier in final["tier_decisions"]
            )
        )
        self.assertEqual(final["extension"]["factor_stage"], 2)
        self.assertEqual(final["extension"]["completed"], 10)
