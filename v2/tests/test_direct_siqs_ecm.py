"""Check the opt-in ECM prefix at the native relation handoff."""

import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

from v2 import portfolio
from v2.ecm.reference_native import pre_siqs
from v2.ecm.reference_native.build import build_directory
from v2.ecm.reference_native.owner import NativeECM
from v2.ecm.workers import WorkerRun
from v2.execution.allocation import (
    LATE_CHILD_REFERENCE_ECM_PREPARED_72_79,
    LATE_CHILD_REFERENCE_ECM_PREPARED_600K_32K,
    ECMAllocation,
)
from v2.execution.budget import Budget, BudgetExhaustedError
from v2.execution.worker_contract import digest

PARENT = int(
    "6801126422479504448660883800267053536686"
    "7761901319917501151798933844204297831999"
)
CHILD = PARENT // 7
SEED = 7861622341892191265
FACTOR = 1960263924028071251
DEEP_STREAM = (
    "87d72298172fc51afeffd5f2f35f7d43c5531ab2cd0b45d2c4b4f8dce1b155de"
)


def config(mode=LATE_CHILD_REFERENCE_ECM_PREPARED_72_79, **kwargs):
    return portfolio.PortfolioConfig(
        allocation=ECMAllocation(
            mode=mode, pretest_work=0, pretest_seconds=0, **kwargs
        )
    )


def settled_miss():
    execution = dict(backend="reference-native", native_entries=0)
    return WorkerRun(
        None, "curves_exhausted", None, {"ecm_execution": execution}
    )


class DirectSIQSECMTests(unittest.TestCase):
    def setUp(self):
        self.assertEqual(PARENT % 7, 0)
        self.assertEqual(len(str(CHILD)), 79)
        self.enterContext(
            patch(
                "v2.execution.native_qs_pretest.admit",
                return_value=((Mock(), SimpleNamespace(digits=79)), None),
            )
        )

    def test_existing_prepared_policy_leaves_the_direct_handoff_alone(self):
        with (
            Budget() as budget,
            patch.object(pre_siqs, "run") as ecm,
            patch.object(
                portfolio,
                "_advance_native_qs",
                side_effect=BudgetExhaustedError("cancelled"),
            ) as handoff,
        ):
            result = portfolio.factorize_bounded(
                PARENT,
                config=config(LATE_CHILD_REFERENCE_ECM_PREPARED_600K_32K),
                seed=SEED,
                budget=budget,
            )
        ecm.assert_not_called()
        handoff.assert_called_once()
        self.assertEqual(result.result.reconstruct(), PARENT)
        self.assertNotIn(
            "direct_siqs_ecm",
            result.checkpoint["payload"]["state"]["current"],
        )

    def test_paid_miss_is_kept_when_native_siqs_has_not_started(self):
        miss = settled_miss()
        with (
            Budget() as budget,
            patch.object(pre_siqs, "run", return_value=miss) as ecm,
            patch.object(
                portfolio,
                "_advance_native_qs",
                side_effect=BudgetExhaustedError("cancelled"),
            ) as handoff,
        ):
            stopped = portfolio.factorize_bounded(
                PARENT, config=config(), seed=SEED, budget=budget
            )
        ecm.assert_called_once()
        handoff.assert_called_once()
        current = stopped.checkpoint["payload"]["state"]["current"]
        self.assertIs(current["direct_siqs_ecm"], True)
        self.assertNotIn("siqs_seed", current)

        with (
            Budget() as budget,
            patch.object(pre_siqs, "run") as ecm,
            patch.object(
                portfolio,
                "_advance_native_qs",
                side_effect=BudgetExhaustedError("cancelled"),
            ) as handoff,
        ):
            resumed = portfolio.factorize_bounded(
                PARENT, checkpoint=stopped.checkpoint, budget=budget
            )
        ecm.assert_not_called()
        handoff.assert_called_once()
        self.assertEqual(resumed.result.reconstruct(), PARENT)
        self.assertIn(CHILD, resumed.result.remaining)

    def test_native_siqs_trial_seed_disables_a_second_admission(self):
        miss = settled_miss()

        def stop_after_admission(state, _config, budget, rng, *_):
            state["current"]["siqs_seed"] = rng.getrandbits(63)
            raise BudgetExhaustedError("cancelled")

        with (
            Budget() as budget,
            patch.object(pre_siqs, "run", return_value=miss),
            patch.object(
                portfolio,
                "_advance_native_qs",
                side_effect=stop_after_admission,
            ),
        ):
            first = portfolio.factorize_bounded(
                PARENT, config=config(), seed=SEED, budget=budget
            )

        advance = portfolio._advance

        def observe(state, *args, **kwargs):
            current = state["current"]
            if current and current["stage"] == "siqs":
                self.assertEqual(current["n"], CHILD)
                raise BudgetExhaustedError("cancelled")
            return advance(state, *args, **kwargs)

        with (
            Budget() as budget,
            patch.object(pre_siqs, "run") as ecm,
            patch.object(portfolio, "_advance_native_qs") as native,
            patch.object(portfolio, "_advance", side_effect=observe),
        ):
            resumed = portfolio.factorize_bounded(
                PARENT, checkpoint=first.checkpoint, budget=budget
            )
        ecm.assert_not_called()
        native.assert_not_called()
        self.assertEqual(resumed.result.reconstruct(), PARENT)

    def test_explicit_python_siqs_bypasses_fresh_direct_ecm(self):
        advance = portfolio._advance

        def observe(state, *args, **kwargs):
            current = state["current"]
            if current and current["n"] == CHILD:
                if current["stage"] == "ecm":
                    portfolio._handoff(state, args[0], args[1], "pretest_work")
                    return
                if current["stage"] == "siqs":
                    raise BudgetExhaustedError("cancelled")
            return advance(state, *args, **kwargs)

        with (
            Budget() as budget,
            patch.object(pre_siqs, "run") as ecm,
            patch.object(portfolio, "_advance", side_effect=observe),
        ):
            result = portfolio.factorize_bounded(
                PARENT,
                config=config(),
                seed=SEED,
                qs_kernel="python",
                budget=budget,
            )
        ecm.assert_not_called()
        self.assertEqual(result.result.reconstruct(), PARENT)


@unittest.skipUnless(
    (build_directory(arm64_prac=True) / "manifest.json").is_file(),
    "ARM64 reference ECM build",
)
class NativeDirectSIQSECMTests(unittest.TestCase):
    def setUp(self):
        # The target's pretest admission is independent of the reference ECM
        # images. The whole-call benchmark checks the actual native SIQS owner.
        self.enterContext(
            patch(
                "v2.execution.native_qs_pretest.admit",
                return_value=((Mock(), SimpleNamespace(digits=79)), None),
            )
        )

    def test_direct_siqs_ecm_resumes_the_ordered_deep_factor(self):
        run = NativeECM.run

        def interrupt(owner, n, sigmas, budget, **kwargs):
            if n == CHILD and owner.b1 == 10_000:
                step, armed, cancelled = owner.step, False, False

                def cancel_after_publication(*args):
                    nonlocal armed, cancelled
                    status = step(*args)
                    if armed:
                        cancelled = True
                    if args[-1].completed:
                        armed = True
                    return status

                owner.step = cancel_after_publication
                budget.budget.cancelled = lambda: cancelled
            return run(owner, n, sigmas, budget, **kwargs)

        with (
            Budget(seconds=14, cpu_seconds=60) as budget,
            patch.object(NativeECM, "run", interrupt),
            patch.object(portfolio, "_advance_native_qs") as siqs,
        ):
            stopped = portfolio.factorize_bounded(
                PARENT, config=config(), seed=SEED, budget=budget
            )
        siqs.assert_not_called()
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(stopped.result.reconstruct(), PARENT)
        current = stopped.checkpoint["payload"]["state"]["current"]
        saved = current["direct_siqs_ecm"]
        self.assertEqual(current["stage"], "siqs")
        self.assertEqual(saved["version"], pre_siqs.VERSION)
        self.assertEqual(saved["payload"]["tier"], 2)
        search = saved["payload"]["search"]["payload"]
        self.assertTrue(0 < search["completed"] < 52)
        self.assertEqual(search["identity"]["stream"], DEEP_STREAM)

        def validate_resume(owner, n, sigmas, budget, **kwargs):
            if n == CHILD:
                starts = tuple(sigmas)
                self.assertEqual((owner.b1, owner.b2), (10_000, 554_000))
                self.assertEqual(digest(starts), DEEP_STREAM)
                self.assertEqual(
                    kwargs["checkpoint"], saved["payload"]["search"]
                )
                return run(owner, n, starts, budget, **kwargs)
            return run(owner, n, sigmas, budget, **kwargs)

        split = portfolio._split

        def stop_at_split(state, divisor, **kwargs):
            n = state["current"]["n"]
            split(state, divisor, **kwargs)
            if n == CHILD:
                self.assertEqual(divisor, FACTOR)
                raise BudgetExhaustedError("cancelled")

        with (
            Budget(seconds=14, cpu_seconds=60) as budget,
            patch.object(NativeECM, "run", validate_resume),
            patch.object(portfolio, "_split", stop_at_split),
        ):
            resumed = portfolio.factorize_bounded(
                PARENT, checkpoint=stopped.checkpoint, budget=budget
            )
        self.assertEqual(resumed.reason, "cancelled")
        self.assertEqual(resumed.result.reconstruct(), PARENT)
        self.assertIn(FACTOR, resumed.result.remaining)
        self.assertIn(CHILD // FACTOR, resumed.result.remaining)
        self.assertGreater(resumed.work_used, stopped.work_used)
        jobs = resumed.ecm_execution["jobs"]
        target = [r for r in jobs if r.get("boundary") == "direct-siqs"][-1]
        expected = ["saved", "saved", "factor"]
        self.assertEqual(
            [r["progress"] for r in target["tier_decisions"]], expected
        )
        self.assertEqual(target["tier_decisions"][-1]["completed"], 52)

    def test_optional_ecm_reserves_time_for_native_siqs(self):
        with (
            Budget(seconds=1, cpu_seconds=30) as budget,
            patch.object(NativeECM, "run") as ecm,
            patch.object(
                portfolio,
                "_advance_native_qs",
                side_effect=BudgetExhaustedError("cancelled"),
            ) as siqs,
        ):
            result = portfolio.factorize_bounded(
                PARENT,
                config=config(fallback_seconds=1),
                seed=SEED,
                budget=budget,
            )
        ecm.assert_not_called()
        siqs.assert_called_once()
        self.assertEqual(result.result.reconstruct(), PARENT)
        event = next(e for e in result.events if e["stage"] == "ecm_workers")
        self.assertEqual(event["outcome"], "reserved_wall")
        self.assertTrue(event["stats"]["pretest_handoff"])
