"""Preserve the normal portfolio and checkpoint contracts with explicit ECM."""

import unittest
from unittest.mock import patch

from v2.ecm.reference_native.build import BUILD
from v2.ecm.reference_native.executor import ReferenceECMExecutor
from v2.ecm.reference_native.owner import NativeECM
from v2.execution.allocation import (
    ECMAllocation,
    HandoffRequiredError,
    PretestBudget,
)
from v2.execution.budget import Budget
from v2.portfolio import PortfolioConfig, factorize_bounded

CONFIG = PortfolioConfig(
    trial_bound=2,
    pm1_attempts=0,
    rho_attempts=0,
    siqs=None,
    ecm_tiers=((11, 47, 8), (29, 181, 8)),
    ecm_kernel="python",
)
COMPOSITE = 137 * 1_000_003


class ReferencePortfolioAdmissionTests(unittest.TestCase):
    def test_earlier_completion_does_not_load_reference_build(self):
        with (
            Budget(seconds=5, cpu_seconds=5, rss_bytes=256 * 2**20) as budget,
            patch(
                "v2.ecm.reference_native.owner._build",
                side_effect=AssertionError("early reference preparation"),
            ),
        ):
            run = factorize_bounded(
                97,
                config=CONFIG,
                budget=budget,
                ecm_executor=ReferenceECMExecutor(seed=9),
            )
        self.assertEqual(run.result.reconstruct(), 97)
        self.assertTrue(run.result.complete)


@unittest.skipUnless((BUILD / "manifest.json").is_file(), "native ECM build")
class NativeReferencePortfolioTests(unittest.TestCase):
    def factorize(self, **options):
        with Budget(seconds=5, cpu_seconds=5, rss_bytes=256 * 2**20) as budget:
            return factorize_bounded(
                COMPOSITE,
                config=CONFIG,
                budget=budget,
                ecm_executor=ReferenceECMExecutor(seed=9),
                **options,
            )

    def test_explicit_factorization_and_actual_receipt(self):
        run = self.factorize()
        self.assertEqual(run.result.reconstruct(), COMPOSITE)
        self.assertTrue(run.result.complete)
        self.assertEqual(run.ecm_execution["backend"], "reference-native")
        self.assertGreater(run.ecm_execution["native_entries"], 0)

    def test_pretest_work_boundary_charges_every_action(self):
        with Budget(seconds=5, cpu_seconds=5, rss_bytes=256 * 2**20) as budget:
            allocation = ECMAllocation(mode="pretest", pretest_work=12)
            ledger = PretestBudget(budget, allocation, fallback=True)
            with NativeECM(1000, 10_000, ledger) as owner:
                with self.assertRaisesRegex(
                    HandoffRequiredError, "pretest_work"
                ):
                    owner.run(COMPOSITE, [42], ledger)
                self.assertEqual(budget.used, 12)

    def test_budget_stop_and_portfolio_resume_preserve_native_history(self):
        original = NativeECM._run

        def stop_after_native_work(owner, n, stream, budget, *args):
            initial_work = budget.used
            budget.cancelled = lambda: budget.used > initial_work
            return original(owner, n, stream, budget, *args)

        with patch.object(NativeECM, "_run", stop_after_native_work):
            stopped = self.factorize()
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(stopped.result.reconstruct(), COMPOSITE)
        completed = self.factorize(checkpoint=stopped.checkpoint)
        self.assertEqual(
            completed.ecm_execution["backend"], "reference-native"
        )
        self.assertEqual(completed.result, self.factorize().result)
