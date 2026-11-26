"""Opt-in checks executing the relocated native admission and C search."""

import os
import unittest

from v2.execution.budget import Budget, BudgetExhaustedError
from v2.portfolio import PortfolioConfig, factorize_bounded
from v2.qs.auto import admit, run
from v2.qs.defaults import default_siqs_config
from v2.tests.test_native_siqs_delivery import FIXTURES


@unittest.skipUnless(
    os.environ.get("FACTOR_QS_AUTO_NATIVE") == "1", "selected native builds"
)
class NativeAutomaticQSTests(unittest.TestCase):
    def test_all_recipe_groups_load_before_mathematical_setup(self):
        for n, *_ in FIXTURES:
            with (
                self.subTest(digits=len(str(n))),
                Budget(seconds=10, rss_bytes=8 * 2**30) as budget,
            ):
                admitted, reason = admit(
                    n, default_siqs_config(n), budget, seed=104729
                )
                self.assertIsNone(reason)
                owner, selected = admitted
                try:
                    self.assertEqual(owner.context, owner.ffi.NULL)
                    owner.prepare()
                    self.assertGreater(owner.snapshot()["factor_base_size"], 0)
                    self.assertEqual(owner.config, selected.config)
                finally:
                    owner.close()

    def test_balanced_60_70_80_use_c_and_reconstruct(self):
        for n, digits, *_ in FIXTURES[:3]:
            config = PortfolioConfig(
                trial_bound=2,
                rho_attempts=0,
                pm1_attempts=0,
                ecm_tiers=(),
                ecm_kernel="python",
                siqs=default_siqs_config(n),
            )
            with self.subTest(digits=digits):
                result = factorize_bounded(
                    n,
                    seed=104729,
                    config=config,
                    ecm_executor=None,
                    budget=Budget(
                        seconds=45, cpu_seconds=400, rss_bytes=8 * 2**30
                    ),
                )
                self.assertTrue(result.result.complete, result.reason)
                self.assertEqual(result.result.reconstruct(), n)
                self.assertTrue(
                    result.qs_execution["backend"].startswith("native-siqs-")
                )
                self.assertGreater(
                    result.qs_execution["stats"]["positions"], 0
                )
                self.assertGreaterEqual(
                    result.work_used, result.qs_execution["stats"]["positions"]
                )

    def test_actual_native_stop_joins_and_retains_paid_positions(self):
        n = FIXTURES[2][0]
        with Budget(seconds=10, rss_bytes=8 * 2**30) as budget:
            admitted, reason = admit(
                n, default_siqs_config(n), budget, seed=104729
            )
            self.assertIsNone(reason)
            owner, selected = admitted
            budget.cancelled = lambda: owner.snapshot()["blocks"] > 0
            receipt = {}
            with self.assertRaises(BudgetExhaustedError):
                run(owner, selected, budget, receipt)
            self.assertIsNone(owner.lib)
            self.assertEqual(owner.context, owner.ffi.NULL)
            self.assertTrue(receipt["collection_discarded"])
            self.assertGreater(receipt["stats"]["positions"], 0)
            self.assertEqual(budget.used, receipt["stats"]["positions"])


if __name__ == "__main__":
    unittest.main()
