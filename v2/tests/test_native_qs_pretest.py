"""Check the explicit ECM-only allowance at actual native SIQS admission."""

import os
import unittest
from unittest.mock import Mock, patch

from v2.execution.allocation import ECMAllocation, HandoffRequiredError
from v2.execution.budget import Budget
from v2.execution.native_qs_pretest import NativeSIQSPretest
from v2.portfolio import PortfolioConfig, factorize_bounded
from v2.qs.defaults import default_siqs_config
from v2.tests.test_h3_resources import Clock, Provider
from v2.tests.test_native_siqs_delivery import FIXTURES

MODULUS = FIXTURES[0][0]


class AllocationScopeTests(unittest.TestCase):
    def test_scope_starts_at_eligible_cofactor_and_reuses_admission(self):
        clock = Clock()
        policy = ECMAllocation(
            mode="native-siqs-pretest", pretest_work=10, pretest_seconds=0.5
        )
        config = PortfolioConfig(
            ecm_tiers=((11, 47, 8),), siqs=default_siqs_config(MODULUS)
        )
        selector = NativeSIQSPretest(policy)
        current = {"n": MODULUS}
        owner = Mock()
        with (
            Budget(
                wall_clock=clock, cpu_clock=Clock(), provider=Provider()
            ) as budget,
            patch(
                "v2.execution.native_qs_pretest.admit",
                return_value=((owner, None), None),
            ) as admit,
        ):
            budget.consume(100)
            clock.value = 2
            self.assertEqual(
                selector.for_stage("pm1", current, config, budget),
                (budget, None),
            )
            self.assertEqual(
                selector.for_stage(
                    "ecm", {"n": MODULUS // 10}, config, budget
                ),
                (budget, "unsupported-input"),
            )
            ledger, selection = selector.for_stage(
                "ecm", current, config, budget
            )
            self.assertEqual(selection, "native-siqs-ready")
            self.assertEqual(
                selector.for_stage("ecm", current, config, budget),
                (ledger, None),
            )
            ledger.consume(10)
            self.assertEqual(budget.used, 110)
            with self.assertRaisesRegex(HandoffRequiredError, "pretest_work"):
                ledger.consume(1)
            clock.value = 2.51
            with self.assertRaisesRegex(HandoffRequiredError, "pretest_wall"):
                ledger.consume(0)
        owner.close.assert_called_once()
        admit.assert_called_once()


@unittest.skipUnless(
    os.environ.get("FACTOR_QS_AUTO_NATIVE") == "1", "selected native builds"
)
class NativePretestIntegrationTests(unittest.TestCase):
    def test_zero_ecm_time_hands_off_to_the_selected_native_recipe(self):
        config = PortfolioConfig(
            trial_bound=2,
            rho_attempts=0,
            pm1_attempts=0,
            ecm_tiers=((200, 7700, 10),),
            siqs=default_siqs_config(MODULUS),
            ecm_kernel="python",
            allocation=ECMAllocation(
                mode="native-siqs-pretest",
                pretest_work=10000,
                pretest_seconds=0,
            ),
        )
        with Budget(seconds=8, cpu_seconds=48, rss_bytes=8 * 2**30) as budget:
            run = factorize_bounded(
                MODULUS,
                seed=104729,
                config=config,
                budget=budget,
                ecm_executor=None,
            )
        self.assertTrue(run.result.complete, run.reason)
        self.assertEqual(run.result.reconstruct(), MODULUS)
        self.assertTrue(run.qs_execution["backend"].startswith("native-siqs-"))
        self.assertEqual(run.ecm_execution["backend"], "not-engaged")
        selections = [
            event["outcome"]
            for event in run.events
            if event["stage"] == "ecm_pretest"
        ]
        self.assertEqual(selections, ["native-siqs-ready"])
