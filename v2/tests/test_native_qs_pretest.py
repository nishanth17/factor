"""Check the explicit ECM-only allowance at actual native SIQS admission."""

import os
import unittest
from dataclasses import replace
from unittest.mock import Mock, patch

from v2.execution.allocation import (
    CHILD_61_PRETEST,
    SHORT_CHILD_PRETEST,
    ECMAllocation,
    HandoffRequiredError,
)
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

    def test_short_child_scope_requires_a_loaded_recipe(self):
        child = 10**46 + 3
        original = child * 17
        policy = ECMAllocation(mode=SHORT_CHILD_PRETEST, pretest_work=0)
        config = PortfolioConfig(siqs=default_siqs_config(MODULUS))
        current = {"n": child}
        selector = NativeSIQSPretest(policy, original=original)
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch(
                "v2.execution.native_qs_pretest.admit",
                return_value=(None, "native-unavailable"),
            ) as admit,
        ):
            self.assertEqual(
                selector.for_stage("ecm", {"n": original}, config, budget),
                (budget, None),
            )
            self.assertEqual(
                selector.for_stage("ecm", current, config, budget),
                (budget, "native-unavailable"),
            )
            self.assertEqual(
                selector.for_stage("ecm", current, config, budget),
                (budget, None),
            )
            admit.assert_called_once_with(
                child, config.siqs, budget, seed=0, short_child=True
            )

    def test_61_digit_scope_requires_a_proper_child(self):
        child = 10**60 + 3
        original = child * 17
        policy = ECMAllocation(mode=CHILD_61_PRETEST, pretest_work=100)
        config = PortfolioConfig(siqs=default_siqs_config(MODULUS))
        parent_selector = NativeSIQSPretest(policy, original=child)
        child_selector = NativeSIQSPretest(policy, original=original)
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch(
                "v2.execution.native_qs_pretest.admit",
                return_value=(None, "native-unavailable"),
            ) as admit,
        ):
            self.assertEqual(
                parent_selector.for_stage("ecm", {"n": child}, config, budget),
                (budget, None),
            )
            self.assertEqual(
                child_selector.for_stage(
                    "ecm", {"n": 10**46 + 3}, config, budget
                ),
                (budget, None),
            )
            self.assertEqual(
                child_selector.for_stage("ecm", {"n": child}, config, budget),
                (budget, "native-unavailable"),
            )
            admit.assert_called_once_with(
                child, config.siqs, budget, seed=0, short_child=True
            )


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

    def test_explicit_short_native_child_preserves_the_root_scope(self):
        from v2.ecm.reference_native.build import BUILD
        from v2.ecm.reference_native.executor import ReferenceECMExecutor

        if not (BUILD / "manifest.json").is_file():
            self.skipTest("reference native ECM build")
        original = 681585213484875012025291542535594242233184263184310483531703
        child = 50386630834812458981626212171242953361439117199
        seed = 20261125230447
        config = replace(
            PortfolioConfig().for_input(original),
            ecm_kernel="python",
            allocation=ECMAllocation(
                mode=SHORT_CHILD_PRETEST, pretest_work=0, pretest_seconds=0
            ),
        )
        executor = ReferenceECMExecutor(
            seed=seed, paired_tiers=((10000, 554000, 630),), stage_one="prac"
        )
        with Budget(seconds=8, cpu_seconds=48, rss_bytes=2 * 2**30) as budget:
            run = factorize_bounded(
                original,
                seed=seed,
                config=config,
                budget=budget,
                ecm_executor=executor,
            )
        self.assertTrue(run.result.complete, run.reason)
        self.assertEqual(run.result.reconstruct(), original)
        self.assertEqual(run.qs_execution["recipe"], "47")
        self.assertEqual(run.qs_execution["threads"], 4)
        handoffs = [
            (event["n"], event["outcome"])
            for event in run.events
            if event["stage"] == "handoff"
        ]
        self.assertEqual(handoffs, [(child, "pretest_wall")])

    def test_61_digit_native_child_after_full_ecm(self):
        from v2.ecm.reference_native.build import BUILD
        from v2.ecm.reference_native.executor import ReferenceECMExecutor

        if not (BUILD / "manifest.json").is_file():
            self.skipTest("reference native ECM build")
        factors = (
            9723791474494591841,
            795178438466920385435123370583,
            7593447676014198261149762730889,
        )
        child = factors[1] * factors[2]
        original = factors[0] * child
        seed = 20261126121023
        config = replace(
            PortfolioConfig().for_input(original),
            ecm_kernel="python",
            allocation=ECMAllocation(
                mode=CHILD_61_PRETEST, pretest_work=2**60
            ),
        )
        executor = ReferenceECMExecutor(
            seed=seed, paired_tiers=((10000, 554000, 630),), stage_one="prac"
        )
        with Budget(seconds=12, cpu_seconds=60, rss_bytes=2 * 2**30) as budget:
            run = factorize_bounded(
                original,
                seed=seed,
                config=config,
                budget=budget,
                ecm_executor=executor,
            )
        self.assertTrue(run.result.complete, run.reason)
        self.assertEqual(run.result.reconstruct(), original)
        self.assertEqual(
            {factor.value for factor in run.result.factors}, set(factors)
        )
        self.assertEqual(run.qs_execution["recipe"], "61")
        self.assertEqual(run.qs_execution["threads"], 4)
        handoffs = [
            (event["n"], event["outcome"])
            for event in run.events
            if event["stage"] == "handoff"
        ]
        self.assertEqual(handoffs, [(child, "schedule_exhausted")])
