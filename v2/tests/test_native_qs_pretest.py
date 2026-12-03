"""Check the explicit ECM-only allowance at actual native SIQS admission."""

import os
import unittest
from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import Mock, patch

from v2.execution.allocation import (
    CHILD_61_PRETEST,
    EXPANDED_CHILD_PRETEST,
    EXTENDED_RANGE_CHILD_PRETEST,
    LATE_CHILD_FALLBACK,
    LATE_CHILD_FALLBACK_10_WORKERS,
    LATE_CHILD_REFERENCE_ECM,
    LATE_CHILD_REFERENCE_ECM_CURSOR_32K,
    LATE_CHILD_REFERENCE_ECM_PADDED,
    LATE_CHILD_REFERENCE_ECM_SHORT,
    LATE_CHILD_REFERENCE_ECM_SHORT_32K,
    LATE_CHILD_REFERENCE_ECM_SUYAMA_32K,
    OFF_ANCHOR_CHILD_PRETEST,
    RANGED_CHILD_PRETEST,
    ROOT_WITH_SIZED_AND_EXTENDED_SHORT_CHILD_PRETEST,
    ROOT_WITH_SIZED_AND_SHORT_CHILD_PRETEST,
    ROOT_WITH_SIZED_CHILD_PRETEST,
    ROOT_WITH_SMALL_CHILD_PRETEST,
    SHORT_CHILD_PRETEST,
    SHORT_DESCENDANT_PRETEST,
    SIZED_CHILD_PRETEST,
    ECMAllocation,
    HandoffRequiredError,
)
from v2.execution.budget import Budget, BudgetExhaustedError
from v2.execution.native_qs_pretest import NativeSIQSPretest
from v2.portfolio import PortfolioConfig, factorize_bounded
from v2.qs.defaults import default_siqs_config
from v2.tests.test_h3_resources import Clock, Provider
from v2.tests.test_native_siqs_delivery import FIXTURES

MODULUS = FIXTURES[0][0]


class AllocationScopeTests(unittest.TestCase):
    def test_composed_root_and_smaller_child_admission(self):
        from v2.qs.auto import off_anchor_siqs_child

        root, child = 10**69 + 7, 10**56 + 9
        policy = ECMAllocation(
            mode=ROOT_WITH_SMALL_CHILD_PRETEST, pretest_work=18
        )
        config = PortfolioConfig(
            allocation=policy,
            ecm_tiers=((200, 7700, 1),),
            siqs=default_siqs_config(root),
        )
        scope = NativeSIQSPretest(policy, original=root)
        boundaries = ((48, False), (49, True), (63, True), (64, False))
        for digits, expected in boundaries:
            self.assertEqual(
                off_anchor_siqs_child(
                    10 ** (digits - 1) + 3, root, policy.mode
                ),
                expected,
            )
        self.assertFalse(off_anchor_siqs_child(child, child, policy.mode))
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch("v2.qs.native_siqs.NativeSIQS.load") as load,
            patch("v2.qs.native_siqs.recipes.validate_manifest"),
        ):
            budget.consume(100)
            ledger, route = scope.for_stage("ecm", {"n": root}, config, budget)
            self.assertEqual(route, "native-siqs-ready")
            self.assertEqual(
                load.call_args.kwargs["build_directory"].name, "numeric"
            )
            self.assertEqual(load.call_args.args[1].threads, 10)
            ledger.consume(18)
            with self.assertRaisesRegex(HandoffRequiredError, "pretest_work"):
                ledger.consume(1)

            ledger, route = scope.for_stage(
                "ecm", {"n": child}, config, budget
            )
            self.assertEqual(route, "native-siqs-ready")
            self.assertEqual(
                load.call_args.kwargs["build_directory"].name, "numeric"
            )
            self.assertEqual(load.call_args.args[1].threads, 4)
            with self.assertRaisesRegex(HandoffRequiredError, "pretest_wall"):
                ledger.consume(0)
            self.assertEqual(budget.used, 118)
            self.assertEqual(load.return_value.close.call_count, 2)
        self.assertEqual(scope.policy, policy)

    def test_composed_sized_scope_keeps_the_root_and_small_child_rules(self):
        from v2.qs.auto import off_anchor_siqs_child

        root = 10**69 + 3
        policy = ECMAllocation(
            mode=ROOT_WITH_SIZED_CHILD_PRETEST,
            pretest_work=18,
        )
        config = PortfolioConfig(
            allocation=policy,
            ecm_tiers=((200, 7700, 1),),
            siqs=default_siqs_config(root),
        )
        scope = NativeSIQSPretest(policy, original=root)
        cases = (
            (63, 0),
            (64, 48_000),
            (65, 48_000),
            (66, 118_000),
            (69, 118_000),
        )
        with (
            Budget(seconds=5) as budget,
            patch("v2.execution.native_qs_pretest.admit") as admit,
        ):
            budget.consume(100)
            for digits, work in cases:
                child = 10 ** (digits - 1) + 3
                with self.subTest(digits=digits):
                    self.assertTrue(
                        off_anchor_siqs_child(child, root, policy.mode)
                    )
                    self.assertEqual(
                        off_anchor_siqs_child(child, 10 * root, policy.mode),
                        digits == 63,
                    )
                    owner = Mock()
                    admit.return_value = (
                        (owner, SimpleNamespace(digits=digits)),
                        None,
                    )
                    ledger, route = scope.for_stage(
                        "ecm", {"n": child}, config, budget
                    )
                    self.assertEqual(route, "native-siqs-ready")
                    self.assertEqual(ledger.policy.pretest_work, 100 + work)
                    self.assertEqual(ledger.needs_wall, not work)
                    self.assertTrue(admit.call_args.kwargs["off_anchor_child"])
                    owner.close.assert_called_once()
            admit.return_value = ((Mock(), SimpleNamespace(digits=70)), None)
            ledger, route = scope.for_stage("ecm", {"n": root}, config, budget)
            self.assertEqual(route, "native-siqs-ready")
            self.assertEqual(ledger.policy.pretest_work, 118)
            self.assertFalse(admit.call_args.kwargs.get("off_anchor_child"))

    def test_short_composition_preserves_sized_children_and_parent_scope(self):
        from v2.qs.auto import off_anchor_siqs_child

        root = 10**69 + 3
        policy = ECMAllocation(
            mode=ROOT_WITH_SIZED_AND_SHORT_CHILD_PRETEST,
            pretest_work=18,
        )
        config = PortfolioConfig(
            allocation=policy,
            ecm_tiers=((200, 7700, 1),),
            siqs=default_siqs_config(root),
        )
        scope = NativeSIQSPretest(policy, original=root)

        with (
            Budget(seconds=5) as budget,
            patch("v2.qs.native_siqs.NativeSIQS.load") as load,
            patch("v2.qs.native_siqs.recipes.validate_manifest"),
        ):
            budget.consume(100)
            for digits in (41, 46, 47, 48):
                child = 10 ** (digits - 1) + 3
                with self.subTest(digits=digits):
                    self.assertFalse(
                        off_anchor_siqs_child(
                            child, root, ROOT_WITH_SIZED_CHILD_PRETEST
                        )
                    )
                    self.assertFalse(
                        off_anchor_siqs_child(child, 10 * root, policy.mode)
                    )
                    self.assertFalse(
                        off_anchor_siqs_child(child + 1, root, policy.mode)
                    )
                    ledger, reason = scope.for_stage(
                        "ecm", {"n": child}, config, budget
                    )
                    self.assertEqual(reason, "native-siqs-ready")
                    self.assertEqual(
                        load.call_args.kwargs["build_directory"].name, "short"
                    )
                    self.assertEqual(load.call_args.args[1].threads, 4)
                    with self.assertRaisesRegex(
                        HandoffRequiredError, "pretest_wall"
                    ):
                        ledger.consume(0)

            self.assertFalse(
                off_anchor_siqs_child(10**41 + 3, root, policy.mode)
            )
            ledger, reason = scope.for_stage(
                "ecm", {"n": 10**67 + 3}, config, budget
            )
            self.assertEqual(reason, "native-siqs-ready")
            self.assertEqual(ledger.policy.pretest_work, 118_100)
            self.assertEqual(
                load.call_args.kwargs["build_directory"].name, "numeric"
            )
            self.assertEqual(budget.used, 100)

    def test_extended_short_scope_respects_the_siqs_bit_floor(self):
        from v2.qs.auto import off_anchor_siqs_child

        root = 10**69 + 3
        child = 2**119 + 1
        mode = ROOT_WITH_SIZED_AND_EXTENDED_SHORT_CHILD_PRETEST
        policy = ECMAllocation(mode=mode, pretest_work=18)
        config = PortfolioConfig(
            allocation=policy,
            ecm_tiers=((200, 7700, 1),),
            siqs=default_siqs_config(root),
        )
        scope = NativeSIQSPretest(policy, original=root)

        for candidate, expected in (
            (2**119 - 1, False),
            (child, True),
            (child + 1, False),
            (10**40 + 3, True),
            (10**44 - 1, True),
            (10**44 + 1, False),
            (10**47 + 3, True),
        ):
            with self.subTest(candidate=candidate):
                self.assertEqual(
                    off_anchor_siqs_child(candidate, root, mode), expected
                )
        self.assertFalse(off_anchor_siqs_child(child, 10 * root, mode))
        self.assertFalse(off_anchor_siqs_child(child, child, mode))
        self.assertFalse(
            off_anchor_siqs_child(
                child, root, ROOT_WITH_SIZED_AND_SHORT_CHILD_PRETEST
            )
        )

        with (
            Budget(seconds=5) as budget,
            patch("v2.qs.native_siqs.NativeSIQS.load") as load,
            patch("v2.qs.native_siqs.recipes.validate_manifest"),
        ):
            budget.consume(100)
            ledger, reason = scope.for_stage(
                "ecm", {"n": child}, config, budget
            )
            self.assertEqual(reason, "native-siqs-ready")
            self.assertEqual(
                load.call_args.kwargs["build_directory"].name, "short"
            )
            self.assertEqual(load.call_args.args[1].threads, 4)
            load.return_value.close.assert_called_once()
            with self.assertRaisesRegex(HandoffRequiredError, "pretest_wall"):
                ledger.consume(0)
            self.assertEqual(budget.used, 100)

            load.side_effect = OSError("missing short image")
            ledger, reason = scope.for_stage(
                "ecm", {"n": child}, config, budget
            )
            self.assertIs(ledger, budget)
            self.assertIn("native-unavailable", reason)

    def test_sized_scope_applies_distinct_child_ceilings_after_admission(self):
        policy = ECMAllocation(mode=SIZED_CHILD_PRETEST, pretest_work=48_000)
        config = PortfolioConfig(allocation=policy, ecm_tiers=((11, 47, 8),))
        for digits in (53, 78):
            child = 10 ** (digits - 1) + 3
            selector = NativeSIQSPretest(policy, original=child * 3)
            owner = Mock()
            recipe = SimpleNamespace(digits=digits)
            with (
                self.subTest(digits=digits),
                Budget(
                    wall_clock=Clock(), cpu_clock=Clock(), provider=Provider()
                ) as budget,
                patch(
                    "v2.execution.native_qs_pretest.admit",
                    return_value=((owner, recipe), None),
                ),
            ):
                budget.consume(100)
                ledger, selection = selector.for_stage(
                    "ecm", {"n": child}, config, budget
                )
                self.assertEqual(selection, "native-siqs-ready")
                owner.close.assert_called_once()
                if digits == 53:
                    with self.assertRaisesRegex(
                        HandoffRequiredError, "pretest_wall"
                    ):
                        ledger.consume(0)
                    self.assertEqual(budget.used, 100)
                else:
                    ledger.consume(48_000)
                    with self.assertRaisesRegex(
                        HandoffRequiredError, "pretest_work"
                    ):
                        ledger.consume(1)
                    self.assertEqual(budget.used, 48_100)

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

    def test_off_anchor_admission_selects_the_checked_image_and_limits(self):
        from v2.qs.auto import admit, off_anchor_siqs_child

        for digits, group, threads in ((53, "short", 4), (78, "larger", 10)):
            with (
                self.subTest(digits=digits),
                Budget(seconds=5, cpu_seconds=5) as budget,
                patch("v2.qs.native_siqs.NativeSIQS.load") as load,
                patch("v2.qs.native_siqs.recipes.validate_manifest") as check,
            ):
                child = 10 ** (digits - 1) + 3
                self.assertTrue(off_anchor_siqs_child(child, 2 * child))
                self.assertFalse(off_anchor_siqs_child(child, child))
                self.assertFalse(off_anchor_siqs_child(child - 1, 2 * child))
                self.assertFalse(
                    off_anchor_siqs_child(10 * child + 1, 20 * child)
                )
                admitted, reason = admit(
                    child, None, budget, seed=7, off_anchor_child=True
                )
                self.assertIsNone(reason)
                owner, selected = admitted
                self.assertEqual(
                    (selected.digits, selected.group), (digits, group)
                )
                self.assertEqual(
                    (selected.config.threads, selected.config.seed),
                    (threads, 7),
                )
                self.assertEqual(selected.config.row_excess, 64)
                self.assertEqual(selected.config.max_polynomials, 8_000_000)
                self.assertEqual(selected.config.max_relations, 1_000_000)
                self.assertEqual(
                    load.call_args.kwargs["build_directory"].name, group
                )
                check.assert_called_once_with(owner.manifest, group)

    def test_expanded_child_pretest_uses_the_requested_recipe(self):
        from v2.qs.auto import off_anchor_siqs_child

        policy = ECMAllocation(mode=EXPANDED_CHILD_PRETEST, pretest_work=100)
        config = PortfolioConfig(
            allocation=policy, ecm_tiers=((200, 7700, 1),)
        )
        self.assertIsNone(config.siqs)
        for digits, group, threads in ((54, "short", 4), (79, "larger", 10)):
            child = 10 ** (digits - 1) + 3
            self.assertFalse(off_anchor_siqs_child(child, 2 * child))
            self.assertFalse(off_anchor_siqs_child(child, child, policy.mode))
            self.assertFalse(
                off_anchor_siqs_child(child - 1, 2 * child, policy.mode)
            )
            scope = NativeSIQSPretest(policy, original=2 * child)
            with (
                self.subTest(digits=digits),
                Budget(seconds=5, cpu_seconds=5) as budget,
                patch("v2.qs.native_siqs.NativeSIQS.load") as load,
                patch("v2.qs.native_siqs.recipes.validate_manifest") as check,
            ):
                ledger, outcome = scope.for_stage(
                    "ecm", {"n": child}, config, budget
                )
                self.assertEqual(outcome, "native-siqs-ready")
                self.assertIs(ledger.budget, budget)
                self.assertEqual(ledger.policy.mode, EXPANDED_CHILD_PRETEST)
                self.assertEqual(ledger.policy.pretest_work, 100)
                loaded_n, recipe = load.call_args.args
                self.assertEqual(loaded_n, child)
                self.assertEqual(recipe.threads, threads)
                self.assertEqual(
                    load.call_args.kwargs["build_directory"].name, group
                )
                check.assert_called_once_with(
                    load.return_value.manifest, group
                )
                load.return_value.close.assert_called_once_with()

    def test_ranged_child_admission_keeps_existing_anchors_and_boundaries(
        self,
    ):
        from v2.qs.auto import admit, off_anchor_siqs_child

        cases = (
            (48, None),
            (49, ("numeric", 4)),
            (53, ("short", 4)),
            (54, ("short", 4)),
            (60, ("numeric", 4)),
            (69, ("numeric", 4)),
            (70, None),
            (77, None),
            (78, ("larger", 10)),
            (79, ("larger", 10)),
            (80, None),
        )
        for digits, expected in cases:
            child = 10 ** (digits - 1) + 3
            with (
                self.subTest(digits=digits),
                Budget(seconds=5, cpu_seconds=5) as budget,
                patch("v2.qs.native_siqs.NativeSIQS.load") as load,
                patch("v2.qs.native_siqs.recipes.validate_manifest") as check,
            ):
                self.assertFalse(
                    off_anchor_siqs_child(child, child, RANGED_CHILD_PRETEST)
                )
                self.assertEqual(
                    off_anchor_siqs_child(
                        child, 2 * child, EXPANDED_CHILD_PRETEST
                    ),
                    digits in (53, 54, 78, 79),
                )
                self.assertEqual(
                    off_anchor_siqs_child(
                        child, 2 * child, RANGED_CHILD_PRETEST
                    ),
                    expected is not None,
                )
                admitted, reason = admit(
                    child,
                    None,
                    budget,
                    seed=7,
                    off_anchor_child=True,
                    off_anchor_mode=RANGED_CHILD_PRETEST,
                )
                if expected is None:
                    self.assertIsNone(admitted)
                    self.assertEqual(reason, "unsupported-off-anchor-child")
                    load.assert_not_called()
                    continue

                self.assertIsNone(reason)
                owner, selected = admitted
                self.assertEqual(
                    (selected.group, selected.config.threads), expected
                )
                self.assertEqual(
                    (selected.digits, selected.config.seed), (digits, 7)
                )
                check.assert_called_once_with(owner.manifest, selected.group)

    def test_extended_range_adds_only_the_explicit_new_child_widths(self):
        from v2.qs.auto import admit, off_anchor_siqs_child

        policy = ECMAllocation(
            mode=EXTENDED_RANGE_CHILD_PRETEST, pretest_work=0
        )
        for digits, group in ((42, "short"), (71, "larger")):
            child = 10 ** (digits - 1) + 3
            with (
                self.subTest(digits=digits),
                Budget(seconds=5, cpu_seconds=5) as budget,
                patch("v2.qs.native_siqs.NativeSIQS.load") as load,
                patch("v2.qs.native_siqs.recipes.validate_manifest") as check,
            ):
                self.assertFalse(
                    off_anchor_siqs_child(
                        child, 2 * child, RANGED_CHILD_PRETEST
                    )
                )
                self.assertFalse(
                    off_anchor_siqs_child(child, child, policy.mode)
                )
                self.assertTrue(
                    off_anchor_siqs_child(child, 2 * child, policy.mode)
                )
                admitted, reason = admit(
                    child,
                    None,
                    budget,
                    seed=7,
                    off_anchor_child=True,
                    off_anchor_mode=policy.mode,
                )
                self.assertIsNone(reason)
                owner, selected = admitted
                self.assertIs(owner, load.return_value)
                self.assertEqual(
                    (selected.group, selected.config.threads), (group, 4)
                )
                check.assert_called_once_with(owner.manifest, group)

        for digits, expected in (
            (41, False),
            (43, False),
            (64, True),
            (72, False),
        ):
            child = 10 ** (digits - 1) + 3
            with self.subTest(digits=digits):
                self.assertEqual(
                    off_anchor_siqs_child(child, 2 * child, policy.mode),
                    expected,
                )

    def test_short_descendant_uses_local_zero_allowance_after_admission(self):
        from v2.qs.auto import off_anchor_siqs_child

        policy = ECMAllocation(mode=SHORT_DESCENDANT_PRETEST, pretest_work=18)
        config = PortfolioConfig(
            allocation=policy, ecm_tiers=((200, 7700, 2),)
        )
        cases = (
            (40, None, False),
            (41, "short", True),
            (42, "short", False),
            (43, None, False),
            (45, None, False),
            (46, "short", True),
            (47, "short", True),
            (48, "short", True),
            (49, "numeric", False),
            (71, "larger", False),
        )
        for digits, image, immediate in cases:
            child = 10 ** (digits - 1) + 3
            with (
                self.subTest(digits=digits),
                Budget(seconds=5, cpu_seconds=5) as budget,
                patch("v2.qs.native_siqs.NativeSIQS.load") as load,
                patch("v2.qs.native_siqs.recipes.validate_manifest"),
            ):
                self.assertFalse(
                    off_anchor_siqs_child(child, child, policy.mode)
                )
                self.assertEqual(
                    off_anchor_siqs_child(
                        child, child * 3, EXTENDED_RANGE_CHILD_PRETEST
                    ),
                    image is not None and not immediate,
                )
                scope = NativeSIQSPretest(policy, original=child * 3)
                budget.consume(100)
                ledger, route = scope.for_stage(
                    "ecm", {"n": child}, config, budget
                )
                if image is None:
                    self.assertIs(ledger, budget)
                    self.assertIsNone(route)
                    load.assert_not_called()
                    continue

                self.assertEqual(route, "native-siqs-ready")
                self.assertEqual(
                    load.call_args.kwargs["build_directory"].name, image
                )
                self.assertEqual(load.call_args.args[1].threads, 4)
                load.return_value.close.assert_called_once()
                if immediate:
                    with self.assertRaisesRegex(
                        HandoffRequiredError, "pretest_wall"
                    ):
                        ledger.consume(0)
                    self.assertEqual(budget.used, 100)
                else:
                    ledger.consume(18)
                    with self.assertRaisesRegex(
                        HandoffRequiredError, "pretest_work"
                    ):
                        ledger.consume(1)
                self.assertEqual(scope.policy, policy)

    def test_short_descendant_keeps_ecm_when_short_image_is_unavailable(self):
        policy = ECMAllocation(mode=SHORT_DESCENDANT_PRETEST, pretest_work=18)
        child = 10**40 + 3
        scope = NativeSIQSPretest(policy, original=child * 3)
        config = PortfolioConfig(allocation=policy)
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch(
                "v2.execution.native_qs_pretest.admit",
                return_value=(None, "native-unavailable"),
            ),
        ):
            ledger, outcome = scope.for_stage(
                "ecm", {"n": child}, config, budget
            )
        self.assertIs(ledger, budget)
        self.assertEqual(outcome, "native-unavailable")

    def test_late_native_fallback_keeps_full_ecm_on_added_child_widths(self):
        from v2.qs.auto import admit, off_anchor_siqs_child

        policy = ECMAllocation(
            mode=LATE_CHILD_FALLBACK, pretest_work=0, pretest_seconds=0
        )
        config = PortfolioConfig(
            allocation=policy, ecm_tiers=((200, 7700, 2),)
        )
        for digits in range(72, 78):
            child = 10 ** (digits - 1) + 3
            original = child * 3
            scope = NativeSIQSPretest(policy, original=original)
            with (
                self.subTest(digits=digits),
                Budget(seconds=5, cpu_seconds=5) as budget,
                patch("v2.qs.native_siqs.NativeSIQS.load") as load,
                patch("v2.qs.native_siqs.recipes.validate_manifest"),
            ):
                self.assertFalse(
                    off_anchor_siqs_child(
                        child, original, SHORT_DESCENDANT_PRETEST
                    )
                )
                self.assertFalse(
                    off_anchor_siqs_child(child, child, policy.mode)
                )
                self.assertFalse(
                    off_anchor_siqs_child(child - 1, original, policy.mode)
                )
                self.assertTrue(
                    off_anchor_siqs_child(child, original, policy.mode)
                )

                ledger, reason = scope.for_stage(
                    "ecm", {"n": child}, config, budget
                )
                self.assertIs(ledger, budget)
                self.assertIsNone(reason)
                budget.consume(1)
                load.assert_not_called()

                admitted, reason = admit(
                    child,
                    None,
                    budget,
                    seed=7,
                    off_anchor_child=True,
                    off_anchor_mode=policy.mode,
                )
                self.assertIsNone(reason)
                owner, selected = admitted
                self.assertIs(owner, load.return_value)
                self.assertEqual(
                    (selected.digits, selected.group, selected.config.threads),
                    (digits, "larger", 4),
                )

    def test_ten_worker_late_mode_only_widens_the_added_handoff(self):
        from v2.qs.auto import admit

        policy = ECMAllocation(
            mode=LATE_CHILD_FALLBACK_10_WORKERS,
            pretest_work=0,
            pretest_seconds=0,
        )
        config = PortfolioConfig(
            allocation=policy, ecm_tiers=((200, 7700, 2),)
        )
        child = 10**74 + 3
        scope = NativeSIQSPretest(policy, original=child * 3)
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch("v2.qs.native_siqs.NativeSIQS.load") as load,
            patch("v2.qs.native_siqs.recipes.validate_manifest"),
        ):
            ledger, reason = scope.for_stage(
                "ecm", {"n": child}, config, budget
            )
            self.assertIs(ledger, budget)
            self.assertIsNone(reason)
            load.assert_not_called()

            for n, mode, expected in (
                (child, LATE_CHILD_FALLBACK, ("larger", 4)),
                (child, policy.mode, ("larger", 10)),
                (child, LATE_CHILD_REFERENCE_ECM, ("larger", 10)),
                (child, LATE_CHILD_REFERENCE_ECM_SHORT, ("larger", 10)),
                (child, LATE_CHILD_REFERENCE_ECM_SUYAMA_32K, ("larger", 10)),
                (child, LATE_CHILD_REFERENCE_ECM_SHORT_32K, ("larger", 10)),
                (child, LATE_CHILD_REFERENCE_ECM_CURSOR_32K, ("larger", 10)),
                (10**41 + 3, LATE_CHILD_REFERENCE_ECM_SHORT_32K, ("short", 4)),
                (
                    10**41 + 3,
                    LATE_CHILD_REFERENCE_ECM_SUYAMA_32K,
                    ("short", 4),
                ),
                (10**70 + 3, policy.mode, ("larger", 4)),
                (10**47 + 3, policy.mode, ("short", 4)),
            ):
                with self.subTest(mode=mode, n=n):
                    admitted, refusal = admit(
                        n,
                        None,
                        budget,
                        seed=7,
                        off_anchor_child=True,
                        off_anchor_mode=mode,
                    )
                    self.assertIsNone(refusal)
                    _, selection = admitted
                    self.assertEqual(
                        (selection.group, selection.config.threads), expected
                    )

    def test_late_reference_short_scope_preserves_the_ordinary_prefix(self):
        from v2.qs.auto import off_anchor_siqs_child

        root = 10**79 + 9
        child = 10**43 + 3
        late = 10**75 + 7
        mode = LATE_CHILD_REFERENCE_ECM_SHORT
        policy = ECMAllocation(mode=mode, pretest_work=18)
        config = PortfolioConfig(allocation=policy).for_input(root)
        scope = NativeSIQSPretest(policy, original=root)

        for candidate, expected in (
            (2**119 - 1, False),
            (2**119 + 1, True),
            (child, True),
            (10**44 - 1, True),
            (10**44 + 1, False),
            (child + 1, False),
        ):
            with self.subTest(candidate=candidate):
                self.assertEqual(
                    off_anchor_siqs_child(candidate, root, mode), expected
                )
        self.assertFalse(off_anchor_siqs_child(child, child, mode))
        self.assertFalse(off_anchor_siqs_child(child, 10 * root, mode))
        self.assertFalse(off_anchor_siqs_child(child, root // 10, mode))
        self.assertFalse(
            off_anchor_siqs_child(child, root, LATE_CHILD_REFERENCE_ECM)
        )
        inherited = 10**41 + 3
        self.assertTrue(off_anchor_siqs_child(inherited, root // 10, mode))

        with (
            Budget(seconds=5) as budget,
            patch("v2.qs.native_siqs.NativeSIQS.load") as load,
            patch("v2.qs.native_siqs.recipes.validate_manifest"),
        ):
            ledger, reason = scope.for_stage(
                "ecm", {"n": late}, config, budget
            )
            self.assertIs(ledger, budget)
            self.assertIsNone(reason)
            load.assert_not_called()

            ledger, reason = scope.for_stage(
                "ecm", {"n": child}, config, budget
            )
            self.assertEqual(reason, "native-siqs-ready")
            self.assertEqual(
                load.call_args.kwargs["build_directory"].name, "short"
            )
            self.assertEqual(load.call_args.args[1].threads, 4)
            load.return_value.close.assert_called_once()
            with self.assertRaisesRegex(HandoffRequiredError, "pretest_wall"):
                ledger.consume(0)

            load.side_effect = OSError("missing short image")
            ledger, reason = scope.for_stage(
                "ecm", {"n": child}, config, budget
            )
            self.assertIs(ledger, budget)
            self.assertIn("native-unavailable", reason)

    def test_padded_policy_retains_the_short_admission(self):
        policy = ECMAllocation(
            mode=LATE_CHILD_REFERENCE_ECM_PADDED, pretest_work=18
        )
        root = 10**79 + 9
        config = PortfolioConfig(allocation=policy).for_input(root)
        scope = NativeSIQSPretest(policy, original=root)
        with (
            Budget(seconds=5) as budget,
            patch("v2.qs.native_siqs.NativeSIQS.load") as load,
            patch("v2.qs.native_siqs.recipes.validate_manifest"),
        ):
            ledger, reason = scope.for_stage(
                "ecm", {"n": 10**43 + 3}, config, budget
            )
            self.assertEqual(reason, "native-siqs-ready")
            self.assertEqual(
                load.call_args.kwargs["build_directory"].name, "short"
            )
            self.assertEqual(load.call_args.args[1].threads, 4)
            load.return_value.close.assert_called_once()
            with self.assertRaisesRegex(HandoffRequiredError, "pretest_wall"):
                ledger.consume(0)

    def test_late_fallback_inherits_immediate_short_descendant_handoff(self):
        policy = ECMAllocation(mode=LATE_CHILD_FALLBACK, pretest_work=18)
        child = 10**47 + 3
        scope = NativeSIQSPretest(policy, original=child * 3)
        config = PortfolioConfig(allocation=policy)
        probe = Mock()
        selection = SimpleNamespace(digits=48)
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch(
                "v2.execution.native_qs_pretest.admit",
                return_value=((probe, selection), None),
            ),
        ):
            ledger, reason = scope.for_stage(
                "ecm", {"n": child}, config, budget
            )
            self.assertEqual(reason, "native-siqs-ready")
            with self.assertRaisesRegex(HandoffRequiredError, "pretest_wall"):
                ledger.consume(0)
        probe.close.assert_called_once()

    def test_off_anchor_child_without_root_siqs_resumes_in_python(self):
        from v2.ecm.auto import AutomaticECMOwner

        p = 1903029413895313554296279322821631276126225960167
        q = 141845733799337629354276860007
        child = p * q
        original = 2 * child
        config = PortfolioConfig(
            trial_bound=2,
            rho_attempts=0,
            pm1_attempts=0,
            ecm_tiers=((11, 47, 1),),
            ecm_kernel="python",
            allocation=ECMAllocation(
                mode=OFF_ANCHOR_CHILD_PRETEST,
                pretest_work=0,
                pretest_seconds=0,
                fallback_seconds=1,
            ),
        )
        self.assertIsNone(config.siqs)

        def interrupted(owner, selected, budget, receipt):
            release.assert_called_once()
            self.assertIs(release.call_args.args[1], budget)
            receipt.update(
                backend="native-siqs-neon", seed=selected.config.seed
            )
            budget.record_incurred_work(17)
            owner.close()
            raise BudgetExhaustedError("time_limit")

        preflight_owner, native_owner = Mock(), Mock()
        recipe = SimpleNamespace(config=SimpleNamespace(seed=7))
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch(
                "v2.execution.native_qs_pretest.admit",
                return_value=((preflight_owner, recipe), None),
            ) as probe,
            patch(
                "v2.qs.auto.admit", return_value=((native_owner, recipe), None)
            ) as admit,
            patch("v2.qs.auto.run", side_effect=interrupted),
            patch.object(
                AutomaticECMOwner, "release_for_siqs", autospec=True
            ) as release,
        ):
            paused = factorize_bounded(
                original, seed=7, config=config, budget=budget
            )

        probe.assert_called_once()
        admit.assert_called_once()
        self.assertEqual(probe.call_args.args, (child, None, budget))
        self.assertTrue(probe.call_args.kwargs["off_anchor_child"])
        self.assertTrue(admit.call_args.kwargs["off_anchor_child"])
        preflight_owner.close.assert_called_once()
        native_owner.close.assert_called_once()
        self.assertEqual(paused.reason, "time_limit")
        self.assertEqual(paused.result.reconstruct(), original)
        self.assertEqual(paused.ecm_execution["backend"], "not-engaged")
        self.assertTrue(paused.qs_execution["collection_discarded"])
        current = paused.checkpoint["payload"]["state"]["current"]
        self.assertEqual(current["stage"], "siqs")
        self.assertGreaterEqual(
            paused.work_used - current["siqs_start_work"], 17
        )

        job = Mock(
            n=child, seed=current["siqs_seed"], finished_reason="factored"
        )
        job.run.return_value = SimpleNamespace(
            divisor=p, reason="factored", stats={}
        )
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch(
                "v2.portfolio._relation_type",
                return_value=Mock(return_value=job),
            ) as relation,
            patch("v2.qs.auto.admit") as admit,
        ):
            resumed = factorize_bounded(
                original,
                checkpoint=paused.checkpoint,
                config=config,
                budget=budget,
            )
            relation.return_value.assert_called_once_with(
                child,
                seed=current["siqs_seed"],
                config=default_siqs_config(child),
                budget=budget,
            )
        admit.assert_not_called()
        self.assertTrue(resumed.result.complete)
        self.assertEqual(resumed.result.reconstruct(), original)
        self.assertEqual(
            resumed.qs_execution, dict(backend="python", reason="checkpoint")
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
