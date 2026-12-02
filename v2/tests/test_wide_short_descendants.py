"""Scope and exercise the short handoff for descendants of 100-digit roots."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

from v2.ecm.reference_native.build import build_directory
from v2.ecm.reference_native.executor import ReferenceECMExecutor
from v2.execution.allocation import (
    WIDE_100_DESCENDANT_FOLLOWUP,
    WIDE_100_DESCENDANT_FOLLOWUP_SHORT,
    ECMAllocation,
    HandoffRequiredError,
)
from v2.execution.budget import Budget
from v2.execution.native_qs_pretest import NativeSIQSPretest
from v2.portfolio import PortfolioConfig, factorize_bounded
from v2.qs import auto
from v2.qs.native_siqs.recipes import BUILD_ROOT

MODE = WIDE_100_DESCENDANT_FOLLOWUP_SHORT
ROOT = int(
    "1811525181873071248598537277462607352149010385246"
    "860905299371174687782611671145426820185080209604608"
)
CHILD = 552896728396214745872302211113775269246944527
SEED = 10523735899807810745


class WideShortScopeTests(unittest.TestCase):
    def test_only_new_mode_extends_short_scope_for_100_digit_roots(self):
        low = 2**119 + 1
        high = 10**45 - 1
        for n in (low, 10**42 + 1, high):
            with self.subTest(n=n):
                self.assertTrue(auto.wide_short_descendant(n, 10**99))
                self.assertTrue(auto.off_anchor_siqs_child(n, 10**99, MODE))
                self.assertFalse(
                    auto.off_anchor_siqs_child(
                        n, 10**99, WIDE_100_DESCENDANT_FOLLOWUP
                    )
                )
                self.assertFalse(auto.off_anchor_siqs_child(n, 10**79, MODE))
        for n in (2**119 - 1, 10**42, 10**45 + 1, 10**99):
            with self.subTest(n=n):
                self.assertFalse(auto.wide_short_descendant(n, 10**99))
        # The existing 46-digit off-anchor recipe still handles the upper
        # boundary through its ordinary selection.
        self.assertTrue(auto.off_anchor_siqs_child(10**45 + 1, 10**99, MODE))

    def test_immediate_handoff_depends_on_loaded_native_recipe(self):
        policy = ECMAllocation(mode=MODE, pretest_work=1234)
        config = PortfolioConfig(allocation=policy)
        state = {"n": CHILD}
        from v2.execution import native_qs_pretest

        with (
            Budget() as root,
            patch.object(
                native_qs_pretest, "admit", return_value=(None, "unavailable")
            ),
        ):
            pretest = NativeSIQSPretest(policy, original=10**99)
            ledger, reason = pretest.for_stage("ecm", state, config, root)
            self.assertIs(ledger, root)
            self.assertEqual(reason, "unavailable")

        closed = []
        owner = SimpleNamespace(close=lambda: closed.append(True))
        selected = SimpleNamespace(digits=45)
        with (
            Budget() as root,
            patch.object(
                native_qs_pretest,
                "admit",
                return_value=((owner, selected), None),
            ) as admit,
        ):
            pretest = NativeSIQSPretest(policy, original=10**99)
            ledger, reason = pretest.for_stage("ecm", state, config, root)
            self.assertEqual(closed, [True])
            self.assertEqual(reason, "native-siqs-ready")
            self.assertEqual(ledger.policy.pretest_work, root.used)
            self.assertEqual(
                admit.call_args.kwargs,
                dict(seed=0, off_anchor_child=True, off_anchor_mode=MODE),
            )
            with self.assertRaises(HandoffRequiredError):
                ledger.consume(0)


@unittest.skipUnless(
    (
        build_directory(arm64_prac=True, polynomial=False) / "manifest.json"
    ).is_file()
    and (BUILD_ROOT / "short" / "manifest.json").is_file(),
    "checked native ARM64 ECM and short SIQS images",
)
class NativeWideShortTests(unittest.TestCase):
    def test_paired_ecm_split_reaches_the_new_45_digit_route(self):
        def run(mode):
            config = PortfolioConfig(
                allocation=ECMAllocation(mode=mode, pretest_work=2**60)
            )
            executor = ReferenceECMExecutor(
                seed=SEED, workers=4, stage_one="prac-arm64"
            )
            with Budget(seconds=10, cpu_seconds=22) as budget:
                return factorize_bounded(
                    ROOT,
                    config=config,
                    ecm_executor=executor,
                    seed=SEED,
                    budget=budget,
                )

        control = run(WIDE_100_DESCENDANT_FOLLOWUP)
        self.assertEqual(control.result.remaining, (CHILD,))
        preview = run(MODE)
        self.assertIsNone(preview.resource_stop)
        self.assertTrue(preview.result.complete)
        self.assertEqual(preview.result.reconstruct(), ROOT)
        (visit,) = [
            e
            for e in preview.events
            if e["stage"] == "siqs" and e["n"] == CHILD
        ]
        self.assertEqual(
            (visit["recipe"], visit["threads"], visit["status"]),
            ("45", 4, "factored"),
        )
        self.assertFalse(
            any(j["n"] == CHILD for j in preview.ecm_execution["jobs"])
        )
