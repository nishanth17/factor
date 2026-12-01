"""Check the optional second split and its original-split checkpoint."""

import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

from v2 import portfolio
from v2.ecm.reference_native import late_child_suffix, late_child_tail
from v2.ecm.reference_native.build import build_directory
from v2.ecm.reference_native.owner import NativeECM, SearchResult
from v2.ecm.reference_native.quotient_followup import (
    BOUNDS,
    SHORT_QUOTIENT_BOUNDS,
    QuotientFollowupExecutor,
    SplitQuotientFollowupExecutor,
    WinningQuotientFollowupExecutor,
)
from v2.ecm.workers import WorkerRun
from v2.execution.allocation import (
    LATE_CHILD_REFERENCE_ECM_PACKED_FOLLOWUP,
    LATE_CHILD_REFERENCE_ECM_PACKED_PAIRED24,
    LATE_CHILD_REFERENCE_ECM_PACKED_SPLIT_FOLLOWUP,
    LATE_CHILD_REFERENCE_ECM_PREPARED_WINNING,
    ECMAllocation,
    HandoffRequiredError,
)
from v2.execution.budget import Budget, BudgetExhaustedError
from v2.portfolio import PortfolioConfig, factorize_bounded

FIRST = 13
SECOND = 10**30 + 3
QUOTIENT = SECOND * (10**30 + 9)

ROOT = int(
    "3673462586850345990011103312332337956341"
    "7854047342506460760464853080134713590432"
)
CHILD = int(
    "677620599959112875201268983592382746801"
    "72831531754520211248717706083124361"
)
ROOT_SEED = 13061387608751375337
NATIVE_FIRST = 448817967769
NATIVE_SECOND = 8608784837


def _config(mode=LATE_CHILD_REFERENCE_ECM_PACKED_FOLLOWUP):
    return PortfolioConfig(
        allocation=ECMAllocation(mode=mode, pretest_work=0, pretest_seconds=0)
    )


class QuotientFollowupTests(unittest.TestCase):
    def setUp(self):
        self.engine = QuotientFollowupExecutor()
        self.first = SearchResult(FIRST, QUOTIENT, 4, 0, 2, "factor")
        self.owner = Mock(
            b1=BOUNDS[0],
            b2=BOUNDS[1],
            peak_workers=8,
            discarded_actions=1,
            _settled_prefix=(4, 0),
        )
        self.manifest = SimpleNamespace(
            n=FIRST * QUOTIENT,
            seed=1,
            lineage="root",
            assignment=Mock(return_value={"sigma": 11}),
        )

    def _search(self, budget, decision):
        return self.engine._after_factor(
            self.owner, self.first, self.manifest, 10, budget, decision
        )

    def test_followup_miss_uses_the_independent_start(self):
        decision = {}
        with Budget(seconds=2) as budget:

            def curve(q, sigmas, ledger):
                self.owner.peak_workers = 1
                self.owner.discarded_actions = 0
                self.owner._settled_prefix = (1, 0)
                ledger.record_incurred_work(79)
                if sigmas == (11,):
                    return SearchResult(
                        None, q, 1, 0, None, "curves_exhausted"
                    )
                return SearchResult(SECOND, q // SECOND, 1, 0, 2, "factor")

            self.owner.run.side_effect = curve
            result, stop = self._search(budget, decision)
        self.assertIsNone(stop)
        self.assertEqual(result.factor, FIRST * SECOND)
        self.assertEqual(result.factor * result.cofactor, self.manifest.n)
        self.assertEqual(result.completed, 4)
        self.manifest.assignment.assert_called_once_with(13)
        trials = decision["quotient_followup"]["attempts"]
        self.assertEqual(
            [r["source"] for r in trials], ["winning", "independent"]
        )
        self.assertEqual([r["incurred_actions"] for r in trials], [79, 79])
        self.assertNotEqual(trials[0]["sigma"], trials[1]["sigma"])
        self.assertEqual(self.owner.peak_workers, 8)
        self.assertEqual(self.owner.discarded_actions, 1)
        self.assertEqual(self.owner._settled_prefix, (4, 0))

    def test_winning_replay_miss_keeps_the_first_split(self):
        self.engine = WinningQuotientFollowupExecutor()
        self.owner.run.return_value = SearchResult(
            None, QUOTIENT, 1, 0, None, "curves_exhausted"
        )
        decision = {}
        with Budget(seconds=2) as budget:
            result, stop = self._search(budget, decision)
            self.owner.run.assert_called_once_with(QUOTIENT, (11,), budget)

        self.assertIs(result, self.first)
        self.assertIsNone(stop)
        (attempt,) = decision["quotient_followup"]["attempts"]
        self.assertEqual(attempt["source"], "winning")
        self.assertEqual(attempt["progress"], "curves_exhausted")

    def test_refused_probe_retains_first_split(self):
        self.owner.run.side_effect = HandoffRequiredError("pretest_cpu")
        decision = {}
        with Budget(seconds=2) as budget:
            result, stop = self._search(budget, decision)
        self.assertIs(result, self.first)
        self.assertIsNone(stop)
        attempts = decision["quotient_followup"]["attempts"]
        self.assertEqual(len(attempts), 1)
        self.assertEqual(attempts[0]["progress"], "pretest_cpu")

    def test_stop_in_paid_curve_retains_first_split(self):
        self.owner.run.return_value = SearchResult(
            None, QUOTIENT, 0, 0, None, "cancelled", {"payload": {}}
        )
        decision = {}
        with Budget(seconds=2) as budget:
            result, stop = self._search(budget, decision)
        self.assertIs(result, self.first)
        self.assertEqual(stop, "cancelled")
        attempts = decision["quotient_followup"]["attempts"]
        self.assertEqual(len(attempts), 1)
        self.assertEqual(attempts[0]["progress"], "cancelled")

    def test_10k_followup_tries_only_the_independent_start(self):
        short = 15 * (10**55 + 1)
        self.engine = SplitQuotientFollowupExecutor()
        self.first = SearchResult(FIRST, short, 4, 0, 2, "factor")
        self.owner.b1, self.owner.b2 = SHORT_QUOTIENT_BOUNDS
        self.manifest.n = FIRST * short
        self.owner.run.return_value = SearchResult(
            3, short // 3, 1, 0, 2, "factor"
        )
        decision = {}
        with Budget(seconds=2) as budget:
            result, stop = self._search(budget, decision)
        self.assertIsNone(stop)
        self.assertEqual(result.factor, FIRST * 3)
        self.assertEqual(result.factor * result.cofactor, self.manifest.n)
        (attempt,) = decision["quotient_followup"]["attempts"]
        self.assertEqual(attempt["source"], "independent")
        self.assertNotEqual(attempt["sigma"], 11)
        self.owner.run.assert_called_once()

    def test_10k_followup_leaves_large_quotient_unprobed(self):
        self.engine = SplitQuotientFollowupExecutor()
        self.owner.b1, self.owner.b2 = SHORT_QUOTIENT_BOUNDS
        decision = {}
        with Budget(seconds=2) as budget:
            result, stop = self._search(budget, decision)
        self.assertIs(result, self.first)
        self.assertIsNone(stop)
        self.assertEqual(decision, {})
        self.owner.run.assert_not_called()

    def test_10k_cancelled_probe_keeps_the_primary_divisor(self):
        short = 15 * (10**55 + 1)
        self.engine = SplitQuotientFollowupExecutor()
        self.first = SearchResult(FIRST, short, 4, 0, 2, "factor")
        self.owner.b1, self.owner.b2 = SHORT_QUOTIENT_BOUNDS
        self.manifest.n = FIRST * short
        self.owner.run.return_value = SearchResult(
            None, short, 0, 0, None, "cancelled", {"payload": {}}
        )
        decision = {}
        with Budget(seconds=2) as budget:
            result, stop = self._search(budget, decision)
        self.assertIs(result, self.first)
        self.assertEqual(stop, "cancelled")
        (attempt,) = decision["quotient_followup"]["attempts"]
        self.assertEqual(attempt["source"], "independent")
        self.assertNotIn("divisor", attempt)

    def test_known_component_queues_repetitions_and_rejects_invalid_part(self):
        state = {"current": {"n": 13 * 13 * 17, "mult": 2}, "pending": []}
        with self.assertRaisesRegex(ValueError, "settled component"):
            portfolio._split(state, 13 * 13, component=17)
        self.assertEqual(state["pending"], [])
        self.assertIsNotNone(state["current"])

        portfolio._split(state, 13 * 13, component=13)
        self.assertEqual(state["pending"], [[13, 2], [13, 2], [17, 2]])
        self.assertIsNone(state["current"])

    def test_suffix_checkpoint_rejects_cross_policy_resume(self):
        cubic = WorkerRun(
            None,
            "curves_exhausted",
            None,
            {
                "ecm_execution": {
                    "build": {"library_sha256": "a" * 64},
                    "extension": {
                        "build": {"library_sha256": "b" * 64},
                        "saturated": 0,
                    },
                }
            },
        )
        for mode, other in (
            (
                LATE_CHILD_REFERENCE_ECM_PACKED_FOLLOWUP,
                LATE_CHILD_REFERENCE_ECM_PACKED_PAIRED24,
            ),
            (
                LATE_CHILD_REFERENCE_ECM_PACKED_PAIRED24,
                LATE_CHILD_REFERENCE_ECM_PACKED_FOLLOWUP,
            ),
            (
                LATE_CHILD_REFERENCE_ECM_PACKED_SPLIT_FOLLOWUP,
                LATE_CHILD_REFERENCE_ECM_PACKED_FOLLOWUP,
            ),
        ):
            with (
                self.subTest(mode=mode),
                Budget(seconds=2) as budget,
                patch.object(
                    late_child_tail, "run", return_value=cubic
                ) as prior,
                patch.object(
                    late_child_suffix,
                    "NativeECM",
                    side_effect=BudgetExhaustedError("cancelled"),
                ) as build,
            ):
                args = dict(budget=budget, seed=ROOT_SEED, lineage="root")
                stopped = late_child_suffix.run(
                    CHILD, config=_config(mode), checkpoint=None, **args
                )
                self.assertEqual(
                    stopped.checkpoint["version"],
                    late_child_suffix.VERSIONS[mode],
                )
                with self.assertRaisesRegex(
                    ValueError, "suffix checkpoint version"
                ):
                    late_child_suffix.run(
                        CHILD,
                        config=_config(other),
                        checkpoint=stopped.checkpoint,
                        **args,
                    )
                prior.assert_called_once()
                build.assert_called_once()


@unittest.skipUnless(
    (
        build_directory(
            arm64_prac=True,
            canonical_four_limb=True,
            vector_row4=True,
            packed_paired4=True,
        )
        / "manifest.json"
    ).is_file(),
    "packed paired ECM image",
)
class NativeQuotientFollowupTests(unittest.TestCase):
    def test_public_factor_combines_both_exact_divisors(self):
        with Budget(seconds=9, cpu_seconds=18) as budget:
            result = factorize_bounded(
                ROOT, seed=ROOT_SEED, config=_config(), budget=budget
            )
        self.assertTrue(result.result.complete)
        self.assertEqual(result.result.reconstruct(), ROOT)
        factors = {f.value for f in result.result.factors}
        self.assertTrue({NATIVE_FIRST, NATIVE_SECOND}.issubset(factors))
        job = next(j for j in result.ecm_execution["jobs"] if j["n"] == CHILD)
        trial = job["tier_decisions"][1]["quotient_followup"]
        self.assertEqual(trial["initial_divisor"], NATIVE_FIRST)
        self.assertEqual(
            [r["progress"] for r in trial["attempts"]],
            ["curves_exhausted", "factor"],
        )
        self.assertEqual(trial["attempts"][1]["divisor"], NATIVE_SECOND)
        self.assertFalse(
            any(
                e["stage"] == "siqs" and e["n"] == CHILD // NATIVE_FIRST
                for e in result.events
            )
        )

    def test_public_10k_followup_queues_both_pieces_directly(self):
        root = int(
            "2710676052397452191436982358231377644693"
            "7835214879223092309257675004411005247971"
        )
        child = int(
            "241879368739637557998600515407520647"
            "6158278435343274007862354251603024773"
        )
        first, extra = 118524092878514933, 2826881292414161
        mode = LATE_CHILD_REFERENCE_ECM_PACKED_SPLIT_FOLLOWUP
        original = portfolio._split
        pending = []

        def split(state, divisor, **kwargs):
            n = state["current"]["n"]
            original(state, divisor, **kwargs)
            if n == child:
                pending.extend(state["pending"][-3:])

        with (
            Budget(seconds=9, cpu_seconds=18) as budget,
            patch.object(portfolio, "_split", split),
        ):
            result = factorize_bounded(
                root,
                seed=14027978278938303735,
                config=_config(mode),
                budget=budget,
            )
        self.assertTrue(result.result.complete)
        self.assertEqual(result.result.reconstruct(), root)
        self.assertEqual(
            pending, [[first, 1], [extra, 1], [child // (first * extra), 1]]
        )
        job = next(j for j in result.ecm_execution["jobs"] if j["n"] == child)
        trial = job["tier_decisions"][2]["quotient_followup"]
        (attempt,) = trial["attempts"]
        self.assertEqual(attempt["source"], "independent")
        self.assertEqual(attempt["divisor"], extra)

    def test_cancelled_probe_checkpoint_preserves_the_published_split(self):
        original = NativeECM.run
        fired = False

        def cancel_probe(owner, n, sigmas, budget, **kwargs):
            if n == CHILD // NATIVE_FIRST and not fired:
                cap = getattr(budget, "budget", budget)
                paid = cap.used

                def cancel_once():
                    nonlocal fired
                    if not fired and cap.used > paid:
                        fired = True
                        return True
                    return False

                cap.cancelled = cancel_once
            return original(owner, n, sigmas, budget, **kwargs)

        with (
            Budget(seconds=9, cpu_seconds=18) as budget,
            patch.object(NativeECM, "run", cancel_probe),
        ):
            stopped = factorize_bounded(
                ROOT, seed=ROOT_SEED, config=_config(), budget=budget
            )
        self.assertTrue(fired)
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(stopped.result.reconstruct(), ROOT)
        state = stopped.checkpoint["payload"]["state"]
        self.assertIsNone(state["current"])
        pending = {value for value, _ in state["pending"]}
        self.assertTrue(
            {NATIVE_FIRST, CHILD // NATIVE_FIRST}.issubset(pending)
        )
        stopped_job = next(
            j for j in stopped.ecm_execution["jobs"] if j["n"] == CHILD
        )
        trial = stopped_job["tier_decisions"][1]["quotient_followup"]
        self.assertEqual(len(trial["attempts"]), 1)
        attempt = trial["attempts"][0]
        self.assertEqual(attempt["progress"], "cancelled")
        self.assertGreater(attempt["incurred_actions"], 0)

        with (
            Budget(seconds=15, cpu_seconds=40) as budget,
            patch.object(
                late_child_suffix, "run", wraps=late_child_suffix.run
            ) as target,
        ):
            resumed = factorize_bounded(
                ROOT, checkpoint=stopped.checkpoint, budget=budget
            )
        self.assertTrue(
            all(call.args[0] != CHILD for call in target.call_args_list)
        )
        self.assertTrue(resumed.result.complete)
        self.assertEqual(resumed.result.reconstruct(), ROOT)
        self.assertGreater(resumed.work_used, stopped.work_used)


@unittest.skipUnless(
    (
        build_directory(
            arm64_prac=True,
            canonical_four_limb=True,
            vector_row4=True,
            packed_paired4=True,
            repacked_wheel630=True,
            strict_repacked600=True,
        )
        / "manifest.json"
    ).is_file(),
    "prepared strict 600K ECM image",
)
class NativeWinningQuotientTests(unittest.TestCase):
    def test_prepared_winning_replay_publishes_both_components(self):
        root = int(
            "5179944067725980071660199282168240517793"
            "3259541110804793520372858311483759971743"
        )
        child = int(
            "357146388006231518278797774510520799"
            "367976857912882952581205987839733886939"
        )
        first, extra = 388882771, 7271615242967
        original = portfolio._split
        pending = []

        def split(state, divisor, **kwargs):
            n = state["current"]["n"]
            original(state, divisor, **kwargs)
            if n == child:
                pending.extend(state["pending"][-3:])

        with (
            Budget(seconds=9, cpu_seconds=18) as budget,
            patch.object(portfolio, "_split", split),
        ):
            result = factorize_bounded(
                root,
                seed=2332277627487954190,
                config=_config(LATE_CHILD_REFERENCE_ECM_PREPARED_WINNING),
                budget=budget,
            )

        self.assertTrue(result.result.complete)
        self.assertEqual(result.result.reconstruct(), root)
        self.assertEqual(
            pending, [[first, 1], [extra, 1], [child // (first * extra), 1]]
        )
        job = next(j for j in result.ecm_execution["jobs"] if j["n"] == child)
        probe = job["tier_decisions"][1]["quotient_followup"]
        (attempt,) = probe["attempts"]
        self.assertEqual(probe["initial_divisor"], first)
        self.assertEqual(attempt["source"], "winning")
        self.assertEqual(attempt["divisor"], extra)
        self.assertEqual(attempt["factor_stage"], 1)
        self.assertFalse(
            any(
                e["stage"] == "siqs" and e["n"] == child // first
                for e in result.events
            )
        )
