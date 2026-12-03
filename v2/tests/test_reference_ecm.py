"""Exercise the explicit native ECM owner on real and interrupted work."""

import copy
import json
import random
import unittest
from contextlib import contextmanager
from dataclasses import replace
from hashlib import sha256
from math import gcd, lcm
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

from v2.ecm.core import scalar_multiply, setup_curve, stage_one_scalar
from v2.ecm.reference_native import late_child
from v2.ecm.reference_native.abi import BINDING_FILE, CDEF_SHA256
from v2.ecm.reference_native.build import BUILD, WIDE_BUILD, build_directory
from v2.ecm.reference_native.executor import ReferenceECMExecutor
from v2.ecm.reference_native.owner import (
    PADDED_ZERO_WORD_PROGRAM,
    WIDE_CODECS,
    NativeECM,
    _checked_binding,
    curve_family_permutation,
)
from v2.ecm.workers import arithmetic_options
from v2.execution.allocation import (
    EXTENDED_RANGE_CHILD_PRETEST,
    LATE_CHILD_REFERENCE_ECM,
    LATE_CHILD_REFERENCE_ECM_PADDED,
    SHORT_DESCENDANT_PRETEST,
    ECMAllocation,
    HandoffRequiredError,
    PretestBudget,
)
from v2.execution.budget import Budget, BudgetExhaustedError
from v2.execution.worker_contract import Manifest
from v2.portfolio import PortfolioConfig, factorize_bounded

FIXTURES = (
    Path(__file__).resolve().parents[1]
    / "benchmarks/inputs/controls/b4a_native_correctness_v1.json"
)
MISSED_MODULUS = 440054034826859056921224347106145832973598799449799064289819


def chart_record(n, model, status, *coordinates):
    width = (n.bit_length() + 7) // 8
    fields = coordinates + (0,) * (4 - len(coordinates))
    return bytes((model, status)) + b"".join(
        field.to_bytes(width, "big") for field in fields
    )


def suyama_record(n, sigma, status=1):
    width = (n.bit_length() + 7) // 8
    return bytes((2, status)) + sigma.to_bytes(4 * width, "big")


class NativePreparedBindingTests(unittest.TestCase):
    def test_binding_bytes_checked_again_after_replacement(self):
        with TemporaryDirectory() as temporary:
            directory = Path(temporary)
            path = directory / BINDING_FILE
            payload = b"generated declarations"
            metadata = dict(
                file=BINDING_FILE,
                declarations_sha256=CDEF_SHA256,
                sha256=sha256(payload).hexdigest(),
            )
            path.write_bytes(payload)
            self.assertEqual(_checked_binding(directory, metadata), payload)

            stale = metadata | {"declarations_sha256": "old"}
            with self.assertRaisesRegex(ValueError, "metadata changed"):
                _checked_binding(directory, stale)

            path.write_bytes(b"different declarations")
            with self.assertRaisesRegex(ValueError, "content changed"):
                _checked_binding(directory, metadata)


class LateChildReferenceTests(unittest.TestCase):
    root = 10**79 + 9
    policy = ECMAllocation(mode=LATE_CHILD_REFERENCE_ECM, pretest_work=0)

    def test_route_is_scoped_to_the_measured_inputs_and_schedule(self):
        for width in range(71, 79):
            n = 10 ** (width - 1) + 1
            with self.subTest(width=width):
                self.assertEqual(
                    late_child.matches(n, self.root, late_child.TIERS),
                    72 <= width <= 77,
                )
        n = 10**71 + 1
        self.assertFalse(
            late_child.matches(n - 1, self.root, late_child.TIERS)
        )
        self.assertFalse(late_child.matches(n, n, late_child.TIERS))
        self.assertFalse(
            late_child.matches(n, self.root, late_child.TIERS[:2])
        )

    def test_scope_requires_an_automatic_whole_native_owner(self):
        config = PortfolioConfig(allocation=self.policy)
        with self.assertRaisesRegex(ValueError, "automatic whole-native"):
            factorize_bounded(self.root, config=config, ecm_executor=None)
        with self.assertRaisesRegex(ValueError, "automatic whole-native"):
            factorize_bounded(
                self.root, config=replace(config, ecm_kernel="python")
            )

    def test_selected_route_inherits_the_exact_incumbent_assignments(self):
        n = 10**75 + 7
        lineage, seed = f"{self.root}/{n}/1", 7
        config = PortfolioConfig(allocation=self.policy).for_input(self.root)
        self.assertEqual(config.ecm_tiers, late_child.TIERS)
        incumbent = Manifest(
            n,
            seed,
            lineage,
            arithmetic_options(replace(config, ecm_kernel="c-gmp-full"), None),
        )
        saved = {"native": "checkpoint"}

        with (
            Budget(seconds=2, cpu_seconds=2) as budget,
            patch.object(
                ReferenceECMExecutor, "_run", autospec=True
            ) as execute,
        ):
            execute.return_value = SimpleNamespace(stats={"ecm_execution": {}})
            result = late_child.run(
                n,
                config=config,
                budget=budget,
                seed=seed,
                lineage=lineage,
                checkpoint=saved,
            )

        engine, manifest, _, checkpoint, _ = execute.call_args.args
        self.assertEqual((engine.workers, engine.stage_one), (8, "prac-arm64"))
        self.assertIs(checkpoint, saved)
        self.assertEqual(manifest.identity, incumbent.identity)
        for position in (0, 109, 139):
            self.assertEqual(
                manifest.assignment(position), incumbent.assignment(position)
            )
        self.assertEqual(
            result.stats["ecm_execution"]["reason"], LATE_CHILD_REFERENCE_ECM
        )

    def test_padded_route_keeps_the_manifest_at_both_width_boundaries(self):
        padded = ECMAllocation(
            mode=LATE_CHILD_REFERENCE_ECM_PADDED, pretest_work=0
        )
        ordinary = PortfolioConfig(allocation=self.policy).for_input(self.root)
        config = replace(ordinary, allocation=padded)
        for bits in range(252, 258):
            with self.subTest(bits=bits):
                n = (1 << (bits - 1)) + 1
                lineage = f"{self.root}/{n}/1"
                manifest = Manifest(
                    n,
                    7,
                    lineage,
                    arithmetic_options(
                        replace(ordinary, ecm_kernel="python"), None
                    ),
                )
                with (
                    Budget(seconds=2) as budget,
                    patch.object(
                        ReferenceECMExecutor, "_run", autospec=True
                    ) as execute,
                ):
                    execute.return_value = SimpleNamespace(
                        stats={"ecm_execution": {}}
                    )
                    result = late_child.run(
                        n,
                        config=config,
                        budget=budget,
                        seed=7,
                        lineage=lineage,
                        checkpoint=None,
                    )
                executor, actual, *_ = execute.call_args.args
                self.assertEqual(actual.identity, manifest.identity)
                self.assertEqual(
                    actual.assignment(139), manifest.assignment(139)
                )
                if 253 <= bits <= 256:
                    self.assertEqual(
                        executor.stage_one, PADDED_ZERO_WORD_PROGRAM
                    )
                    self.assertEqual(
                        executor.paired_tiers, (((10_000, 554_000), 630),)
                    )
                    self.assertEqual(
                        result.stats["ecm_execution"]["reason"], padded.mode
                    )
                else:
                    self.assertEqual(executor.stage_one, "prac-arm64")
                    self.assertFalse(executor.paired_tiers)


class NativePretestCurveLimitTests(unittest.TestCase):
    tiers = ((200, 7700, 2), (2000, 81000, 3), (10000, 554000, 4))
    config = PortfolioConfig(ecm_kernel="python", ecm_tiers=tiers)
    policy = ECMAllocation(mode="native-siqs-pretest", pretest_work=10**8)
    extended = ECMAllocation(
        mode=EXTENDED_RANGE_CHILD_PRETEST, pretest_work=10**8
    )
    short_descendant = ECMAllocation(
        mode=SHORT_DESCENDANT_PRETEST, pretest_work=10**8
    )
    child = 10**70 + 1

    def record(self, calls, stopped_at=None):
        @contextmanager
        def opening(b1, b2, budget, **settings):
            def run(n, sigmas, ledger, *, checkpoint):
                assignments = tuple(sigmas)
                calls.append((b1, assignments))
                if b1 == stopped_at:
                    raise BudgetExhaustedError("wall_limit")
                return SimpleNamespace(
                    factor=None,
                    reason="curves_exhausted",
                    completed=len(assignments),
                    saturated=0,
                    checkpoint=None,
                )

            yield SimpleNamespace(
                run=run,
                build="paired-test-build",
                entries=1,
                peak_workers=1,
                discarded_actions=0,
                polynomial_work=0,
                discarded_polynomial_work=0,
            )

        return patch("v2.ecm.reference_native.executor.NativeECM", opening)

    def test_only_native_pretest_clips_the_full_curve_stream(self):
        executor = ReferenceECMExecutor(seed=7, native_pretest_curve_limit=3)
        full, clipped = [], []
        with Budget(seconds=2, cpu_seconds=2) as budget, self.record(full):
            executor.run(MISSED_MODULUS, config=self.config, budget=budget)

        with Budget(seconds=2, cpu_seconds=2) as budget, self.record(clipped):
            ledger = PretestBudget(budget, self.policy, fallback=True)
            result = executor.run(
                MISSED_MODULUS, config=self.config, budget=ledger
            )
        self.assertEqual(result.reason, "curves_exhausted")
        self.assertEqual(clipped, [full[0], (full[1][0], full[1][1][:1])])
        execution = result.stats["ecm_execution"]
        self.assertEqual(execution["pretest_curve_limit"], 3)
        self.assertEqual(
            [tier["completed"] for tier in execution["tier_decisions"]],
            [2, 1, 0],
        )

    def test_resume_keeps_the_admitted_limit(self):
        executor = ReferenceECMExecutor(seed=7, native_pretest_curve_limit=3)
        initial = []
        with (
            Budget(seconds=2, cpu_seconds=2) as budget,
            self.record(initial, stopped_at=2000),
        ):
            ledger = PretestBudget(budget, self.policy, fallback=True)
            stopped = executor.run(
                MISSED_MODULUS, config=self.config, budget=ledger
            )
        self.assertEqual(stopped.reason, "wall_limit")
        self.assertEqual(
            stopped.checkpoint["payload"]["pretest_curve_limit"], 3
        )

        replay = []
        with Budget(seconds=2, cpu_seconds=2) as budget, self.record(replay):
            changed = ReferenceECMExecutor(
                seed=7, native_pretest_curve_limit=4
            )
            with self.assertRaisesRegex(ValueError, "pretest curve limit"):
                changed.run(
                    MISSED_MODULUS,
                    config=self.config,
                    budget=budget,
                    checkpoint=stopped.checkpoint,
                )
            resumed = executor.run(
                MISSED_MODULUS,
                config=self.config,
                budget=budget,
                checkpoint=stopped.checkpoint,
            )
        self.assertEqual(replay, initial[1:])
        self.assertEqual(resumed.reason, "curves_exhausted")

    def test_resume_from_outside_admission_keeps_the_uncapped_search(self):
        executor = ReferenceECMExecutor(seed=7, native_pretest_curve_limit=3)
        initial = []
        with (
            Budget(seconds=2, cpu_seconds=2) as budget,
            self.record(initial, stopped_at=2000),
        ):
            stopped = executor.run(
                MISSED_MODULUS, config=self.config, budget=budget
            )
        self.assertIsNone(stopped.checkpoint["payload"]["pretest_curve_limit"])

        replay = []
        with Budget(seconds=2, cpu_seconds=2) as budget, self.record(replay):
            ledger = PretestBudget(budget, self.policy, fallback=True)
            result = executor.run(
                MISSED_MODULUS,
                config=self.config,
                budget=ledger,
                checkpoint=stopped.checkpoint,
            )
        self.assertEqual(replay[0], initial[1])
        self.assertEqual(result.reason, "curves_exhausted")
        self.assertEqual(
            [
                tier["completed"]
                for tier in result.stats["ecm_execution"]["tier_decisions"]
            ],
            [2, 3, 4],
        )

    def test_child_cap_requires_configured_width_and_extended_admission(self):
        executor = ReferenceECMExecutor(
            seed=7, native_child_pretest_curve_limits={71: 3}
        )
        streams = {}
        for n, policy, counts, limit in (
            (self.child, None, [2, 3, 4], None),
            (self.child, self.policy, [2, 3, 4], None),
            (10**41 + 1, self.extended, [2, 3, 4], None),
            (self.child, self.extended, [2, 1, 0], 3),
            (self.child, self.short_descendant, [2, 1, 0], 3),
        ):
            with self.subTest(n=n, policy=policy):
                calls = []
                with (
                    Budget(seconds=2, cpu_seconds=2) as budget,
                    self.record(calls),
                ):
                    ledger = (
                        PretestBudget(budget, policy, fallback=True)
                        if policy is not None
                        else budget
                    )
                    result = executor.run(n, config=self.config, budget=ledger)
                execution = result.stats["ecm_execution"]
                tiers = execution["tier_decisions"]
                self.assertEqual([tier["completed"] for tier in tiers], counts)
                self.assertEqual(execution.get("pretest_curve_limit"), limit)
                streams[n, policy] = calls

        full = streams[self.child, None]
        self.assertEqual(
            streams[self.child, self.extended],
            [full[0], (full[1][0], full[1][1][:1])],
        )
        self.assertEqual(
            streams[self.child, self.short_descendant],
            streams[self.child, self.extended],
        )

    def test_child_resume_requires_same_curve_limits(self):
        executor = ReferenceECMExecutor(
            seed=7, native_child_pretest_curve_limits={71: 3}
        )
        initial = []
        with (
            Budget(seconds=2, cpu_seconds=2) as budget,
            self.record(initial, stopped_at=2000),
        ):
            ledger = PretestBudget(budget, self.extended, fallback=True)
            stopped = executor.run(
                self.child, config=self.config, budget=ledger
            )
        saved = stopped.checkpoint
        self.assertEqual(saved["payload"]["pretest_curve_limit"], 3)
        self.assertEqual(stopped.reason, "wall_limit")

        restored = []
        with Budget(seconds=2, cpu_seconds=2) as budget, self.record(restored):
            for changed in (
                ReferenceECMExecutor(seed=7, native_pretest_curve_limit=3),
                ReferenceECMExecutor(
                    seed=7, native_child_pretest_curve_limits={42: 3, 71: 3}
                ),
                ReferenceECMExecutor(
                    seed=7, native_child_pretest_curve_limits={71: 4}
                ),
            ):
                with self.assertRaises(ValueError):
                    changed.run(
                        self.child,
                        config=self.config,
                        budget=budget,
                        checkpoint=saved,
                    )
            resumed = executor.run(
                self.child, config=self.config, budget=budget, checkpoint=saved
            )
        self.assertEqual(restored, initial[1:])
        self.assertEqual(resumed.reason, "curves_exhausted")


@unittest.skipUnless(
    (build_directory(curve_families=True) / "manifest.json").is_file(),
    "native ECM with CURVE_FAMILY curves",
)
class NativeF2SourceTests(unittest.TestCase):
    def test_pretest_limit_keeps_the_full_tiers_curve_family_permutation(self):
        config = PortfolioConfig(
            ecm_kernel="python", ecm_tiers=((200, 7700, 6), (2000, 81000, 4))
        )
        executor = ReferenceECMExecutor(
            seed=7,
            curve_tiers={(200, 7700): "cd"},
            native_pretest_curve_limit=4,
        )
        policy = ECMAllocation(mode="native-siqs-pretest", pretest_work=10**8)
        with patch(
            "v2.ecm.reference_native.owner.curve_family_permutation",
            wraps=curve_family_permutation,
        ) as permutations:
            with Budget(seconds=5, cpu_seconds=5) as budget:
                full = executor.run(
                    MISSED_MODULUS, config=config, budget=budget
                )
            with Budget(seconds=5, cpu_seconds=5) as budget:
                ledger = PretestBudget(budget, policy, fallback=True)
                prefix = executor.run(
                    MISSED_MODULUS, config=config, budget=ledger
                )
        self.assertEqual(permutations.call_count, 2)
        self.assertEqual(
            permutations.call_args_list[0], permutations.call_args_list[1]
        )
        self.assertEqual(full.reason, "curves_exhausted")
        self.assertEqual(prefix.reason, "curves_exhausted")
        self.assertEqual(
            [
                tier["completed"]
                for tier in prefix.stats["ecm_execution"]["tier_decisions"]
            ],
            [4, 0],
        )

    def test_replayed_prefix_retains_a_cross_prefix_duplicate(self):
        # The two distinct Cd parameters reduce to the same value modulo 101.
        # A suffix-only source would miss the earlier duplicate.
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            NativeECM(2, 2, budget, curve_family="cd") as owner,
        ):
            code, ffi = owner.lib, owner.ffi
            for prefix in (0, 1):
                with self.subTest(prefix=prefix):
                    source = ffi.new("ref_curve_family_source **")
                    self.assertEqual(
                        code.ref_curve_family_source_begin(
                            source,
                            owner.batch,
                            owner.plan,
                            b"\x65",
                            1,
                            2,
                            0,
                            101,
                            2,
                            prefix,
                        ),
                        0,
                    )
                    try:
                        progress = ffi.new("ref_progress *")
                        status = 0
                        while status == 0:
                            status = owner.step(owner.batch, 16, 4, progress)
                        self.assertEqual(status, 1)
                        self.assertEqual(progress.completed, 2 - prefix)
                        details = ffi.new("ref_curve_family_source_progress *")
                        code.ref_curve_family_source_read(source[0], details)
                        self.assertEqual(details.duplicates, 1)
                        self.assertEqual(
                            bool(details.replay_actions), bool(prefix)
                        )
                    finally:
                        owner.abandon(owner.batch)
                        code.ref_curve_family_source_destroy(source[0])

    def test_interruption_resumes_only_the_unsettled_suffix(self):
        stream = tuple(range(6, 14))
        settings = dict(curve_family="gkl4-quotient", stage_one="prac")
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            NativeECM(1000, 10000, budget, **settings) as owner,
        ):
            n = MISSED_MODULUS
            clean = owner.run(n, stream, budget)
            self.assertEqual(owner.source_progress["replay_actions"], 0)
            step = owner.step

            def stop_after_prefix(batch, actions, millis, progress):
                status = step(batch, min(actions, 16), millis, progress)
                if progress.completed == 3:
                    budget.cancelled = lambda: True
                return status

            with patch.object(owner, "step", stop_after_prefix):
                stopped = owner.run(n, stream, budget)
            self.assertEqual(
                (stopped.reason, stopped.completed), ("cancelled", 2)
            )
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            NativeECM(1000, 10000, budget, **settings) as owner,
        ):
            self.assertEqual(
                owner.run(n, stream, budget, checkpoint=stopped.checkpoint),
                clean,
            )
            self.assertGreater(owner.source_progress["replay_actions"], 0)
            self.assertGreater(
                budget.used, stopped.checkpoint["payload"]["charges"]["work"]
            )

    def test_setup_respects_outer_action_ceiling(self):
        with Budget(seconds=5, cpu_seconds=5) as budget:
            ledger = PretestBudget(
                budget,
                ECMAllocation(mode="pretest", pretest_work=7),
                fallback=True,
            )
            with NativeECM(
                20, 100, ledger, curve_family="suyama11-quotient"
            ) as owner:
                with self.assertRaisesRegex(
                    HandoffRequiredError, "pretest_work"
                ):
                    owner.run(MISSED_MODULUS, [11], ledger)
                self.assertEqual(budget.used, 7)
                self.assertEqual(owner._settled_prefix, (0, 0))
                self.assertGreater(owner.source_progress["work"], 0)

    def test_source_team_preserves_ordered_exhaustion_and_work(self):
        n = MISSED_MODULUS
        stream = tuple(range(6, 14))
        signatures = []
        for workers in (1, 3):
            with (
                Budget(seconds=5, cpu_seconds=5) as budget,
                NativeECM(
                    1000,
                    10000,
                    budget,
                    workers=workers,
                    curve_family="cd",
                    stage_one="prac",
                ) as owner,
            ):
                result = owner.run(n, stream, budget)
                self.assertEqual(result.reason, "curves_exhausted")
                self.assertEqual(result.completed, len(stream))
                self.assertEqual(owner.peak_workers, workers)
                self.assertEqual(owner.discarded_actions, 0)
                signatures.append((result, budget.used, owner.source_progress))
        self.assertEqual(signatures[0], signatures[1])

    def test_source_team_resumes_after_settling_a_wave(self):
        n = MISSED_MODULUS
        stream = tuple(range(6, 15))
        settings = dict(workers=3, curve_family="cd", stage_one="prac")
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            NativeECM(1000, 10000, budget, **settings) as owner,
        ):
            clean = owner.run(n, stream, budget)
            self.assertEqual(clean.reason, "curves_exhausted")
            step = owner.step

            def stop_after_waves(batch, actions, millis, progress):
                status = step(batch, min(actions, 32), millis, progress)
                if progress.completed >= 6:
                    budget.cancelled = lambda: True
                return status

            with patch.object(owner, "step", stop_after_waves):
                stopped = owner.run(n, stream, budget)
            self.assertEqual(stopped.reason, "cancelled")
            self.assertLess(stopped.completed, len(stream))
            self.assertGreaterEqual(stopped.completed, 3)
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            NativeECM(1000, 10000, budget, **settings) as owner,
        ):
            restored = owner.run(
                n, stream, budget, checkpoint=stopped.checkpoint
            )
            self.assertEqual(restored, clean)
            self.assertGreater(owner.source_progress["replay_actions"], 0)


@unittest.skipUnless((BUILD / "manifest.json").is_file(), "native ECM build")
class NativeReferenceTests(unittest.TestCase):
    def budget(self, *, cancelled=None):
        budget = Budget(seconds=5, cpu_seconds=5, rss_bytes=8 * 2**30)
        budget.cancelled = cancelled
        self.addCleanup(budget.close)
        return budget

    def test_fixed_curve_outcomes(self):
        cases = json.loads(FIXTURES.read_text())["cases"]
        budget = self.budget()
        with NativeECM(11, 47, budget) as owner:
            for case in cases:
                if case.get("digits") not in (60, 80, 100):
                    continue
                with self.subTest(case=case["id"]):
                    n = case["n"]
                    sigma = random.Random(case["seed"]).randrange(6, 2**63)
                    result = owner.run(n, [sigma], budget)
                    self.assertEqual(result.factor, case["factor"])
                    self.assertEqual(result.completed, 1)
                    self.assertEqual((result.factor or 1) * result.cofactor, n)
                    if case["stage"] == "stage_two":
                        # Prime-power execution encounters X=0 modulo the
                        # smaller factor before the next odd multiplication.
                        curve = setup_curve(n, sigma)
                        point = scalar_multiply(8, *curve.point, n, curve.a24)
                        x, z = scalar_multiply(9, *point, n, curve.a24)
                        self.assertEqual(gcd(x, n), result.factor)
                        self.assertEqual(gcd(z, n), 1)
                        self.assertEqual(result.factor_stage, 1)

    def test_stage_two_and_setup_recovery(self):
        budget = self.budget()
        with NativeECM(11, 47, budget) as owner:
            result = owner.run(101 * 1009, [808], budget)
            self.assertEqual((result.factor, result.factor_stage), (101, 0))
            # Compare a genuine stage-two hit after an invertible stage one.
            result = owner.run(137 * 1009, [7], budget)
            self.assertEqual((result.factor, result.factor_stage), (137, 2))

    def test_mapped_chart_reaches_the_same_stage_two_factor(self):
        n = 137 * 1009
        curve = setup_curve(n, 7)
        packet = chart_record(n, 0, 1, *curve.point, curve.a24)
        budget = self.budget()
        with NativeECM(11, 47, budget, workers=4) as owner:
            expected = owner.run(n, [7], budget)
            direct = owner.run_charts(n, packet, budget)
        self.assertEqual(direct, expected)
        self.assertEqual((direct.factor, direct.factor_stage), (137, 2))

    def test_suyama_records_use_native_sigma_setup(self):
        budget = self.budget()
        with NativeECM(11, 47, budget, workers=4) as owner:
            # One-byte moduli have only four payload bytes. Wider records
            # admit the full unsigned word, including a setup divisor.
            for n, sigmas in ((101, [7, 8]), (137 * 1009, [2**63, 137])):
                with self.subTest(n=n):
                    ordinary = owner.run(n, sigmas, budget)
                    packet = b"".join(suyama_record(n, s) for s in sigmas)
                    direct = owner.run_charts(n, packet, budget)
                    self.assertEqual(direct, ordinary)

    def test_chart_admission_rejects_invalid_input_and_can_rebind(self):
        n = 137 * 1009
        budget = self.budget()
        with NativeECM(11, 47, budget, workers=4) as owner:
            factor = chart_record(n, 0, 2, 137)
            with self.assertRaisesRegex(TypeError, "immutable"):
                owner.run_charts(n, bytearray(factor), budget)
            with self.assertRaisesRegex(ValueError, "complete chart records"):
                owner.run_charts(n, factor[:-1], budget)
            for packet in (
                chart_record(n, 2, 2, 137),
                suyama_record(n, 5),
                suyama_record(n, 2**64 + 7),
                chart_record(n, 0, 0),
                chart_record(n, 1, 2, 137),
            ):
                with self.assertRaisesRegex(ArithmeticError, "rejected batch"):
                    owner.run_charts(n, packet, budget)
            with self.assertRaisesRegex(ArithmeticError, "native step failed"):
                owner.run_charts(n, chart_record(n, 0, 2, 8), budget)

            records = chart_record(n, 0, 3) + chart_record(n, 0, 4) + factor
            result = owner.run_charts(n, records, budget)
        self.assertEqual((result.factor, result.factor_stage), (137, 0))
        self.assertEqual((result.completed, result.saturated), (3, 1))

    def test_batch_square_rejects_large_sigma_and_exposes_setup_divisor(self):
        budget = self.budget()
        n = 101 * 1009
        with NativeECM(11, 47, budget, curve_family="batch-square") as owner:
            with self.assertRaisesRegex(ValueError, "32 bits"):
                owner.run(n, [2**32], budget)
            result = owner.run(n, [101], budget)
            self.assertEqual((result.factor, result.factor_stage), (101, 0))
            self.assertEqual(result.factor * result.cofactor, n)

    def test_batch_ladder_recovers_a_saturated_whole_exponent(self):
        budget = self.budget()
        n = 101 * 137
        sigma = 7
        d = sigma**2 * pow(2**64, -1, n) % n
        _, z = scalar_multiply(lcm(*range(1, 12)), 2, 1, n, d)
        self.assertEqual(gcd(z, n), n)

        with NativeECM(
            11,
            11,
            budget,
            curve_family="batch-square",
            stage_one="batch-ladder",
        ) as owner:
            factor = owner.run(n, [sigma], budget)
            self.assertEqual((factor.factor, factor.factor_stage), (137, 1))
            self.assertGreater(budget.used, 2)
            self.assertEqual(factor.factor * factor.cofactor, n)

    def test_batch_2_recovers_nonunit_parameter_denominators(self):
        budget = self.budget()
        with NativeECM(
            11, 11, budget, curve_family="batch-2", stage_one="batch-ladder"
        ) as owner:
            # On y^2 = x^3 + 36, these multiples kill opposite parts of
            # the parameter map. Check the divisor before using its inverse.
            for prime, sigma in ((11, 8), (43, 7)):
                with self.subTest(prime=prime, sigma=sigma):
                    n = prime * 1_000_000_007
                    split = owner.run(n, [sigma], budget)
                    self.assertEqual(
                        (split.factor, split.factor_stage), (prime, 0)
                    )
                    self.assertEqual(split.factor * split.cofactor, n)

    def test_closing_one_checked_image_keeps_another_owner_usable(self):
        budget = self.budget()
        with NativeECM(11, 47, budget) as remaining:
            with NativeECM(11, 47, budget) as closing:
                first = closing.run(137 * 1009, [7], budget)
            self.assertEqual(remaining.run(137 * 1009, [7], budget), first)

    def test_prac_stage_preserves_a_fixed_unsuccessful_curve(self):
        stream = [5157293332585384241]
        results = []
        for program in ("prime-powers", "prac"):
            budget = self.budget()
            with NativeECM(10000, 554000, budget, stage_one=program) as owner:
                found = owner.run(MISSED_MODULUS, stream, budget)
                self.assertEqual(found.cofactor, MISSED_MODULUS)
                self.assertEqual(found.reason, "curves_exhausted")
                results.append((found, budget.used))
        self.assertEqual(results[0], results[1])

    def test_normalized_wheel_finds_factor(self):
        budget = self.budget()
        n = 1301 * 1_000_003
        curve = setup_curve(n, 8)
        point = scalar_multiply(27720, *curve.point, n, curve.a24)
        self.assertEqual(gcd(point[1], n), 1)
        multiple = scalar_multiply(113, *point, n, curve.a24)
        self.assertEqual(gcd(multiple[1], n), 1301)
        with NativeECM(11, 550, budget) as owner:
            result = owner.run(n, [8], budget)
        self.assertEqual((result.factor, result.factor_stage), (1301, 2))

    def test_wider_wheels_cover_large_prime_continuations(self):
        n = 13_933 * 1_000_000_007
        curve = setup_curve(n, 8)
        point = scalar_multiply(27720, *curve.point, n, curve.a24)
        self.assertEqual(gcd(point[0] * point[1], n), 1)
        multiple = scalar_multiply(1163, *point, n, curve.a24)
        self.assertEqual(gcd(multiple[1], n), 13_933)

        budget = self.budget()
        for wheel in (210, 630, 2310):
            with self.subTest(wheel=wheel):
                with NativeECM(11, 1400, budget, paired_wheel=wheel) as owner:
                    result = owner.run(n, [8], budget)
                self.assertEqual(
                    (result.factor, result.factor_stage), (13_933, 2)
                )

    def test_pthread_curves_match_serial_completed_work(self):
        n = 440054034826859056921224347106145832973598799449799064289819
        stream = [
            random.Random(seed).randrange(6, 2**63) for seed in range(20, 29)
        ]
        for wheel in (210, 2310):
            outcomes = []
            for workers in (1, 4):
                budget = self.budget()
                with NativeECM(
                    1000, 10_000, budget, workers=workers, paired_wheel=wheel
                ) as owner:
                    result = owner.run(n, stream, budget)
                    self.assertEqual(result.reason, "curves_exhausted")
                    self.assertEqual(owner.peak_workers, workers)
                    self.assertEqual(owner.discarded_actions, 0)
                    outcomes.append((result, budget.used))
            self.assertEqual(outcomes[0], outcomes[1])

    def test_pthread_success_retires_prefix_and_charges_discarded_work(self):
        budget = self.budget()
        with NativeECM(11, 47, budget, workers=4) as owner:
            result = owner.run(101 * 1009, [808, 8072], budget)
            self.assertEqual((result.completed, result.factor), (1, 101))
            self.assertEqual(owner.peak_workers, 2)
            self.assertEqual(owner.discarded_actions, 1)
            self.assertEqual(budget.used, 2)

    def test_unfinished_slices_use_normal_polling_until_publication(self):
        budget = self.budget()
        with NativeECM(10000, 554000, budget) as owner:
            with patch.object(
                budget, "publication", wraps=budget.publication
            ) as publication:
                result = owner.run(
                    MISSED_MODULUS, [5157293332585384241], budget
                )
            self.assertEqual(result.reason, "curves_exhausted")
            self.assertGreater(owner.entries, 1)
            publication.assert_called_once_with()

    def test_publication_refusal_withholds_a_native_factor(self):
        budget = self.budget()
        with NativeECM(11, 47, budget) as owner:
            with patch.object(
                budget,
                "publication",
                side_effect=BudgetExhaustedError("rss_limit"),
            ):
                stopped = owner.run(137 * 1009, [7], budget)

            self.assertEqual(stopped.reason, "rss_limit")
            self.assertIsNone(stopped.factor)
            self.assertEqual(stopped.completed, 0)
            self.assertEqual(stopped.cofactor, 137 * 1009)
            self.assertGreater(budget.used, 0)

    def test_interruption_preserves_work_and_rejects_changed_stream(self):
        n = 440054034826859056921224347106145832973598799449799064289819
        stream = [5157293332585384241, 5157293332585384241]
        budget = self.budget()
        with NativeECM(1000, 10000, budget) as owner:
            budget.cancelled = lambda: budget.used > 0
            stopped = owner.run(n, stream, budget)
            self.assertEqual(stopped.reason, "cancelled")
            self.assertEqual(stopped.completed, 0)
            self.assertEqual(stopped.cofactor, n)
            saved = stopped.checkpoint
            self.assertGreater(saved["payload"]["charges"]["work"], 0)
            budget.cancelled = None
            with self.assertRaises(ValueError):
                owner.run(n, stream[:1], budget, checkpoint=saved)
            damaged = copy.deepcopy(saved)
            damaged["payload"]["completed"] += 1
            with self.assertRaises(ValueError):
                owner.run(n, stream, budget, checkpoint=damaged)

        resumed = self.budget()
        with NativeECM(1000, 10000, resumed) as owner:
            result = owner.run(n, stream, resumed, checkpoint=saved)
            self.assertEqual(result.reason, "curves_exhausted")
            self.assertEqual(result.completed, 2)
            self.assertGreater(resumed.used, budget.used)


@unittest.skipUnless(
    all(
        (
            build_directory(polynomial=polynomial, arm64_prac=arm64)
            / "manifest.json"
        ).is_file()
        for polynomial in (False, True)
        for arm64 in (False, True)
    ),
    "the ordinary and ARM64 native ECM images",
)
class NativeARM64PracTests(unittest.TestCase):
    def test_arm64_prac_keeps_outcomes_and_work_and_binds_resumes(self):
        n = int(
            "1660085685130451025110528285210703658892"
            "7681602203753652004381169965308820744319"
        )
        sigmas = [5157293332585384241, 808, 7]
        for wide in (False, True):
            with self.subTest(polynomial=wide):
                options = (
                    dict(
                        polynomial=(210, 24), polynomial_extension="dickson-3"
                    )
                    if wide
                    else {}
                )
                with (
                    Budget(seconds=5, cpu_seconds=5) as base_budget,
                    NativeECM(
                        1000, 12100, base_budget, stage_one="prac", **options
                    ) as base,
                    Budget(seconds=5, cpu_seconds=5) as fast_budget,
                    NativeECM(
                        1000,
                        12100,
                        fast_budget,
                        stage_one="prac-arm64",
                        **options,
                    ) as fast,
                ):
                    self.assertNotEqual(base.build, fast.build)
                    expected = base.run(n, sigmas, base_budget)
                    self.assertIsNone(expected.checkpoint)
                    self.assertEqual(
                        fast.run(n, sigmas, fast_budget), expected
                    )
                    self.assertEqual(fast_budget.used, base_budget.used)
                    self.assertEqual(
                        fast.polynomial_work, base.polynomial_work
                    )

                    before_stop = fast_budget.used
                    fast_budget.cancelled = (
                        lambda: fast_budget.used > before_stop
                    )
                    stopped = fast.run(n, sigmas, fast_budget)
                    self.assertEqual(stopped.reason, "cancelled")
                    self.assertEqual(
                        stopped.checkpoint["payload"]["identity"]["stage_one"],
                        "prac-arm64",
                    )
                    with self.assertRaisesRegex(
                        ValueError, "identity changed"
                    ):
                        base.run(
                            n,
                            sigmas,
                            base_budget,
                            checkpoint=stopped.checkpoint,
                        )
                    with Budget(seconds=5, cpu_seconds=5) as resumed:
                        self.assertEqual(
                            fast.run(
                                n,
                                sigmas,
                                resumed,
                                checkpoint=stopped.checkpoint,
                            ),
                            expected,
                        )

    def test_paired_search_through_polynomial_image_binds_resume(self):
        n = MISSED_MODULUS
        sigmas = (6, 7, 8)
        settings = {"stage_one": "prac-arm64"}
        manifest = build_directory(polynomial=True, arm64_prac=True) / (
            "manifest.json"
        )
        polynomial_build = json.loads(manifest.read_text())["library_sha256"]
        with (
            Budget(seconds=5) as control,
            NativeECM(200, 7700, control, **settings) as paired,
            Budget(seconds=5) as alternate,
            NativeECM(
                200,
                7700,
                alternate,
                paired_in_polynomial_image=True,
                **settings,
            ) as same_image,
        ):
            self.assertEqual(same_image.build, polynomial_build)
            self.assertNotEqual(same_image.build, paired.build)
            expected = paired.run(n, sigmas, control)
            self.assertIsNone(expected.checkpoint)
            self.assertEqual(same_image.run(n, sigmas, alternate), expected)
            self.assertEqual(alternate.used, control.used)
            self.assertEqual(same_image.polynomial_work, 0)

            previous = alternate.used
            alternate.cancelled = lambda: alternate.used > previous
            stopped = same_image.run(n, sigmas, alternate)
            self.assertEqual(stopped.reason, "cancelled")
            with (
                Budget(seconds=5) as resumed,
                self.assertRaisesRegex(ValueError, "identity changed"),
            ):
                paired.run(n, sigmas, resumed, checkpoint=stopped.checkpoint)
            with Budget(seconds=5) as resumed:
                self.assertEqual(
                    same_image.run(
                        n, sigmas, resumed, checkpoint=stopped.checkpoint
                    ),
                    expected,
                )


@unittest.skipUnless(
    all(
        (
            build_directory(
                polynomial=True, arm64_prac=True, padded_point_radix=padded
            )
            / "manifest.json"
        ).is_file()
        for padded in (False, True)
    ),
    "the ordinary and padded ARM64 polynomial ECM images",
)
class NativePaddedARM64PracTests(unittest.TestCase):
    # A stage-two witness from the 40K/3M replay with another cofactor
    # chosen to put the modulus in the interval that requires padding.
    modulus = int(
        "2894802230932904885589274625217197696331"
        "7496166410703364223278626714758292443"
    )

    @unittest.skipUnless(
        (
            build_directory(
                polynomial=True,
                arm64_prac=True,
                padded_point_radix=True,
                padded_zero_word=True,
            )
            / "manifest.json"
        ).is_file(),
        "the zero-word padded ARM64 polynomial ECM image",
    )
    def test_zero_word_polynomial_keeps_exact_work_and_binds_resume(self):
        n = self.modulus
        sigmas = (2295106815967241656, 6063828562628301635)
        options = dict(
            polynomial=(4620, 480),
            polynomial_codec="rns",
            polynomial_extension="dickson-3",
        )
        with (
            Budget(seconds=5) as control_budget,
            NativeECM(
                40_000,
                3_000_000,
                control_budget,
                stage_one="prac-arm64-padded",
                **options,
            ) as control,
            Budget(seconds=5) as new_budget,
            NativeECM(
                40_000,
                3_000_000,
                new_budget,
                stage_one=PADDED_ZERO_WORD_PROGRAM,
                **options,
            ) as padded,
        ):
            expected = control.run(n, sigmas, control_budget)
            self.assertEqual(
                (expected.factor, expected.factor_stage, expected.completed),
                (12177314165064763271841989, 2, 2),
            )
            self.assertNotEqual(control.build, padded.build)
            self.assertEqual(padded.run(n, sigmas, new_budget), expected)
            self.assertEqual(padded.polynomial_work, control.polynomial_work)
            self.assertEqual(new_budget.used, control_budget.used)

            with Budget(seconds=5) as interrupted:
                interrupted.cancelled = lambda: interrupted.used > 0
                stopped = padded.run(n, sigmas, interrupted)
            self.assertEqual(stopped.reason, "cancelled")
            self.assertEqual(
                stopped.checkpoint["payload"]["identity"]["stage_one"],
                PADDED_ZERO_WORD_PROGRAM,
            )
            with (
                Budget(seconds=5) as resumed,
                self.assertRaisesRegex(ValueError, "identity changed"),
            ):
                control.run(n, sigmas, resumed, checkpoint=stopped.checkpoint)
            with Budget(seconds=5) as resumed:
                actual = padded.run(
                    n, sigmas, resumed, checkpoint=stopped.checkpoint
                )
            self.assertEqual(actual, expected)

    def test_padded_cubic_keeps_the_split_and_binds_resume(self):
        n = self.modulus
        sigmas = (2295106815967241656, 6063828562628301635)
        options = dict(
            polynomial=(4620, 480),
            polynomial_codec="rns",
            polynomial_extension="dickson-3",
        )
        with (
            Budget(seconds=5) as standard_budget,
            NativeECM(
                40_000,
                3_000_000,
                standard_budget,
                stage_one="prac-arm64",
                **options,
            ) as standard,
            Budget(seconds=5) as padded_budget,
            NativeECM(
                40_000,
                3_000_000,
                padded_budget,
                stage_one="prac-arm64-padded",
                **options,
            ) as padded,
        ):
            self.assertNotEqual(standard.build, padded.build)
            expected = standard.run(n, sigmas, standard_budget)
            self.assertEqual(expected.factor, 12177314165064763271841989)
            self.assertEqual(expected.factor_stage, 2)
            self.assertEqual(expected.completed, 2)
            self.assertEqual(padded.run(n, sigmas, padded_budget), expected)
            self.assertEqual(padded_budget.used, standard_budget.used)
            self.assertEqual(padded.polynomial_work, standard.polynomial_work)

            before = padded_budget.used
            padded_budget.cancelled = lambda: padded_budget.used > before
            stopped = padded.run(n, sigmas, padded_budget)
            self.assertEqual(stopped.reason, "cancelled")
            self.assertEqual(
                stopped.checkpoint["payload"]["identity"]["stage_one"],
                "prac-arm64-padded",
            )
            with (
                Budget(seconds=5) as resumed,
                self.assertRaisesRegex(ValueError, "identity changed"),
            ):
                standard.run(n, sigmas, resumed, checkpoint=stopped.checkpoint)
            with Budget(seconds=5) as resumed:
                actual = padded.run(
                    n, sigmas, resumed, checkpoint=stopped.checkpoint
                )
            self.assertEqual(actual, expected)

    def test_padded_executor_uses_the_selected_paired_image(self):
        config = replace(
            PortfolioConfig(),
            ecm_tiers=((200, 7_700, 2),),
            ecm_kernel="python",
        )
        settings = dict(workers=2, paired_in_polynomial_image=True)
        standard = ReferenceECMExecutor(stage_one="prac-arm64", **settings)
        padded = ReferenceECMExecutor(
            stage_one="prac-arm64-padded", **settings
        )
        self.assertNotEqual(standard.identity, padded.identity)
        manifest = (
            build_directory(
                polynomial=True, arm64_prac=True, padded_point_radix=True
            )
            / "manifest.json"
        )
        image = json.loads(manifest.read_text())["library_sha256"]
        with Budget(seconds=5) as ordinary_budget:
            expected = standard.run(
                self.modulus, config=config, budget=ordinary_budget
            )
        with Budget(seconds=5) as padded_budget:
            actual = padded.run(
                self.modulus, config=config, budget=padded_budget
            )
        self.assertEqual(actual.divisor, expected.divisor)
        self.assertEqual(actual.reason, expected.reason)
        self.assertEqual(padded_budget.used, ordinary_budget.used)
        self.assertEqual(
            actual.stats["ecm_execution"]["build"],
            {
                "library_sha256": image,
            },
        )

        with Budget(seconds=5) as interrupted:
            interrupted.cancelled = lambda: interrupted.used > 0
            stopped = padded.run(
                self.modulus, config=config, budget=interrupted
            )
        self.assertEqual(stopped.reason, "cancelled")
        with (
            Budget(seconds=5) as resumed,
            self.assertRaisesRegex(ValueError, "build history"),
        ):
            standard.run(
                self.modulus,
                config=config,
                budget=resumed,
                checkpoint=stopped.checkpoint,
            )
        with Budget(seconds=5) as resumed:
            resumed_run = padded.run(
                self.modulus,
                config=config,
                budget=resumed,
                checkpoint=stopped.checkpoint,
            )
        self.assertEqual(resumed_run.divisor, expected.divisor)
        self.assertEqual(resumed_run.reason, expected.reason)


@unittest.skipUnless(
    (WIDE_BUILD / "manifest.json").is_file(), "polynomial native ECM build"
)
class NativeLateShortRnsTests(unittest.TestCase):
    # The 248-bit witness yields a 26-digit factor during the cubic tail.
    modulus = int(
        "2719460308510469880236583080549946016481"
        "21228925828661538966770073525548681"
    )
    codec = "rns-late-short-montgomery-crt"

    def setUp(self):
        with (
            Budget(seconds=5) as budget,
            NativeECM(11, 47, budget, polynomial=(6, 1)) as probe,
        ):
            if not probe.lib.ref_wide_codecs() & (
                1 << WIDE_CODECS[self.codec]
            ):
                self.skipTest("RNS packed convolution unavailable")

    def test_late_short_codec_recovers_and_resumes_the_stage_two_factor(self):
        n = self.modulus
        sigmas = (2809367524859050855, 6063828562628301635)

        def direct(budget, codec):
            return NativeECM(
                40_000,
                3_000_000,
                budget,
                polynomial=(4620, 480),
                polynomial_extension="dickson-3",
                stage_one="prac",
                polynomial_codec=codec,
            )

        with (
            Budget(seconds=5) as budget,
            direct(budget, "rns-montgomery-crt") as baseline,
        ):
            expected = baseline.run(n, sigmas, budget)
            self.assertEqual(expected.factor, 12177314165064763271841989)
            self.assertEqual(expected.factor_stage, 2)
            self.assertEqual(expected.completed, 2)
            paid, polynomial = budget.used, baseline.polynomial_work

        with (
            Budget(seconds=5) as budget,
            direct(budget, self.codec) as tuned,
        ):
            self.assertEqual(tuned.run(n, sigmas, budget), expected)
            self.assertEqual(budget.used, paid)
            self.assertLess(tuned.polynomial_work, polynomial)

        with (
            Budget(seconds=5) as first,
            direct(first, self.codec) as tuned,
        ):
            first.cancelled = lambda: tuned.read_wide_work(tuned.batch) > 100
            stopped = tuned.run(n, sigmas, first)
            self.assertEqual(stopped.reason, "cancelled")
            self.assertGreater(first.used, 0)

        with (
            Budget(seconds=5) as fresh,
            direct(fresh, "rns-montgomery-crt") as baseline,
        ):
            with self.assertRaisesRegex(ValueError, "checkpoint identity"):
                baseline.run(n, sigmas, fresh, checkpoint=stopped.checkpoint)

        with (
            Budget(seconds=5) as fresh,
            direct(fresh, self.codec) as tuned,
        ):
            self.assertEqual(
                tuned.run(n, sigmas, fresh, checkpoint=stopped.checkpoint),
                expected,
            )

    def test_late_short_tier_selects_a_distinct_executor_identity(self):
        n = self.modulus
        tier = (40_000, 3_000_000)
        geometry = (*tier, 4620, 480)
        settings = dict(polynomial_extension="dickson-3", polynomial_workers=2)
        baseline = ReferenceECMExecutor(
            polynomial_tiers=((*geometry, "rns-montgomery-crt"),), **settings
        )
        tuned = ReferenceECMExecutor(
            polynomial_tiers=((*geometry, self.codec),), **settings
        )
        self.assertNotEqual(tuned.identity, baseline.identity)
        config = replace(
            PortfolioConfig(), ecm_tiers=((*tier, 2),), ecm_kernel="python"
        )
        with Budget(seconds=5) as first:
            first.cancelled = lambda: first.used > 0
            stopped = tuned.run(n, config=config, budget=first)
        self.assertEqual(stopped.reason, "cancelled")
        with (
            Budget(seconds=5) as fresh,
            self.assertRaisesRegex(ValueError, "build history"),
        ):
            baseline.run(
                n, config=config, budget=fresh, checkpoint=stopped.checkpoint
            )
        with Budget(seconds=5) as fresh:
            actual = tuned.run(
                n, config=config, budget=fresh, checkpoint=stopped.checkpoint
            )
        with Budget(seconds=5) as fresh:
            expected = baseline.run(n, config=config, budget=fresh)
        self.assertEqual(actual.divisor, expected.divisor)
        self.assertEqual(actual.reason, expected.reason)
        actual_stats = actual.stats["ecm_execution"]
        expected_stats = expected.stats["ecm_execution"]
        self.assertEqual(actual_stats["actual_workers"], 2)
        self.assertGreater(actual_stats["polynomial_work"], 0)
        self.assertLess(
            actual_stats["polynomial_work"], expected_stats["polynomial_work"]
        )


@unittest.skipUnless(
    (WIDE_BUILD / "manifest.json").is_file(), "polynomial native ECM build"
)
class NativePolynomialECMTests(unittest.TestCase):
    def test_square_13_preserves_remainder_across_an_empty_giant_block(self):
        from v2.ecm.native_polynomial import binding
        from v2.ecm.polynomial_arithmetic import PolynomialKernel

        n, wheel = (1 << 61) - 1, 210
        curve = setup_curve(n, 127)
        x, z = curve.point
        x = x * pow(z, -1, n) % n
        coefficient = 4 * curve.a24 - 2
        twist = x * (x * (x + coefficient) + 1) % n
        shift = coefficient * pow(3, -1, n) % n
        with Budget() as budget:
            kernel = PolynomialKernel(n, budget)

            def product(indices):
                result = [1]
                for index in indices:
                    u, v = scalar_multiply(index**2, x, 1, n, curve.a24)
                    root = twist * (u * pow(v, -1, n) + shift) % n
                    result = kernel.multiply(result, [(-root) % n, 1])
                return result

            babies = [13 * j for j in range(1, wheel, 6) if gcd(j, wheel) == 1]
            giants = [k * wheel for k in range(1, 15) if k % 13]
            expected = kernel.remainder(product(giants), product(babies))
        ffi, lib, _ = binding()
        options = ffi.new("polynomial_options *", {"middle_cutoff": 32})
        context = lib.polynomial_create(
            n.to_bytes(8, "big"), 8, options, ffi.NULL, ffi.NULL
        )
        self.assertNotEqual(context, ffi.NULL)
        self.addCleanup(lib.polynomial_destroy, context)

        def snapshot():
            cursor, ready = ffi.new("uint32_t *"), ffi.new("unsigned *")
            self.assertEqual(
                lib.polynomial_state(context, cursor, ready), lib.POLYNOMIAL_OK
            )
            self.assertEqual(ready[0], 1)
            size = lib.polynomial_output_bytes(context)
            output = ffi.new("unsigned char[]", size)
            self.assertEqual(
                lib.polynomial_output(context, output, size), lib.POLYNOMIAL_OK
            )
            coefficients = [
                int.from_bytes(ffi.buffer(output + i, 8), "big")
                for i in range(0, size, 8)
            ]
            return cursor[0], coefficients

        point = tuple(value.to_bytes(8, "big") for value in (x, 1, curve.a24))
        self.assertEqual(
            lib.polynomial_begin_square13(context, *point, 210, 231, wheel, 1),
            lib.POLYNOMIAL_OK,
        )
        self.assertEqual(
            lib.polynomial_advance(context, 12, 0), lib.POLYNOMIAL_OK
        )
        cursor, before = snapshot()
        self.assertEqual(cursor, 13)
        self.assertEqual(
            lib.polynomial_advance(context, 1, 0), lib.POLYNOMIAL_OK
        )
        self.assertEqual(snapshot(), (14, before))
        self.assertEqual(
            lib.polynomial_advance(context, 1, 0), lib.POLYNOMIAL_OK
        )
        self.assertEqual(snapshot(), (15, list(expected)))

    def test_square_13_recovers_and_binds_interrupted_search(self):
        factor = 3053943815831407871807921
        cofactor = 5476914337493884368968179138598262273375625918272946661
        n = factor * cofactor
        sigma = (8303376727071852541,) * 2
        bounds = (80_000, 32_500_000)
        options = dict(polynomial=(9240, 960), stage_one="prac")

        with Budget(seconds=6, cpu_seconds=6) as budget:
            with NativeECM(
                *bounds, budget, polynomial_extension="square-13", **options
            ) as owner:
                budget.cancelled = (
                    lambda: owner.read_wide_work(owner.batch) > 30_000
                )
                stopped = owner.run(n, sigma, budget)
            self.assertEqual(
                (stopped.reason, stopped.cofactor), ("cancelled", n)
            )
            self.assertEqual(stopped.completed, 0)

        with Budget(seconds=6, cpu_seconds=6) as budget:
            with NativeECM(
                *bounds, budget, polynomial_extension="dickson-3", **options
            ) as owner:
                with self.assertRaisesRegex(ValueError, "checkpoint identity"):
                    owner.run(n, sigma, budget, checkpoint=stopped.checkpoint)
            with NativeECM(
                *bounds, budget, polynomial_extension="square-13", **options
            ) as owner:
                resumed = owner.run(
                    n, sigma, budget, checkpoint=stopped.checkpoint
                )
            self.assertEqual(
                (resumed.factor, resumed.factor_stage), (factor, 2)
            )
            self.assertEqual(resumed.factor * resumed.cofactor, n)

        with (
            Budget(seconds=6, cpu_seconds=6) as budget,
            NativeECM(
                *bounds,
                budget,
                workers=2,
                polynomial_extension="square-13",
                **options,
            ) as owner,
        ):
            self.assertEqual(owner.run(n, sigma, budget), resumed)

    def test_square_13_recovers_a_saturated_baby_after_an_omitted_row(self):
        from v2.ecm.native_polynomial import binding

        # This baby collides modulo each factor, at different rows after
        # the first omitted giant. Its combined evaluation is saturated.
        p, q, baby = 51_949, 51_481, 1417
        n = p * q
        curve = setup_curve(n, 127)
        x, z = scalar_multiply(
            stage_one_scalar(210), *curve.point, n, curve.a24
        )

        def root(index, modulus):
            u, v = scalar_multiply(index**2, x, z, modulus, curve.a24)
            return u * pow(v, -1, modulus) % modulus

        for modulus, hit, other in ((p, 2940, 3570), (q, 3570, 2940)):
            self.assertEqual(root(baby, modulus), root(hit, modulus))
            self.assertNotEqual(root(baby, modulus), root(other, modulus))

        ffi, lib, _ = binding()
        options = ffi.new("polynomial_options *", {"middle_cutoff": 32})
        context = lib.polynomial_create(
            n.to_bytes(4, "big"), 4, options, ffi.NULL, ffi.NULL
        )
        self.assertNotEqual(context, ffi.NULL)
        self.addCleanup(lib.polynomial_destroy, context)
        point = tuple(value.to_bytes(4, "big") for value in (x, z, curve.a24))
        self.assertEqual(
            lib.polynomial_begin_square13(context, *point, 210, 2520, 210, 24),
            lib.POLYNOMIAL_OK,
        )
        self.assertEqual(
            lib.polynomial_advance(context, 2, 1), lib.POLYNOMIAL_FACTOR
        )
        event = ffi.new("unsigned *")
        giant_index, baby_index = ffi.new("uint64_t *"), ffi.new("uint64_t *")
        self.assertEqual(
            lib.polynomial_event(context, event, giant_index, baby_index),
            lib.POLYNOMIAL_OK,
        )
        self.assertEqual(
            (event[0], giant_index[0], baby_index[0]), (22, 2940, baby)
        )
        divisor = ffi.new("unsigned char[]", 4)
        self.assertEqual(
            lib.polynomial_factor(context, divisor, 4), lib.POLYNOMIAL_OK
        )
        self.assertEqual(int.from_bytes(ffi.buffer(divisor, 4), "big"), p)

    def test_mixed_charts_resume_only_the_unsettled_records(self):
        n = 137 * 1009
        skip = chart_record(n, 0, 3) + chart_record(n, 1, 3)
        records = skip * 2 + chart_record(n, 1, 4) + chart_record(n, 0, 2, 137)
        geometry = dict(
            polynomial=(210, 24), polynomial_extension="dickson-3", workers=4
        )
        with Budget(seconds=5, cpu_seconds=5) as first_budget:
            publish = first_budget.publication

            def stop_after_publication():
                publish()
                first_budget.cancelled = lambda: True

            with (
                NativeECM(2000, 81000, first_budget, **geometry) as owner,
                patch.object(
                    first_budget,
                    "publication",
                    side_effect=stop_after_publication,
                ),
            ):
                stopped = owner.run_charts(n, records, first_budget)
            self.assertEqual(
                (stopped.completed, stopped.reason), (4, "cancelled")
            )
            self.assertEqual(first_budget.used, 4)

        with Budget(seconds=5, cpu_seconds=5) as second_budget:
            with NativeECM(2000, 81000, second_budget, **geometry) as owner:
                with self.assertRaisesRegex(ValueError, "checkpoint identity"):
                    owner.run_charts(
                        n,
                        skip * 3,
                        second_budget,
                        checkpoint=stopped.checkpoint,
                    )
                result = owner.run_charts(
                    n, records, second_budget, checkpoint=stopped.checkpoint
                )
            self.assertEqual(second_budget.used, 6)
        self.assertEqual((result.factor, result.factor_stage), (137, 0))
        self.assertEqual((result.completed, result.saturated), (6, 1))

    def test_suyama_record_resumes_inside_mixed_chart_stream(self):
        n = 137 * 1009
        high = 2**63
        sigma = high + (-high % 137)
        records = (
            (chart_record(n, 0, 3) + chart_record(n, 1, 3)) * 2
            + chart_record(n, 1, 4)
            + suyama_record(n, sigma)
            + chart_record(n, 0, 2, 1009)
        )
        options = dict(
            polynomial=(210, 24), polynomial_extension="dickson-3", workers=4
        )
        with Budget(seconds=5, cpu_seconds=5) as first_budget:
            publish = first_budget.publication

            def stop_after_wave():
                publish()
                first_budget.cancelled = lambda: True

            with (
                NativeECM(2000, 81000, first_budget, **options) as owner,
                patch.object(
                    first_budget, "publication", side_effect=stop_after_wave
                ),
            ):
                stopped = owner.run_charts(n, records, first_budget)
            self.assertEqual(
                (stopped.completed, stopped.reason), (4, "cancelled")
            )
            self.assertEqual(first_budget.used, 4)
            identity = stopped.checkpoint["payload"]["identity"]
            self.assertEqual(identity["chart_record_version"], 2)

        with (
            Budget(seconds=5, cpu_seconds=5) as resumed,
            NativeECM(2000, 81000, resumed, **options) as owner,
        ):
            changed = records.replace(
                suyama_record(n, sigma), suyama_record(n, sigma + 1)
            )
            with self.assertRaisesRegex(ValueError, "checkpoint identity"):
                owner.run_charts(
                    n, changed, resumed, checkpoint=stopped.checkpoint
                )
            result = owner.run_charts(
                n, records, resumed, checkpoint=stopped.checkpoint
            )
            self.assertEqual(resumed.used, 6)
        self.assertEqual((result.factor, result.factor_stage), (137, 0))
        self.assertEqual((result.completed, result.saturated), (6, 1))

    def test_polynomial_codecs_preserve_search_outcome(self):
        with Budget(seconds=5, cpu_seconds=5) as budget:
            with NativeECM(11, 47, budget, polynomial=(6, 1)) as owner:
                available = owner.lib.ref_wide_codecs()
                baseline = owner.run(137 * 1009, [7], budget)

            for codec, mode in WIDE_CODECS.items():
                if codec == "gmp" or not available & (1 << mode):
                    continue
                with self.subTest(codec=codec):
                    with NativeECM(
                        11,
                        47,
                        budget,
                        polynomial=(6, 1),
                        polynomial_codec=codec,
                    ) as owner:
                        self.assertEqual(
                            owner.run(137 * 1009, [7], budget), baseline
                        )

    def test_polynomial_rebinds_and_returns_proper_stage_two_factor(self):
        with Budget(seconds=5, cpu_seconds=5) as budget:
            with NativeECM(11, 47, budget, polynomial=(6, 1)) as owner:
                n = 137 * 1009
                result = owner.run(n, [7], budget)
                self.assertEqual(result.factor_stage, 2)
                self.assertIn(result.factor, (137, 1009))
                self.assertEqual(result.factor * result.cofactor, n)
                self.assertGreater(owner.polynomial_work, 0)

                n = MISSED_MODULUS
                miss = owner.run(n, [7], budget)
                self.assertEqual(miss.reason, "curves_exhausted")
                self.assertEqual(miss.cofactor, n)

    def test_direct_polynomial_preserves_outcome_and_counts_work(self):
        n, sigmas = MISSED_MODULUS, [5157293332585384241, 808]
        with Budget(seconds=5, cpu_seconds=5) as budget:
            with NativeECM(2000, 55000, budget, polynomial=(210, 24)) as owner:
                direct = WIDE_CODECS["direct"]
                if not owner.lib.ref_wide_codecs() & (1 << direct):
                    self.skipTest("direct packed limbs unavailable")
                baseline = owner.run(n, sigmas, budget)
                self.assertGreater(owner.polynomial_work, 1000)

            with NativeECM(
                2000,
                55000,
                budget,
                polynomial=(210, 24),
                polynomial_codec="direct",
            ) as owner:
                self.assertEqual(owner.run(n, sigmas, budget), baseline)
                self.assertGreater(owner.polynomial_work, 1000)

    def test_explicit_polynomial_options_preserve_result_and_reduce_work(self):
        n = MISSED_MODULUS
        sigmas = [5157293332585384241, 808]
        settings = dict(polynomial=(210, 24), stage_one="prac")
        with Budget(seconds=5, cpu_seconds=5) as budget:
            with NativeECM(2000, 81000, budget, **settings) as control:
                expected = control.run(n, sigmas, budget)
                control_work = control.polynomial_work
            with NativeECM(
                2000,
                81000,
                budget,
                polynomial_options={"giant_reuse": 1},
                **settings,
            ) as tuned:
                self.assertEqual(tuned.run(n, sigmas, budget), expected)
                self.assertLess(tuned.polynomial_work, control_work)
                self.assertEqual(tuned.run(n, sigmas, budget), expected)

    def test_polynomial_options_bind_resume_and_portfolio_identity(self):
        n = MISSED_MODULUS
        sigma = [5157293332585384241]
        settings = dict(polynomial=(210, 24), stage_one="prac")
        custom = {"tree_layout": 1, "giant_reuse": 1}
        with Budget(seconds=5, cpu_seconds=5) as budget:
            with NativeECM(
                2000, 81000, budget, polynomial_options=custom, **settings
            ) as tuned:
                budget.cancelled = (
                    lambda: tuned.read_wide_work(tuned.batch) > 100
                )
                stopped = tuned.run(n, sigma, budget)
                self.assertEqual(stopped.reason, "cancelled")

        with Budget(seconds=5, cpu_seconds=5) as fresh:
            with NativeECM(2000, 81000, fresh, **settings) as control:
                with self.assertRaisesRegex(ValueError, "checkpoint identity"):
                    control.run(n, sigma, fresh, checkpoint=stopped.checkpoint)
            with NativeECM(
                2000, 81000, fresh, polynomial_options=custom, **settings
            ) as tuned:
                resumed = tuned.run(
                    n, sigma, fresh, checkpoint=stopped.checkpoint
                )
                self.assertEqual(resumed.reason, "curves_exhausted")
                self.assertEqual(resumed.cofactor, n)
            with self.assertRaisesRegex(ValueError, "linear"):
                NativeECM(
                    2000,
                    81000,
                    fresh,
                    polynomial_options=custom,
                    polynomial_extension="dickson-3",
                    **settings,
                )

        tiers = ((2000, 81000, 210, 24, "gmp"),)
        control = ReferenceECMExecutor(polynomial_tiers=tiers)
        tuned = ReferenceECMExecutor(
            polynomial_tiers=tiers, polynomial_options={(2000, 81000): custom}
        )
        self.assertNotEqual(tuned.identity, control.identity)

    def test_rns_recovers_a_deep_stage_two_factor(self):
        n = 179239094078899281143961437443751715963806857535731600329493
        sigma = 7526109266991722878
        expected = 509990263273121274453881149501
        with Budget(seconds=5, cpu_seconds=5) as budget:
            with NativeECM(11, 47, budget, polynomial=(6, 1)) as control:
                capabilities = control.lib.ref_wide_codecs()
                if not capabilities & (1 << WIDE_CODECS["rns"]):
                    self.skipTest("RNS packed convolution unavailable")

            for codec in ("rns", "rns-montgomery-crt"):
                with self.subTest(codec=codec):
                    with NativeECM(
                        1_000_000,
                        800_000_000,
                        budget,
                        polynomial=(60060, 5760),
                        polynomial_codec=codec,
                        stage_one="prac",
                    ) as owner:
                        result = owner.run(n, [sigma], budget)

                    self.assertEqual(result.factor, expected)
                    self.assertEqual(result.factor_stage, 2)
                    self.assertEqual(result.factor * result.cofactor, n)

    def test_short_root_projection_preserves_late_stage_two_factor(self):
        n = int(
            "2038747383850659086033857471048036093674161362198329182976"
            "295619405453213161697155416005126489492867"
        )
        sigma = (2223263475598707773,)
        geometry = dict(
            polynomial=(30030, 2880),
            polynomial_extension="dickson-3",
            stage_one="prac",
        )
        with (
            Budget(seconds=6, cpu_seconds=6) as budget,
            NativeECM(
                250000, 56000000, budget, polynomial_codec="rns", **geometry
            ) as baseline,
        ):
            if not baseline.lib.ref_wide_codecs() & (1 << WIDE_CODECS["rns"]):
                self.skipTest("RNS packed convolution unavailable")
            expected = baseline.run(n, sigma, budget)
            self.assertEqual(expected.factor, 328868864393158888474283843369)
            self.assertEqual(expected.factor_stage, 2)
            self.assertEqual(expected.factor * expected.cofactor, n)
            outer_work, polynomial_work = budget.used, baseline.polynomial_work

        with (
            Budget(seconds=6, cpu_seconds=6) as budget,
            NativeECM(
                250000,
                56000000,
                budget,
                polynomial_codec="rns-short-root-projection",
                **geometry,
            ) as shortened,
        ):
            self.assertEqual(shortened.run(n, sigma, budget), expected)
            self.assertEqual(budget.used, outer_work)
            self.assertLess(shortened.polynomial_work, polynomial_work)

    def test_dickson_cancellation_binds_the_curve_checkpoint(self):
        n = MISSED_MODULUS
        sigma = [5157293332585384241]
        options = dict(polynomial=(210, 24), stage_one="prac")

        with Budget(seconds=5, cpu_seconds=5) as budget:
            with NativeECM(
                2000,
                55000,
                budget,
                polynomial_extension="dickson-3",
                **options,
            ) as owner:
                budget.cancelled = (
                    lambda: owner.read_wide_work(owner.batch) > 100
                )
                stopped = owner.run(n, sigma, budget)
                self.assertEqual(stopped.reason, "cancelled")
                self.assertEqual(stopped.cofactor, n)
                self.assertGreater(budget.used, 0)

        with Budget(seconds=5, cpu_seconds=5) as fresh:
            with NativeECM(2000, 55000, fresh, **options) as owner:
                with self.assertRaisesRegex(ValueError, "checkpoint identity"):
                    owner.run(n, sigma, fresh, checkpoint=stopped.checkpoint)
            with NativeECM(
                2000, 55000, fresh, polynomial_extension="dickson-3", **options
            ) as owner:
                replay = owner.run(
                    n, sigma, fresh, checkpoint=stopped.checkpoint
                )
                self.assertEqual(replay.reason, "curves_exhausted")
                self.assertEqual(replay.completed, 1)
                self.assertEqual(replay.cofactor, n)
                self.assertGreater(fresh.used, budget.used)

    def test_polynomial_team_settles_exact_fixed_work(self):
        n = MISSED_MODULUS
        stream = [
            random.Random(seed).randrange(6, 2**63) for seed in range(20, 26)
        ]
        outcomes = []
        for workers in (1, 2, 4):
            with Budget(seconds=8, cpu_seconds=8) as budget:
                with NativeECM(
                    2000, 55000, budget, polynomial=(210, 24), workers=workers
                ) as owner:
                    result = owner.run(n, stream, budget)
                    self.assertEqual(result.reason, "curves_exhausted")
                    self.assertEqual(owner.peak_workers, workers)
                    self.assertEqual(owner.discarded_actions, 0)
                    outcomes.append(
                        (result, budget.used, owner.polynomial_work)
                    )
        self.assertGreater(outcomes[0][2], 0)
        self.assertEqual(outcomes, [outcomes[0]] * 3)

    def test_polynomial_team_cancellation_retires_only_paid_prefix(self):
        stream = [5157293332585384241, 883896665070207]
        with Budget(seconds=8, cpu_seconds=8) as budget:
            with NativeECM(
                2000, 55000, budget, polynomial=(210, 24), workers=2
            ) as owner:
                budget.cancelled = (
                    lambda: owner.lib.ref_team_wide_work(owner.batch) > 100
                )
                result = owner.run(MISSED_MODULUS, stream, budget)
                self.assertEqual(result.reason, "cancelled")
                self.assertEqual(result.cofactor, MISSED_MODULUS)
                self.assertEqual(result.completed, 0)
                self.assertGreater(owner.polynomial_work, 100)
                self.assertGreater(budget.used, 0)

    def test_polynomial_team_charges_work_after_the_first_factor(self):
        n = 137 * 1009
        with Budget(seconds=5, cpu_seconds=5) as budget:
            with NativeECM(11, 47, budget, polynomial=(6, 1)) as owner:
                scalar = owner.run(n, [7, 7], budget)
                work = owner.polynomial_work
        with Budget(seconds=5, cpu_seconds=5) as budget:
            with NativeECM(
                11, 47, budget, polynomial=(6, 1), workers=2
            ) as team:
                self.assertEqual(team.run(n, [7, 7], budget), scalar)
                self.assertGreater(team.discarded_actions, 0)
                self.assertEqual(
                    team.polynomial_work - team.discarded_polynomial_work, work
                )

    def test_polynomial_budget_stop_retains_paid_prefix(self):
        n = MISSED_MODULUS
        sigma = [5157293332585384241]
        recipe = (210, 24)
        with Budget(seconds=5, cpu_seconds=5) as budget:
            with NativeECM(2000, 55000, budget, polynomial=recipe) as owner:
                budget.cancelled = (
                    lambda: owner.lib.ref_batch_wide_work(owner.batch) > 100
                )
                stopped = owner.run(n, sigma, budget)
                self.assertEqual(stopped.reason, "cancelled")
                self.assertEqual(stopped.completed, 0)
                self.assertEqual(stopped.cofactor, n)
                self.assertGreater(owner.polynomial_work, 100)
                self.assertGreater(budget.used, 0)

        with Budget(seconds=8, cpu_seconds=8) as fresh:
            with NativeECM(2000, 55000, fresh, polynomial=recipe) as owner:
                replay = owner.run(
                    n, sigma, fresh, checkpoint=stopped.checkpoint
                )
                self.assertEqual(replay.reason, "curves_exhausted")
                self.assertEqual(replay.completed, 1)
                self.assertEqual(replay.cofactor, n)
                self.assertGreater(fresh.used, budget.used)
