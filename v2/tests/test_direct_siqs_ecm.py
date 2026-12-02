"""Check the opt-in ECM prefix at the native relation handoff."""

import os
import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

from v2 import portfolio
from v2.ecm.reference_native import pre_siqs
from v2.ecm.reference_native.build import build_directory
from v2.ecm.reference_native.owner import (
    CURSOR_32K_CODEC,
    DIRECT_SHORT_33_CODEC,
    NativeECM,
)
from v2.ecm.workers import WorkerRun
from v2.execution.allocation import (
    DIRECT_SIQS_ECM_CUBIC,
    DIRECT_SIQS_ECM_CUBIC_RNS33,
    DIRECT_SIQS_ECM_CUBIC_RNS33_32_CURVES,
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN,
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24,
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA,
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA_SIQS70,
    DIRECT_SIQS_ECM_SUYAMA_SUFFIX_MODES,
    DIRECT_SIQS_ECM_WIDE,
    DIRECT_SIQS_ECM_WIDE_CUBIC,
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
COVERAGE_PARENT = int(
    "520648746684944941061367181833129774284"
    "63345011830824094277131289229539558562081"
)
COVERAGE_CHILD = COVERAGE_PARENT // 137
COVERAGE_SEED = 2866989487383556664
COVERAGE_FACTOR = 3519132460396369001
FOLLOWUP_PARENT = int(
    "4756971441873988893976449397024939208113"
    "2533295544068347915596008140871759451998"
)
FOLLOWUP_CHILD = FOLLOWUP_PARENT // 174
FOLLOWUP_SEED = 11648063961183815970
FOLLOWUP_FACTOR = 20979465210969684239173
HESSIAN_PARENT = int(
    "7585653180681524684336790477311423068109"
    "6725836321449212809434237507505269512962"
)
HESSIAN_CHILD = HESSIAN_PARENT // 66
HESSIAN_SEED = 9149558671843598997
HESSIAN_FACTOR = 28637839998965969763613
EXTENDED_HESSIAN_PARENT = int(
    "2365777986484688955031111519511006515246"
    "2804572744775630360587180313302341084624"
)
EXTENDED_HESSIAN_CHILD = EXTENDED_HESSIAN_PARENT // 176
EXTENDED_HESSIAN_SEED = 10041634190971272572
EXTENDED_HESSIAN_FACTOR = 1532382779871346683193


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

    def test_70_digit_fallback_preserves_descendant_ecm(self):
        from v2.execution.native_qs_pretest import NativeSIQSPretest
        from v2.qs.auto import off_anchor_siqs_child

        mode = DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA_SIQS70
        child, parent = 10**69 + 1, 10**79 + 2
        self.assertTrue(off_anchor_siqs_child(child, parent, mode))
        self.assertTrue(off_anchor_siqs_child(child, -parent, mode))
        self.assertFalse(off_anchor_siqs_child(child - 1, parent, mode))
        self.assertFalse(off_anchor_siqs_child(child, 10**78 + 1, mode))
        self.assertFalse(
            off_anchor_siqs_child(
                child, parent, DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA
            )
        )

        cfg = config(mode).for_input(parent)
        pretest = NativeSIQSPretest(cfg.allocation, original=parent)
        with (
            Budget() as budget,
            patch("v2.execution.native_qs_pretest.admit") as admit,
        ):
            ledger, reason = pretest.for_stage(
                "ecm", {"n": child}, cfg, budget
            )
            self.assertIs(ledger, budget)
            self.assertIsNone(reason)
        admit.assert_not_called()

    def test_hessian_setup_preserves_a_proper_denominator_factor(self):
        from v2.ecm.reference_native.hessian_followup import _chart_record

        # A later proper factor takes precedence over an earlier saturation.
        curve = ((1, 15), (1, 3), (1, 1))
        self.assertEqual(_chart_record(curve, 15, 1), b"\x01\x02\x03\0\0\0")
        curve = ((1, 15), (1, 2), (1, 1))
        self.assertEqual(_chart_record(curve, 15, 1), b"\x01\x04\x0f\0\0\0")

    def test_extended_hessian_preserves_the_original_chart_packet(self):
        from v2.ecm.reference_native.hessian_followup import _prepare

        n, parent = EXTENDED_HESSIAN_CHILD, EXTENDED_HESSIAN_PARENT
        width = (n.bit_length() + 7) // 8
        packets = [bytearray(), bytearray()]
        for quota, packet in zip((16, 24), packets, strict=True):
            with Budget() as budget:
                _prepare(
                    packet,
                    n,
                    width,
                    parent,
                    EXTENDED_HESSIAN_SEED,
                    budget,
                    quota=quota,
                )
                self.assertEqual(budget.used, quota)
        size = 2 + 4 * width
        self.assertEqual(len(packets[0]), 16 * size)
        self.assertEqual(len(packets[1]), 24 * size)
        self.assertTrue(packets[1].startswith(packets[0]))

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

    def test_cubic_respects_fallback_reserve_after_the_prefix(self):
        from v2.ecm.reference_native.executor import ReferenceECMExecutor

        prefix = settled_miss()
        prefix.stats["ecm_execution"]["build"] = {"library_sha256": "a" * 64}
        with (
            Budget(seconds=1) as budget,
            patch.object(ReferenceECMExecutor, "run", return_value=prefix),
        ):
            result = pre_siqs.run(
                CHILD,
                config=config(DIRECT_SIQS_ECM_CUBIC, fallback_seconds=1),
                budget=budget,
                seed=SEED,
                lineage=f"{PARENT}/{CHILD}/1",
                checkpoint=None,
            )
        self.assertEqual(result.reason, "reserved_wall")
        self.assertIsNone(result.checkpoint)
        self.assertTrue(result.stats["pretest_handoff"])
        extension = result.stats["ecm_execution"]["extension"]
        self.assertEqual(extension["incurred_actions"], 0)

    def test_short_rns_policy_uses_the_old_cursor_at_256_bits(self):
        n = (1 << 255) + 1
        execution = {"build": {"library_sha256": "a" * 64}}
        with (
            Budget() as budget,
            patch(
                "v2.ecm.reference_native.late_child_tail.run_extension",
                return_value=(None, "curves_exhausted", None, {}),
            ) as tail,
        ):
            result = pre_siqs._run_tail(
                n,
                DIRECT_SIQS_ECM_CUBIC_RNS33,
                budget,
                SEED,
                f"{PARENT}/{n}/1",
                requested="auto-full",
                execution=execution,
            )
        self.assertEqual(result.reason, "curves_exhausted")
        self.assertEqual(tail.call_args.kwargs["codec"], CURSOR_32K_CODEC)
        self.assertEqual(tail.call_args.kwargs["bounds"], (32_000, 3_000_000))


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

    def test_wide_modes_take_the_same_paired_split_before_cubic(self):
        for mode in (DIRECT_SIQS_ECM_WIDE, DIRECT_SIQS_ECM_WIDE_CUBIC):
            with self.subTest(mode=mode), Budget(seconds=10) as budget:
                result = pre_siqs.run(
                    COVERAGE_CHILD,
                    config=config(mode),
                    budget=budget,
                    seed=COVERAGE_SEED,
                    lineage=f"{COVERAGE_PARENT}/{COVERAGE_CHILD}/1",
                    checkpoint=None,
                )
                self.assertEqual(result.divisor, COVERAGE_FACTOR)
                execution = result.stats["ecm_execution"]
                self.assertNotIn("extension", execution)
                deep = execution["tier_decisions"][-1]
                self.assertEqual(deep["b2"], 600_000)
                self.assertEqual(deep["assignment_b2"], 554_000)
                self.assertEqual(deep["completed"], 34)

    @unittest.skipUnless(
        (
            build_directory(
                arm64_prac=True,
                polynomial=True,
                short_32k_products=True,
                cubic_cursor_32k=True,
                direct_short_33=True,
            )
            / "manifest.json"
        ).is_file(),
        "ARM64 direct 33-byte short-product image",
    )
    def test_short_rns_policy_keeps_the_exact_cubic_split(self):
        with Budget(seconds=12) as budget:
            result = pre_siqs.run(
                COVERAGE_CHILD,
                config=config(DIRECT_SIQS_ECM_CUBIC_RNS33),
                budget=budget,
                seed=COVERAGE_SEED,
                lineage=f"{COVERAGE_PARENT}/{COVERAGE_CHILD}/1",
                checkpoint=None,
            )
        self.assertEqual(result.divisor, COVERAGE_FACTOR)
        extension = result.stats["ecm_execution"]["extension"]
        self.assertEqual(extension["completed"], 12)
        self.assertEqual(extension["factor_stage"], 2)
        self.assertEqual(extension["polynomial"][-1], DIRECT_SHORT_33_CODEC)

    @unittest.skipUnless(
        (
            build_directory(
                arm64_prac=True,
                polynomial=True,
                short_32k_products=True,
                cubic_cursor_32k=True,
            )
            / "manifest.json"
        ).is_file(),
        "ARM64 cubic cursor ECM build",
    )
    def test_cubic_resume_retains_the_paid_prefix_and_ordered_tail(self):
        run = NativeECM.run

        def interrupt(owner, n, sigmas, budget, **kwargs):
            if n == COVERAGE_CHILD and owner.b1 == 32_000:
                step, armed, cancelled = owner.step, False, False

                def cancel_after_prefix(*args):
                    nonlocal armed, cancelled
                    status = step(*args)
                    if armed:
                        cancelled = True
                    if args[-1].completed:
                        armed = True
                    return status

                owner.step = cancel_after_prefix
                budget.budget.cancelled = lambda: cancelled
            return run(owner, n, sigmas, budget, **kwargs)

        cfg = config(DIRECT_SIQS_ECM_CUBIC)
        with (
            Budget(seconds=14, cpu_seconds=60) as budget,
            patch.object(NativeECM, "run", interrupt),
            patch.object(portfolio, "_advance_native_qs") as siqs,
        ):
            stopped = portfolio.factorize_bounded(
                COVERAGE_PARENT, config=cfg, seed=COVERAGE_SEED, budget=budget
            )
        siqs.assert_not_called()
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(stopped.result.reconstruct(), COVERAGE_PARENT)
        saved = stopped.checkpoint["payload"]["state"]["current"][
            "direct_siqs_ecm"
        ]
        self.assertTrue(pre_siqs.is_checkpoint(saved, DIRECT_SIQS_ECM_CUBIC))
        self.assertFalse(
            pre_siqs.is_checkpoint(saved, DIRECT_SIQS_ECM_WIDE_CUBIC)
        )
        native = saved["payload"]["search"]
        self.assertTrue(0 < native["payload"]["completed"] < 12)

        def resume(owner, n, sigmas, budget, **kwargs):
            self.assertEqual(n, COVERAGE_CHILD)
            self.assertEqual((owner.b1, owner.b2), (32_000, 3_000_000))
            self.assertEqual(kwargs["checkpoint"], native)
            return run(owner, n, sigmas, budget, **kwargs)

        split = portfolio._split

        def check_split(state, divisor, **kwargs):
            self.assertEqual(state["current"]["n"], COVERAGE_CHILD)
            self.assertEqual(divisor, COVERAGE_FACTOR)
            split(state, divisor, **kwargs)
            raise BudgetExhaustedError("cancelled")

        with (
            Budget(seconds=14, cpu_seconds=60) as budget,
            patch.object(NativeECM, "run", resume),
            patch.object(portfolio, "_split", check_split),
            patch.object(portfolio, "_advance_native_qs") as siqs,
        ):
            resumed = portfolio.factorize_bounded(
                COVERAGE_PARENT, checkpoint=stopped.checkpoint, budget=budget
            )
        siqs.assert_not_called()
        self.assertEqual(resumed.result.reconstruct(), COVERAGE_PARENT)
        self.assertIn(COVERAGE_FACTOR, resumed.result.remaining)
        self.assertGreater(resumed.work_used, stopped.work_used)
        execution = resumed.ecm_execution["jobs"][-1]
        self.assertEqual(execution["extension"]["completed"], 12)
        self.assertEqual(
            [r["progress"] for r in execution["tier_decisions"]],
            ["saved"] * 3,
        )

    @unittest.skipUnless(
        (
            build_directory(
                arm64_prac=True,
                polynomial=True,
                short_32k_products=True,
                cubic_cursor_32k=True,
                direct_short_33=True,
            )
            / "manifest.json"
        ).is_file(),
        "ARM64 direct 33-byte short-product image",
    )
    def test_direct_32_curve_policy_resumes_inside_the_followup(self):
        from v2.ecm.reference_native.late_child_tail import tail_sigmas

        mode = DIRECT_SIQS_ECM_CUBIC_RNS33_32_CURVES
        lineage = f"{FOLLOWUP_PARENT}/{FOLLOWUP_CHILD}/1"
        original = tail_sigmas(FOLLOWUP_CHILD, FOLLOWUP_SEED, lineage)
        run = NativeECM.run
        streams = []

        def interrupt(owner, n, sigmas, budget, **kwargs):
            if owner.b1 == 32_000:
                streams.append(sigmas)
                step, armed, cancelled = owner.step, False, False

                def cancel_after_first_wave(*args):
                    nonlocal armed, cancelled
                    status = step(*args)
                    if armed:
                        cancelled = True
                    if args[-1].completed >= 16:
                        armed = True
                    return status

                owner.step = cancel_after_first_wave
                budget.budget.cancelled = lambda: cancelled
            return run(owner, n, sigmas, budget, **kwargs)

        with (
            Budget(seconds=10, cpu_seconds=45) as budget,
            patch.object(NativeECM, "run", interrupt),
        ):
            stopped = pre_siqs.run(
                FOLLOWUP_CHILD,
                config=config(mode),
                budget=budget,
                seed=FOLLOWUP_SEED,
                lineage=lineage,
                checkpoint=None,
            )
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(len(streams), 1)
        self.assertEqual(streams[0][:16], original)
        self.assertEqual(len(set(streams[0])), 32)
        saved = stopped.checkpoint
        self.assertTrue(pre_siqs.is_checkpoint(saved, mode))
        self.assertFalse(
            pre_siqs.is_checkpoint(saved, DIRECT_SIQS_ECM_CUBIC_RNS33)
        )
        completed = saved["payload"]["search"]["payload"]["completed"]
        self.assertTrue(16 <= completed < 26)

        with Budget(seconds=10, cpu_seconds=45) as budget:
            resumed = pre_siqs.run(
                FOLLOWUP_CHILD,
                config=config(mode),
                budget=budget,
                seed=FOLLOWUP_SEED,
                lineage=lineage,
                checkpoint=saved,
            )
        self.assertEqual(resumed.divisor, FOLLOWUP_FACTOR)
        execution = resumed.stats["ecm_execution"]
        extension = execution["extension"]
        self.assertEqual(extension["quota"], 32)
        self.assertEqual(extension["completed"], 26)
        self.assertEqual(extension["factor_stage"], 2)
        self.assertEqual(extension["polynomial"][-1], DIRECT_SHORT_33_CODEC)
        self.assertEqual(
            [r["progress"] for r in execution["tier_decisions"]],
            ["saved"] * 3,
        )

    @unittest.skipUnless(
        (
            build_directory(
                arm64_prac=True,
                polynomial=True,
                short_32k_products=True,
                cubic_cursor_32k=True,
                direct_short_33=True,
            )
            / "manifest.json"
        ).is_file(),
        "ARM64 direct 33-byte short-product image",
    )
    def test_hessian_resume_keeps_prepared_charts_and_the_native_suffix(self):
        configurations = (
            (
                DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN,
                HESSIAN_PARENT,
                HESSIAN_CHILD,
                HESSIAN_SEED,
                HESSIAN_FACTOR,
                16,
                11,
            ),
            (
                DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24,
                EXTENDED_HESSIAN_PARENT,
                EXTENDED_HESSIAN_CHILD,
                EXTENDED_HESSIAN_SEED,
                EXTENDED_HESSIAN_FACTOR,
                24,
                18,
            ),
        )
        for fixture in configurations:
            with self.subTest(mode=fixture[0]):
                self._check_hessian_resume(*fixture)

    def _check_hessian_resume(
        self, mode, parent, child, seed, factor, quota, rank
    ):
        from v2.ecm.reference_native import hessian_followup

        settings = dict(
            config=config(mode), seed=seed, lineage=f"{parent}/{child}/1"
        )
        record_size = 2 + 4 * ((child.bit_length() + 7) // 8)
        mapped = Mock(wraps=hessian_followup._chart_record)
        with (
            Budget(
                seconds=8, cancelled=lambda: mapped.call_count == 3
            ) as budget,
            patch.object(hessian_followup, "_chart_record", mapped),
        ):
            stopped = pre_siqs.run(
                child, budget=budget, checkpoint=None, **settings
            )
        self.assertEqual(stopped.reason, "cancelled")
        saved = stopped.checkpoint
        self.assertTrue(pre_siqs.is_checkpoint(saved, mode))
        self.assertFalse(
            pre_siqs.is_checkpoint(
                saved, DIRECT_SIQS_ECM_CUBIC_RNS33_32_CURVES
            )
        )
        other = (
            DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN
            if quota == 24
            else DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24
        )
        self.assertFalse(pre_siqs.is_checkpoint(saved, other))
        preparing = saved["payload"]["search"]
        self.assertEqual(preparing["phase"], "hessian")
        self.assertEqual(
            len(bytes.fromhex(preparing["records"])), 3 * record_size
        )
        self.assertIsNone(preparing["native"])
        self.assertEqual(
            stopped.stats["ecm_execution"]["extension"]["hessian"][
                "incurred_actions"
            ],
            3,
        )

        run_charts = NativeECM.run_charts

        def interrupt(owner, n, records, budget, **kwargs):
            step, armed, cancelled = owner.step, False, False

            def cancel_after_progress(*args):
                nonlocal armed, cancelled
                status = step(*args)
                if armed:
                    cancelled = True
                if args[-1].completed:
                    armed = True
                return status

            owner.step = cancel_after_progress
            budget.budget.cancelled = lambda: cancelled
            return run_charts(owner, n, records, budget, **kwargs)

        mapped.reset_mock()
        with (
            Budget(seconds=8) as budget,
            patch.object(NativeECM, "run") as ordinary,
            patch.object(NativeECM, "run_charts", interrupt),
            patch.object(hessian_followup, "_chart_record", mapped),
        ):
            stopped = pre_siqs.run(
                child, budget=budget, checkpoint=saved, **settings
            )
        ordinary.assert_not_called()
        self.assertEqual(mapped.call_count, quota - 3)
        self.assertEqual(stopped.reason, "cancelled")
        active = stopped.checkpoint["payload"]["search"]
        self.assertEqual(active["phase"], "hessian")
        self.assertTrue(active["records"].startswith(preparing["records"]))
        self.assertTrue(0 < active["native"]["payload"]["completed"] < rank)
        self.assertGreater(
            active["charges"]["work"], preparing["charges"]["work"]
        )

        with (
            Budget(seconds=8) as budget,
            patch.object(NativeECM, "run") as ordinary,
            patch.object(hessian_followup, "_prepare") as prepare,
        ):
            resumed = pre_siqs.run(
                child,
                budget=budget,
                checkpoint=stopped.checkpoint,
                **settings,
            )
            self.assertGreater(budget.used, active["charges"]["work"])
        ordinary.assert_not_called()
        prepare.assert_not_called()
        self.assertEqual(resumed.divisor, factor)
        extension = resumed.stats["ecm_execution"]["extension"]
        self.assertEqual(extension["progress"], "saved")
        self.assertEqual(extension["completed"], 32)
        self.assertEqual(extension["hessian"]["completed"], rank)
        self.assertEqual(extension["hessian"]["quota"], quota)
        self.assertEqual(extension["hessian"]["factor_stage"], 2)

    @unittest.skipUnless(
        (
            build_directory(
                arm64_prac=True,
                polynomial=True,
                short_32k_products=True,
                cubic_cursor_32k=True,
                direct_short_33=True,
            )
            / "manifest.json"
        ).is_file(),
        "ARM64 direct 33-byte short-product image",
    )
    def test_hessian_suyama_resume_skips_both_settled_waves(self):
        for mode in DIRECT_SIQS_ECM_SUYAMA_SUFFIX_MODES:
            with self.subTest(mode=mode):
                self._check_hessian_suyama_resume(mode)

    @unittest.skipUnless(
        os.environ.get("FACTOR_QS_AUTO_NATIVE") == "1",
        "selected native SIQS images",
    )
    def test_70_digit_native_siqs_follows_the_paid_descendant_ecm(self):
        parent = int(
            "1560469333214754837949363821677255472920"
            "0518963903107730542673812884211618342484"
        )
        residual = int(
            "454620423308239742201259978906752219"
            "3484618710932664395302078141029807"
        )
        self.assertEqual(parent % residual, 0)
        mode = DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA_SIQS70
        options = dict(config=config(mode), seed=7781326954020047709)
        limits = dict(seconds=15, cpu_seconds=80, rss_bytes=1100 << 20)
        with Budget(**limits) as budget:
            result = portfolio.factorize_bounded(
                parent, budget=budget, **options
            )
        self.assertTrue(result.result.complete, result.reason)
        self.assertEqual(result.result.reconstruct(), parent)
        paid_ecm = next(
            i
            for i, event in enumerate(result.events)
            if event.get("n") == residual
            and event["stage"] == "handoff"
            and event["from_stage"] == "ecm"
            and event["outcome"] == "schedule_exhausted"
        )
        relation = next(
            i
            for i, event in enumerate(result.events)
            if event.get("n") == residual
            and event["stage"] == "siqs"
            and event.get("recipe") == "70"
        )
        self.assertLess(paid_ecm, relation)
        self.assertEqual(result.events[relation]["threads"], 10)
        self.assertGreater(result.events[relation]["stats"]["positions"], 0)

        handoff = portfolio._handoff

        def pause(state, cfg, budget, reason):
            handoff(state, cfg, budget, reason)
            current = state["current"]
            if (
                current
                and current["n"] == residual
                and current["stage"] == "siqs"
            ):
                raise BudgetExhaustedError("cancelled")

        with (
            Budget(**limits) as budget,
            patch.object(portfolio, "_handoff", pause),
        ):
            stopped = portfolio.factorize_bounded(
                parent, budget=budget, **options
            )
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(stopped.result.reconstruct(), parent)
        self.assertIn(residual, stopped.result.remaining)

        with Budget(**limits) as budget:
            resumed = portfolio.factorize_bounded(
                parent, budget=budget, checkpoint=stopped.checkpoint
            )
        self.assertTrue(resumed.result.complete, resumed.reason)
        self.assertEqual(resumed.result, result.result)
        relation_event = next(
            event
            for event in resumed.events
            if event.get("n") == residual
            and event["stage"] == "siqs"
            and event.get("recipe") == "70"
        )
        self.assertEqual(
            relation_event["seed"], result.events[relation]["seed"]
        )

    def _check_hessian_suyama_resume(self, mode):
        from v2.ecm.reference_native import hessian_followup

        parent = int(
            "5793955056603195296370771873335487646716"
            "5386593425397978459557929720054819574139"
        )
        child, seed = parent // 39, 1554419548290027470
        run = NativeECM.run
        stream_digest = (
            "067a5485157323c0f2e6b1e868f061acfeac68a3d0c607beaf9d95d76d4ff17a"
        )

        def interrupt(owner, n, sigmas, budget, **kwargs):
            if owner.b1 == 32_000 and len(sigmas) == 24:
                self.assertEqual(digest(sigmas), stream_digest)
                step = owner.step
                armed, cancelled = False, False

                def cancel_after_progress(*args):
                    nonlocal armed, cancelled
                    status = step(*args)
                    if armed:
                        cancelled = True
                    if args[-1].completed >= 3:
                        armed = True
                    return status

                owner.step = cancel_after_progress
                budget.budget.cancelled = lambda: cancelled
            return run(owner, n, sigmas, budget, **kwargs)

        with (
            Budget(seconds=8) as budget,
            patch.object(NativeECM, "run", interrupt),
        ):
            stopped = portfolio.factorize_bounded(
                parent, config=config(mode), seed=seed, budget=budget
            )
        self.assertEqual(stopped.reason, "cancelled")
        saved = stopped.checkpoint["payload"]["state"]["current"][
            "direct_siqs_ecm"
        ]
        self.assertTrue(pre_siqs.is_checkpoint(saved, mode))
        self.assertFalse(
            pre_siqs.is_checkpoint(
                saved, DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24
            )
        )
        for other in DIRECT_SIQS_ECM_SUYAMA_SUFFIX_MODES:
            if other != mode:
                self.assertFalse(pre_siqs.is_checkpoint(saved, other))
        state = saved["payload"]["search"]
        self.assertEqual(state["phase"], "suyama_suffix")
        self.assertEqual(state["records"], "")
        native = state["native"]
        self.assertTrue(3 <= native["payload"]["completed"] < 16)
        stopped_extension = stopped.ecm_execution["jobs"][-1]["extension"]
        self.assertEqual(stopped_extension["hessian"]["completed"], 24)
        self.assertGreater(
            stopped_extension["suyama_suffix"]["incurred_actions"], 0
        )

        def resume(owner, n, sigmas, budget, **kwargs):
            self.assertEqual(n, child)
            self.assertEqual(digest(sigmas), stream_digest)
            self.assertEqual(kwargs["checkpoint"], native)
            self.assertGreaterEqual(budget.used, state["charges"]["work"])
            return run(owner, n, sigmas, budget, **kwargs)

        factor = 154072940519170433386981
        siqs_seeds = []

        def pause_at_descendant(state, _config, _budget, generator, *_):
            self.assertNotIn("siqs_seed", state["current"])
            self.assertEqual(state["current"]["n"] * factor, child)
            siqs_seeds.append(generator.getrandbits(63))
            raise BudgetExhaustedError("cancelled")

        with (
            Budget(seconds=8) as budget,
            patch.object(NativeECM, "run", resume),
            patch.object(NativeECM, "run_charts") as charts,
            patch.object(hessian_followup, "_prepare") as prepare,
            patch.object(
                portfolio,
                "_advance_native_qs",
                side_effect=pause_at_descendant,
            ) as next_siqs,
        ):
            resumed = portfolio.factorize_bounded(
                parent, budget=budget, checkpoint=stopped.checkpoint
            )
            self.assertGreater(budget.used, state["charges"]["work"])
        charts.assert_not_called()
        prepare.assert_not_called()
        next_siqs.assert_called_once()
        self.assertEqual(resumed.result.reconstruct(), parent)
        self.assertIn(factor, resumed.result.remaining)
        self.assertEqual(resumed.reason, "cancelled")
        target = [
            job
            for job in resumed.ecm_execution["jobs"]
            if job.get("boundary") == "direct-siqs" and job["n"] == child
        ][-1]
        extension = target["extension"]
        self.assertEqual(extension["progress"], "saved")
        self.assertEqual(extension["hessian"]["progress"], "saved")
        self.assertEqual(extension["hessian"]["incurred_actions"], 0)
        suffix = extension["suyama_suffix"]
        self.assertEqual(suffix["completed"], 16)
        self.assertEqual(suffix["factor_stage"], 1)
        self.assertEqual(
            suffix["incurred_actions"], extension["incurred_actions"]
        )

        with (
            Budget(seconds=8) as budget,
            patch.object(
                portfolio,
                "_advance_native_qs",
                side_effect=pause_at_descendant,
            ) as uninterrupted_siqs,
        ):
            portfolio.factorize_bounded(
                parent, config=config(mode), seed=seed, budget=budget
            )
        uninterrupted_siqs.assert_called_once()
        self.assertEqual(siqs_seeds[0], siqs_seeds[1])

    @unittest.skipUnless(
        (
            build_directory(
                arm64_prac=True,
                polynomial=True,
                short_32k_products=True,
                cubic_cursor_32k=True,
                direct_short_33=True,
            )
            / "manifest.json"
        ).is_file(),
        "ARM64 direct 33-byte short-product image",
    )
    def test_hessian_setup_is_deferred_until_after_the_ordinary_wave(self):
        from v2.ecm.reference_native import hessian_followup
        from v2.execution.allocation import HandoffRequiredError

        mode = DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN
        with (
            Budget(seconds=8) as budget,
            patch.object(hessian_followup, "_prepare") as prepare,
        ):
            early = pre_siqs.run(
                COVERAGE_CHILD,
                config=config(mode),
                budget=budget,
                seed=COVERAGE_SEED,
                lineage=f"{COVERAGE_PARENT}/{COVERAGE_CHILD}/1",
                checkpoint=None,
            )
        prepare.assert_not_called()
        self.assertEqual(early.divisor, COVERAGE_FACTOR)
        self.assertNotIn("hessian", early.stats["ecm_execution"]["extension"])

        with (
            Budget(seconds=8) as budget,
            patch.object(
                hessian_followup,
                "_prepare",
                side_effect=HandoffRequiredError("reserved_wall"),
            ),
        ):
            handed_off = pre_siqs.run(
                HESSIAN_CHILD,
                config=config(mode),
                budget=budget,
                seed=HESSIAN_SEED,
                lineage=f"{HESSIAN_PARENT}/{HESSIAN_CHILD}/1",
                checkpoint=None,
            )
        self.assertIsNone(handed_off.checkpoint)
        self.assertTrue(handed_off.stats["pretest_handoff"])
        extension = handed_off.stats["ecm_execution"]["extension"]
        self.assertEqual(extension["completed"], 32)
        self.assertEqual(extension["hessian"]["prepared"], 0)
        self.assertEqual(extension["hessian"]["progress"], "reserved_wall")

    @unittest.skipUnless(
        (
            build_directory(
                arm64_prac=True,
                polynomial=True,
                short_32k_products=True,
                cubic_cursor_32k=True,
                direct_short_33=True,
            )
            / "manifest.json"
        ).is_file(),
        "ARM64 direct 33-byte short-product image",
    )
    def test_hessian_mode_resumes_the_ordinary_suffix(self):
        from v2.ecm.reference_native import hessian_followup

        settings = dict(
            config=config(DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN),
            seed=COVERAGE_SEED,
            lineage=f"{COVERAGE_PARENT}/{COVERAGE_CHILD}/1",
        )
        run = NativeECM.run

        def interrupt(owner, n, sigmas, budget, **kwargs):
            if owner.b1 == 32_000:
                step, armed, cancelled = owner.step, False, False

                def cancel_after_progress(*args):
                    nonlocal armed, cancelled
                    status = step(*args)
                    if armed:
                        cancelled = True
                    if args[-1].completed:
                        armed = True
                    return status

                owner.step = cancel_after_progress
                budget.budget.cancelled = lambda: cancelled
            return run(owner, n, sigmas, budget, **kwargs)

        with (
            Budget(seconds=8) as budget,
            patch.object(NativeECM, "run", interrupt),
            patch.object(hessian_followup, "_prepare") as prepare,
        ):
            stopped = pre_siqs.run(
                COVERAGE_CHILD, budget=budget, checkpoint=None, **settings
            )
        prepare.assert_not_called()
        self.assertEqual(stopped.reason, "cancelled")
        active = stopped.checkpoint["payload"]["search"]
        self.assertEqual(active["phase"], "suyama")
        self.assertEqual(active["records"], "")
        self.assertTrue(0 < active["native"]["payload"]["completed"] < 12)

        with (
            Budget(seconds=8) as budget,
            patch.object(hessian_followup, "_prepare") as prepare,
        ):
            resumed = pre_siqs.run(
                COVERAGE_CHILD,
                budget=budget,
                checkpoint=stopped.checkpoint,
                **settings,
            )
        prepare.assert_not_called()
        self.assertEqual(resumed.divisor, COVERAGE_FACTOR)
        extension = resumed.stats["ecm_execution"]["extension"]
        self.assertEqual(extension["completed"], 12)
        self.assertNotIn("hessian", extension)
