"""Native paired/wheel coverage, exact arithmetic, recovery and ownership."""

import json
import pickle
import unittest
from contextlib import ExitStack
from dataclasses import replace
from math import gcd
from struct import pack
from unittest.mock import patch

from v2.ecm import core
from v2.ecm.curve_chain_search import ChainConfig
from v2.ecm.curve_native_pairs import NativePairedContinuation
from v2.ecm.curve_native_pairs_programs import RECORD, compile_pairs
from v2.ecm.curve_native_search import NativeChainSearch
from v2.ecm.native_packet import SOURCE
from v2.execution.budget import Budget, BudgetExhaustedError
from v2.execution.portfolio_config import (
    PortfolioConfig,
    close_execution_context,
)
from v2.execution.stage_jobs import advance_job, new_job, prime_cursor
from v2.tests.test_curve_family_native_continuation import (
    actual_family_states,
    source_context,
)
from v2.tests.test_curve_family_native_pairs_programs import source
from v2.tests.test_curve_family_native_search import outcomes, python_result

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()


def allowance(**options):
    return Budget(seconds=15, cpu_seconds=15, rss_bytes=8 * 2**30, **options)


def configuration(b1=17, b2=251, *, distance=None, wheel=None, batch=4):
    return PortfolioConfig(
        trial_bound=2,
        rho_attempts=0,
        pm1_attempts=0,
        siqs=None,
        ecm_tiers=((b1, b2, 1),),
        ecm_kernel="python",
        ecm_chain_mode="off",
        gcd_batch=batch,
        segment_size=128 if wheel and wheel > 32 else 16,
        ecm_program_bytes=1024**2,
        ecm_pair_distance=distance,
        ecm_pair_wheel=wheel,
    )


def python_run(n, point, a24, b1, b2, context, config, budget):
    job = new_job("ecm", n, 0, b1, b2)
    job.update(
        phase="stage_two_setup",
        value=list(point),
        a24=a24,
        cursor=prime_cursor(b1 + 1, b2 + 1),
    )
    while not job["done"]:
        advance_job(job, budget, context, config)
    return job


def crt(first, p, second, q):
    return first + p * ((second - first) * pow(p, -1, q) % q)


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativePairTests(unittest.TestCase):
    def assert_point(self, actual, expected, n):
        self.assertEqual(
            (actual[0] * expected[1] - expected[0] * actual[1]) % n, 0
        )
        self.assertEqual(tuple(actual), tuple(expected))

    def test_actual_families_widths_tables_products_and_retained_plans(self):
        with allowance() as budget, NativePairedContinuation() as owner:
            count = 0
            for distance, wheel in (
                (0, None),
                (2, None),
                (6, None),
                (None, 2),
                (None, 30),
                (None, 210),
            ):
                config = configuration(distance=distance, wheel=wheel)
                context = source_context(config, budget)
                try:
                    for n in (1009, 10**60 - 17, 10**80 - 11, 10**100 - 17):
                        for (
                            family,
                            model,
                            point,
                            coefficient,
                            _,
                        ) in actual_family_states(n, budget):
                            if model != "montgomery":
                                continue
                            expected = python_run(
                                n,
                                point,
                                coefficient,
                                17,
                                251,
                                context,
                                config,
                                budget,
                            )
                            actual = owner.run(
                                n,
                                point,
                                coefficient,
                                17,
                                251,
                                budget,
                                context,
                                config,
                                family=family,
                                diagnostics=True,
                            )
                            self.assertEqual(
                                actual,
                                {
                                    key: expected[key]
                                    for key in ("done", "factor", "phase")
                                },
                            )
                            diagnostic = owner.last_diagnostics
                            self.assertEqual(
                                diagnostic["center"], expected["center"]
                            )
                            self.assertEqual(
                                diagnostic["product"], expected["product"]
                            )
                            self.assertEqual(
                                diagnostic["terms"], expected["terms"]
                            )
                            if distance or wheel:
                                self.assertEqual(
                                    diagnostic["baby"],
                                    [
                                        tuple(p) if p else None
                                        for p in expected["baby"]
                                    ],
                                )
                                for key in ("pair_step", "giant", "previous"):
                                    self.assert_point(
                                        diagnostic[key], expected[key], n
                                    )
                            if actual["factor"]:
                                self.assertEqual(
                                    actual["factor"] * (n // actual["factor"]),
                                    n,
                                )
                            count += 1
                finally:
                    close_execution_context(context)
            self.assertEqual(count, 144)
            self.assertEqual(owner.native_entries, count)
            self.assertGreater(owner.cache_hits, 0)

    def test_independent_affine_order_pairs_recover_minus_and_plus_only_tail(
        self,
    ):
        # The original independent affine fixtures certify orders19/23 and
        # orders19/41 on A=6. One product saturates at different CRT primes.
        cases = (
            (151 * 367, crt(29, 151, 13, 367), 13, 23, 4, None, 151),
            (151 * 163, crt(29, 151, 55, 163), 18, 41, None, 30, 151),
            (151 * 163, crt(29, 151, 55, 163), 30, 41, None, 30, 163),
        )
        with allowance() as budget, NativePairedContinuation() as owner:
            for n, x, b1, b2, distance, wheel, factor in cases:
                config = configuration(
                    b1, b2, distance=distance, wheel=wheel, batch=1
                )
                context = source_context(config, budget)
                try:
                    expected = python_run(
                        n, (x, 1), 2, b1, b2, context, config, budget
                    )
                    actual = owner.run(
                        n,
                        (x, 1),
                        2,
                        b1,
                        b2,
                        budget,
                        context,
                        config,
                        family="affine-order-control",
                        diagnostics=True,
                    )
                    self.assertEqual(actual["factor"], factor)
                    self.assertEqual(actual["phase"], "pair_scalar_replay")
                    self.assertEqual(actual["factor"], expected["factor"])
                    self.assertEqual(
                        owner.last_diagnostics["recovery_side"],
                        int(factor == 163),
                    )
                finally:
                    close_execution_context(context)

    def test_native_proof_refuses_tampering_and_borrowed_program_destruction(
        self,
    ):
        with allowance() as budget, NativePairedContinuation() as owner:
            owner._ensure_loaded(1009, budget)
            coverage, block = source(17, 151, 18, 152, 4, budget)
            program = compile_pairs(coverage, block)
            rows = list(RECORD.iter_unpack(program.records))
            swapped = rows[:]
            at = next(i for i, row in enumerate(rows) if row[2] and row[3])
            center, offset, minus, plus = swapped[at]
            swapped[at] = center, offset, plus, minus
            variants = (
                replace(program, records=program.records[:-32]),
                replace(
                    program, records=program.records + program.records[-32:]
                ),
                replace(
                    program,
                    records=b"".join(pack("<QQQQ", *r) for r in swapped),
                ),
                replace(program, lo=20),
                replace(program, primes=program.primes[:-8]),
            )
            for bad in variants:
                ffi = owner.ffi
                output = ffi.new("ecm_curve_family_pair_program **")
                primes = ffi.new("unsigned char[]", bad.primes)
                records = ffi.new("unsigned char[]", bad.records)
                try:
                    status = owner.lib.ecm_curve_family_pair_program_create(
                        output,
                        bad.b1,
                        bad.b2,
                        bad.lo,
                        bad.hi,
                        bad.distance,
                        bad.wheel,
                        primes,
                        len(bad.primes),
                        records,
                        len(bad.records),
                    )
                    self.assertNotEqual(status, 0)
                    self.assertEqual(output[0], ffi.NULL)
                finally:
                    if output[0] != ffi.NULL:
                        owner._destroy_program(output[0])
                    for pointer in (records, primes, output):
                        ffi.release(pointer)
            pointer, _ = owner._register(program, budget)
            for i, value in enumerate((1009, 2, 1, 2)):
                raw = value.to_bytes(
                    max(1, (value.bit_length() + 7) // 8), "big"
                )
                owner.ffi.memmove(owner._values[i].data, raw, len(raw))
                owner._values[i].size = len(raw)
            self.assertEqual(
                owner.lib.ecm_curve_family_pairs_begin(
                    owner.context, owner._values, 17, 151, 4, 0, 4
                ),
                0,
            )
            while owner._read()["status"] == 1:
                owner.lib.ecm_curve_family_step(owner.context, 5, 32)
            self.assertEqual(owner._read()["status"], 9)
            # A later block cannot silently replace the missing first block.
            later_coverage, later_block = source(17, 151, 50, 80, 4, budget)
            later = compile_pairs(later_coverage, later_block)
            later_pointer, _ = owner._register(later, budget)
            self.assertEqual(
                owner.lib.ecm_curve_family_pairs_feed(
                    owner.context, later_pointer
                ),
                -1,
            )
            self.assertEqual(
                owner.lib.ecm_curve_family_pairs_feed(owner.context, pointer),
                0,
            )
            self.assertEqual(owner._destroy_program(pointer), -1)
            owner.lib.ecm_curve_family_abort(owner.context)

            # Centers are full words even though current prime bounds fit
            # 32 bits. The independent native proof must not truncate them.
            b1, b2 = 2**32 - 2046, 2**32 - 1
            coverage, block = source(
                b1,
                b2,
                b1 + 1,
                b2 + 1,
                128,
                budget,
                values=(2**32 - 5,),
            )
            boundary = compile_pairs(coverage, block)
            self.assertGreater(
                next(RECORD.iter_unpack(boundary.records))[0], 2**32
            )
            owner._register(boundary, budget)

    def test_cancellation_settles_work_releases_programs_and_owner_is_reusable(
        self,
    ):
        config = configuration(wheel=30)
        with allowance() as preparation:
            context = source_context(config, preparation)
            try:
                for after in (1, 4, 20, 60):
                    with NativePairedContinuation(
                        _cancel_after=after
                    ) as owner:
                        with allowance() as budget:
                            with self.assertRaises(InterruptedError):
                                owner.run(
                                    1009,
                                    (2, 1),
                                    2,
                                    17,
                                    251,
                                    budget,
                                    context,
                                    config,
                                    family="control",
                                )
                            self.assertGreater(budget.used, 0)
                            self.assertEqual(owner.last_info["status"], 5)
                        owner.lib.ecm_curve_family_faults(owner.context, 0)
                        with allowance() as budget:
                            outcome = owner.run(
                                1009,
                                (2, 1),
                                2,
                                17,
                                251,
                                budget,
                                context,
                                config,
                                family="control",
                            )
                            self.assertTrue(outcome["done"])
                        with self.assertRaises(TypeError):
                            pickle.dumps(owner)
                    owner.close()
                    with (
                        allowance() as budget,
                        self.assertRaises(RuntimeError),
                    ):
                        owner.run(
                            1009,
                            (2, 1),
                            2,
                            17,
                            251,
                            budget,
                            context,
                            config,
                            family="control",
                        )
            finally:
                close_execution_context(context)

    def test_empty_contiguous_blocks_cache_refusal_and_native_only_numerics(
        self,
    ):
        config = configuration(113, 139, distance=0)
        with allowance() as budget, NativePairedContinuation() as owner:
            context = source_context(config, budget)
            context.segment_size = 4
            try:
                expected = python_run(
                    1009, (2, 1), 2, 113, 139, context, config, budget
                )
                with ExitStack() as patches:
                    for name in (
                        "scalar_multiply",
                        "point_double",
                        "point_add",
                    ):
                        patches.enter_context(
                            patch.object(
                                core,
                                name,
                                side_effect=AssertionError(
                                    "Python numerical entry"
                                ),
                            )
                        )
                    patches.enter_context(
                        patch(
                            "v2.ecm.curve_native_pairs.PROGRAM_CACHE_BYTES", 0
                        )
                    )
                    actual = owner.run(
                        1009,
                        (2, 1),
                        2,
                        113,
                        139,
                        budget,
                        context,
                        config,
                        family="control",
                    )
                self.assertEqual(actual["factor"], expected["factor"])
                self.assertEqual(actual["phase"], expected["phase"])
                self.assertEqual(owner.program_refills, 4)
                self.assertEqual(owner.unretained, 4)
                self.assertEqual(owner._cache_bytes, 0)
            finally:
                close_execution_context(context)

    def test_full_native_search_pair_flags_resume_and_python_controls(self):
        with allowance() as budget:
            for family in ("suyama11", "gkl4", "jkl_edwards"):
                for options in (
                    dict(pair_distance=0),
                    dict(pair_distance=2),
                    dict(pair_wheel=30),
                ):
                    config = ChainConfig(
                        family=family,
                        b1=17,
                        b2=61,
                        attempts=2,
                        stop_on_factor=False,
                        **options,
                    )
                    expected = python_result(10**60 - 17, 2, config, budget)
                    with NativeChainSearch(
                        10**60 - 17, 2, config, budget
                    ) as owner:
                        owner.run(max_attempts=1)
                        checkpoint = json.loads(json.dumps(owner.checkpoint()))
                        actual = owner.run()
                    self.assertEqual(outcomes(actual), outcomes(expected))
                    resumed = NativeChainSearch.from_checkpoint(checkpoint)
                    with resumed.budget, resumed:
                        self.assertEqual(
                            outcomes(resumed.run()), outcomes(actual)
                        )
            with self.assertRaisesRegex(ValueError, "uncertified"):
                ChainConfig(family="jkl_hessian", pair_wheel=30)

    def test_chart_refusal_is_charged_before_publication_and_no_partial_output(
        self,
    ):
        config = configuration(distance=2)
        with allowance() as budget, NativePairedContinuation() as owner:
            context = source_context(config, budget)
            try:
                for n, point, coefficient in (
                    (15, (5, 1), 2),
                    (15, (2, 1), 0),
                    (15, (2, 0), 2),
                ):
                    before = budget.used
                    with self.assertRaisesRegex(ValueError, "import refused"):
                        owner.run(
                            n,
                            point,
                            coefficient,
                            17,
                            251,
                            budget,
                            context,
                            config,
                            family="control",
                        )
                    self.assertGreater(budget.used, before)
                    self.assertEqual(owner._read()["status"], 0)
                self.assertEqual(gcd(2, 1009), 1)
                stopped = False

                def cancel():
                    return stopped

                with allowance(cancelled=cancel) as limited:
                    stopped = True
                    with self.assertRaises(BudgetExhaustedError):
                        owner.run(
                            1009,
                            (2, 1),
                            2,
                            17,
                            251,
                            limited,
                            context,
                            config,
                            family="control",
                        )
                with allowance() as fresh:
                    self.assertTrue(
                        owner.run(
                            1009,
                            (2, 1),
                            2,
                            17,
                            251,
                            fresh,
                            context,
                            config,
                            family="control",
                        )["done"]
                    )
            finally:
                close_execution_context(context)
