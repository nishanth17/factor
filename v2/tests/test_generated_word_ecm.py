"""Exact ECM oracles and coverage proofs for generated word-cofactor plans."""

import math
import os
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from v2.ecm import core
from v2.qs.native.word_ecm_plan import (
    BABIES,
    BABY_ACTIONS,
    BOUNDS,
    COMPACT_BOUNDS,
    chain_programs,
    render,
    render_chains,
    render_setup,
    schedules,
    setup_certificates,
)
from v2.qs.native_siqs import NativeSIQS
from v2.qs.native_siqs_parameters import NativeSIQSConfig
from v2.tests.test_native_word_ecm import prime


class GeneratedPlanTests(unittest.TestCase):
    def test_reproducible_setup_constants_and_singularity_support(self):
        path = Path(__file__).resolve().parents[1] / (
            "qs/native/siqs/generated_ecm_setup.h"
        )
        self.assertEqual(path.read_text(), render_setup())
        for row in setup_certificates():
            sigma = row["sigma"]
            u, v = sigma**2 - 5, 4 * sigma
            numerator = (v - u) ** 3 * (3 * u + v)
            denominator = 16 * u**3 * v
            self.assertEqual(row["x"], u**3)
            self.assertEqual(row["z"], v**3)
            self.assertEqual(row["negative"], -numerator)
            self.assertEqual(row["denominator"], denominator)
            discriminant = 16 * numerator * (numerator - denominator)
            for q in range(3, 1370, 2):
                if prime(q):
                    self.assertEqual(
                        discriminant % q == 0, q in row["singular_primes"]
                    )

    def test_shared_baby_integer_certificate(self):
        known = {1}
        for output, left, right, difference in BABY_ACTIONS:
            self.assertNotIn(output, known)
            self.assertIn(left, known)
            self.assertIn(right, known)
            if not difference:
                self.assertEqual(left, right)
                self.assertEqual(output, 2 * left)
            else:
                self.assertIn(difference, known)
                self.assertEqual(difference, abs(left - right))
                self.assertEqual(output, left + right)
            known.add(output)
        self.assertLessEqual(len(BABY_ACTIONS), 14)
        self.assertTrue(set(BABIES) | {60} <= known)

    def test_reproducible_prac_actions_and_live_dependencies(self):
        from v2.ecm import prac

        path = Path(__file__).resolve().parents[1] / (
            "qs/native/siqs/generated_ecm_chains.h"
        )
        self.assertEqual(path.read_text(), render_chains())
        for chain, live in chain_programs():
            self.assertTrue(prac.verify_chain(chain))
            values = {0: 1}
            for node, (left, right, difference) in enumerate(
                chain.instructions, 1
            ):
                if node not in live:
                    continue
                if difference < 0:
                    value = 2 * values[left]
                else:
                    a, b, d = values[left], values[right], values[difference]
                    self.assertIn(d, (abs(a - b), a + b))
                    value = a + b if d == abs(a - b) else abs(a - b)
                values[node] = value
            self.assertEqual(values[chain.output], chain.scalar)
            additions = sum(
                difference >= 0
                for node, (_, _, difference) in enumerate(
                    chain.instructions, 1
                )
                if node in live
            )
            doublings = len(values) - 1 - additions
            old_cost = (
                0
                if chain.scalar == 1
                else 11 * (chain.scalar.bit_length() - 1) + 5
            )
            self.assertLessEqual(6 * additions + 5 * doublings, old_cost)

    def test_reproducible_powers_and_complete_prime_coverage(self):
        path = Path(__file__).resolve().parents[1] / (
            "qs/native/siqs/generated_ecm_plans.h"
        )
        self.assertEqual(path.read_text(), render())
        for plan in schedules(BOUNDS + COMPACT_BOUNDS):
            b1, b2 = plan["b1"], plan["b2"]
            self.assertEqual(
                math.prod(value for _, _, value in plan["powers"]),
                math.lcm(*range(1, b1 + 1)),
            )
            expected = {
                q
                for q in range(b1 + 1, b2 + 1)
                if all(q % d for d in range(2, math.isqrt(q) + 1))
            }
            represented = set()
            for center, mask in enumerate(plan["masks"]):
                for bit, distance in enumerate(BABIES):
                    if not mask & (1 << bit):
                        continue
                    pair = {60 * center - distance, 60 * center + distance}
                    self.assertTrue(pair & expected)
                    represented.update(pair & expected)
            self.assertEqual(represented, expected)


@unittest.skipUnless(
    os.environ.get("FACTOR_NATIVE_SIQS_BUILD"),
    "explicit native SIQS build not selected",
)
class GeneratedNativeTests(unittest.TestCase):
    def setUp(self):
        value = int(
            "3769859261608038995436223980485720541"
            "822813250615483112470266436399997"
        )
        config = NativeSIQSConfig.for_input(
            value, threads=1, factor_base_size=128
        )
        self.owner = NativeSIQS(
            value,
            config,
            build_directory=Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"]),
        )
        self.addCleanup(self.owner.close)
        self.ffi, self.lib = self.owner.ffi, self.owner.lib

    def require_generated(self):
        if not self.owner.manifest.get("generated_word_ecm", False):
            self.skipTest("generated word ECM not selected")

    def assert_point(self, actual, expected, n):
        self.assertTrue(all(0 <= value < n for value in actual))
        self.assertNotEqual(tuple(actual), (0, 0))
        self.assertEqual(
            actual[0] * expected[1] % n, actual[1] * expected[0] % n
        )

    def test_fixed_setup_matches_generic_math_and_nonunit_recovery(self):
        self.require_generated()
        fixed = self.owner.manifest.get("generated_fixed_setup", False)
        certificates = self.owner.manifest.get(
            "generated_setup_certificates", 32
        )
        values = self.ffi.new("uint64_t[7]")
        large = 2**33 + 1
        while not prime(large):
            large += 2
        for curve, row in enumerate(setup_certificates()):
            numbers = {large, 2**52 - 1}
            for q in row["singular_primes"]:
                numbers.add(q * large)
                if q**3 * large < 2**52:
                    numbers.add(q**3 * large)
            denominator = row["denominator"]
            while denominator % 2 == 0:
                denominator //= 2
            if 2**32 <= denominator < 2**52:
                numbers.add(denominator)
            for n in numbers:
                expected = core.setup_curve(n, row["sigma"])
                self.assertTrue(
                    self.lib.nqs_debug_generated_setup(
                        n,
                        curve,
                        values,
                        7,
                    )
                )
                accepted = expected.point is not None
                self.assertEqual(bool(values[4]), accepted)
                self.assertEqual(values[3], expected.factor or 0)
                certified = fixed and curve < certificates
                self.assertEqual(bool(values[5]), certified and accepted)
                if accepted:
                    self.assertEqual(
                        list(values[0:3]), [*expected.point, expected.a24]
                    )
                    self.assertEqual(values[6], 1 if certified else 2)
                else:
                    self.assertEqual(list(values[0:3]), [0, 0, 0])
        for n in (0, 2**32 - 1, 2**32 + 2, 2**52 + 1):
            self.assertFalse(
                self.lib.nqs_debug_generated_setup(
                    n,
                    0,
                    values,
                    7,
                )
            )

    def test_setup_stage1_babies_and_giants_against_existing_ecm(self):
        self.require_generated()
        values = self.ffi.new("uint64_t[29]")
        bounds = (
            COMPACT_BOUNDS
            if self.owner.manifest.get("generated_compact_plan", False)
            else BOUNDS
        )
        plans = schedules(bounds)
        for bits in (33, 40, 41, 44, 45, 48, 49, 52):
            n = 2 ** (bits - 1) + 123
            while not prime(n):
                n += 2
            index = (
                0
                if bits <= 40
                else 1
                if bits <= 44
                else 2
                if bits <= 48
                else 3
            )
            plan = plans[index]
            for curve in (0, 5, 7, 31):
                setup = core.setup_curve(n, 6 + curve)
                for center in (0, 1, 2, len(plan["masks"]) - 1):
                    self.assertTrue(
                        self.lib.nqs_debug_generated_curve(
                            n, curve, center, values, 29
                        )
                    )
                    if setup.factor is not None or setup.retry:
                        self.assertEqual(values[8], setup.factor or n)
                        continue
                    self.assertEqual(
                        tuple(values[0:3]), (*setup.point, setup.a24)
                    )
                    self.assertEqual(
                        (values[3], values[4]), (plan["b1"], plan["b2"])
                    )
                    expected = core.scalar_multiply(
                        core.stage_one_scalar(plan["b1"]),
                        *setup.point,
                        n,
                        setup.a24,
                    )
                    point = tuple(int(v) for v in values[5:7])
                    self.assert_point(point, expected, n)
                    self.assertEqual(values[7], math.gcd(point[1], n))
                    self.assertEqual(
                        (values[9], values[10]), (6 + curve, 2**64 % n)
                    )
                    if center:
                        self.assert_point(
                            values[11:13],
                            core.scalar_multiply(
                                60 * center, *point, n, setup.a24
                            ),
                            n,
                        )
                        for j, distance in enumerate(BABIES):
                            self.assert_point(
                                values[13 + 2 * j : 15 + 2 * j],
                                core.scalar_multiply(
                                    distance, *point, n, setup.a24
                                ),
                                n,
                            )

    def test_singular_setup_and_mixed_factor_batch_recovery(self):
        self.require_generated()
        values = self.ffi.new("uint64_t[29]")
        for sigma, small in ((6, 31), (11, 29), (13, 41)):
            n = small * 1000000000039
            setup = core.setup_curve(n, sigma)
            self.assertTrue(
                self.lib.nqs_debug_generated_curve(n, sigma - 6, 0, values, 29)
            )
            if setup.factor is not None or setup.retry:
                self.assertEqual(values[8], setup.factor or n)
            else:
                self.assertEqual(tuple(values[0:3]), (*setup.point, setup.a24))

        p, q = 65537, 65539
        n = p * q
        result = self.ffi.new("uint64_t[3]")
        for terms, expected in (((p, q), p), ((0, q), q), ((0, 1), 0)):
            packed = self.ffi.new("uint64_t[]", list(terms))
            self.assertTrue(
                self.lib.nqs_debug_generated_batch(
                    n, packed, len(terms), 0, result, 3
                )
            )
            self.assertEqual(tuple(result), (expected, 0, 1))
            self.assertTrue(
                self.lib.nqs_debug_generated_batch(
                    n, packed, len(terms), 2, result, 3
                )
            )
            self.assertEqual((result[0], result[1]), (0, 1))

    def test_every_generated_scalar_and_exceptional_point(self):
        self.require_generated()
        output = self.ffi.new("uint64_t[2]")
        scalars = [0, 4, 6, 112] + [c.scalar for c, _ in chain_programs()]
        for bits in (33, 40, 41, 44, 45, 48, 49, 52):
            n = 2 ** (bits - 1) + 123
            while not prime(n):
                n += 2
            for curve in (0, 7, 31):
                setup = core.setup_curve(n, 6 + curve)
                if setup.factor is not None or setup.retry:
                    continue
                for scalar in scalars:
                    self.assertTrue(
                        self.lib.nqs_debug_generated_multiply(
                            n, *setup.point, setup.a24, scalar, output, 2
                        )
                    )
                    self.assert_point(
                        list(output),
                        core.scalar_multiply(
                            scalar, *setup.point, n, setup.a24
                        ),
                        n,
                    )
                for point in ((1, 0), (0, 1)):
                    for scalar in scalars:
                        self.assertTrue(
                            self.lib.nqs_debug_generated_multiply(
                                n, *point, setup.a24, scalar, output, 2
                            )
                        )
                        expected = (
                            point if scalar & 1 and not point[0] else (1, 0)
                        )
                        self.assert_point(list(output), expected, n)
            for x, z, a24, scalar in (
                (0, 0, 1, 7),
                (n, 1, 1, 7),
                (1, n, 1, 7),
                (1, 1, n, 7),
                (1, 1, 1, 113),
            ):
                output[0], output[1] = 17, 19
                self.assertFalse(
                    self.lib.nqs_debug_generated_multiply(
                        n, x, z, a24, scalar, output, 2
                    )
                )
                self.assertEqual(list(output), [17, 19])

    def test_specialized_products_at_width_and_zero_carry_boundaries(self):
        import random

        self.require_generated()
        rng = random.Random(131822)
        output = self.ffi.new("uint64_t *")
        for n in (
            2**32 + 1,
            2**32 + 3,
            2**40 - 1,
            2**44 + 1,
            2**48 - 1,
            2**52 - 1,
        ):
            inverse_radix = pow(2**64, -1, n)
            # Force encoded operands whose product low word is zero even
            # when the full product is nonzero, as well as both carry cases.
            edges = [
                value * inverse_radix % n
                for value in (0, 1, 2**32, n - 2, n - 1)
            ]
            pairs = [(a, b) for a in edges for b in edges]
            pairs += [(rng.randrange(n), rng.randrange(n)) for _ in range(256)]
            for a, b in pairs:
                self.assertTrue(
                    self.lib.nqs_debug_generated_product(a, b, n, output)
                )
                self.assertEqual(output[0], a * b % n)
            output[0] = 17
            self.assertFalse(
                self.lib.nqs_debug_generated_product(n, 0, n, output)
            )
            self.assertEqual(output[0], 17)
        for n in (0, 2**32 - 1, 2**32 + 2, 2**52 + 1):
            output[0] = 17
            self.assertFalse(
                self.lib.nqs_debug_generated_product(0, 0, n, output)
            )
            self.assertEqual(output[0], 17)

    def test_shared_babies_exceptional_retry_and_every_injected_poll(self):
        self.require_generated()
        n = 2**40 + 123
        while not prime(n):
            n += 2
        output = self.ffi.new("uint64_t[20]")
        normal = core.setup_curve(n, 6)
        self.assertIsNone(normal.factor)
        self.assertFalse(normal.retry)
        # This exact a24 gives [3](2:1)=infinity on a nonsingular curve.
        # The shared graph encounters that known difference and must retry.
        order_three = (-7 * pow(128, -1, n)) % n
        self.assertEqual(core.scalar_multiply(3, 2, 1, n, order_three)[1], 0)
        for point, a24, expect_shared in (
            (normal.point, normal.a24, True),
            ((2, 1), order_three, False),
            ((0, 1), normal.a24, False),
            ((1, 0), normal.a24, False),
        ):
            self.assertTrue(
                self.lib.nqs_debug_generated_babies(
                    n, *point, a24, 0, output, 20
                )
            )
            selected = self.owner.manifest.get(
                "generated_shared_babies", False
            )
            self.assertEqual(bool(output[18]), selected and expect_shared)
            for i, scalar in enumerate(BABIES + (60,)):
                # Keep the order-two oracle explicit; the generic ladder is
                # only the oracle for the finite normal and order-three cases.
                if point == (0, 1):
                    expected = point if scalar & 1 else (1, 0)
                else:
                    expected = core.scalar_multiply(scalar, *point, n, a24)
                self.assert_point(list(output)[2 * i : 2 * i + 2], expected, n)
            polls = int(output[19])
            for stop_after in range(1, polls + 1):
                for j in range(20):
                    output[j] = 17
                self.assertFalse(
                    self.lib.nqs_debug_generated_babies(
                        n, *point, a24, stop_after, output, 20
                    )
                )
                self.assertEqual(list(output), [17] * 20)

    def test_continuation_cross_terms_match_independent_integer_algebra(self):
        import random

        self.require_generated()
        rng = random.Random(9983)
        output = self.ffi.new("uint64_t *")
        for n in (2**32 + 1, 2**40 - 1, 2**48 + 1, 2**52 - 1):
            coordinates = [(0, 0, 0, 0), (n - 1, 0, 0, n - 1)]
            coordinates += [
                tuple(rng.randrange(n) for _ in range(4)) for _ in range(256)
            ]
            for gx, gz, bx, bz in coordinates:
                self.assertTrue(
                    self.lib.nqs_debug_generated_cross(
                        n, gx, gz, bx, bz, output
                    )
                )
                self.assertEqual(output[0], (gx * bz - bx * gz) % n)
            output[0] = 17
            self.assertFalse(
                self.lib.nqs_debug_generated_cross(n, n, 0, 0, 0, output)
            )
            self.assertEqual(output[0], 17)

    def test_every_poll_misses_and_no_fallback_on_cancel(self):
        self.require_generated()
        n = 2**51 + 123
        while not prime(n):
            n += 2
        values = self.ffi.new("uint64_t[10]")
        self.assertTrue(self.lib.nqs_debug_generated_ecm(n, 2, 0, values, 10))
        self.assertEqual((values[0], values[1], values[6]), (0, 2, 0))
        if self.owner.manifest.get("generated_shared_babies", False):
            self.assertGreater(values[9], 0)
        else:
            self.assertEqual(values[9], 0)
        polls = int(values[5])
        self.assertGreater(polls, 30)
        for stop_after in range(1, polls + 1):
            self.assertTrue(
                self.lib.nqs_debug_generated_ecm(n, 2, stop_after, values, 10)
            )
            self.assertEqual(
                (values[0], values[5], values[6]), (0, stop_after, 1)
            )
        selected = self.ffi.new("uint64_t[3]")
        self.assertTrue(
            self.lib.nqs_debug_generated_split64(
                65537 * 65539, 7, 1, selected, 3
            )
        )
        self.assertEqual(tuple(selected), (0, 7, 1))

    def test_selected_path_fallback_widths_and_concurrent_scratch(self):
        enabled = self.owner.manifest.get("generated_word_ecm", False)
        curves = self.owner.manifest.get("generated_word_curves", 8)
        cases = (
            1009 * 1013,
            65537 * 65539,
            1000003 * 1000033,
            10000019 * 10000169,
            1000000007 * 1000000009,
        )

        def check(value):
            selected = self.ffi.new("uint64_t[3]")
            direct = self.ffi.new("uint64_t[10]")
            baseline = self.ffi.new("uint64_t[3]")
            self.assertTrue(
                self.lib.nqs_debug_generated_ecm(value, curves, 0, direct, 10)
            )
            self.assertTrue(
                self.lib.nqs_debug_generated_split64(value, 7, 0, selected, 3)
            )
            self.assertEqual(selected[2], enabled)
            factor = int(selected[0])
            if factor:
                self.assertTrue(1 < factor < value and value % factor == 0)
            if direct[0]:
                self.assertEqual(tuple(selected[0:2]), (direct[0], 7))
            else:
                self.assertTrue(
                    self.lib.nqs_debug_split_selected(value, 7, 0, baseline, 3)
                )
                self.assertEqual(tuple(selected[0:2]), tuple(baseline[0:2]))
            return factor

        expected = [check(value) for value in cases]
        with ThreadPoolExecutor(max_workers=4) as pool:
            actual = list(pool.map(check, cases * 4))
        self.assertEqual(actual, expected * 4)

    def test_whole_qs_executes_generated_worker_path(self):
        self.require_generated()
        value = int(
            "5217970015041569932668280769025232153490854767"
            "6967183606465688133194424427499101"
        )
        config = NativeSIQSConfig.for_input(
            value, threads=2, max_polynomials=512
        )
        with NativeSIQS(
            value,
            config,
            build_directory=Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"]),
        ) as owner:
            result = owner.run()
            self.assertEqual(result.status, "exhausted")
            self.assertEqual(result.stats["polynomials"], 512)
            counts = owner.ffi.new("uint64_t[6]")
            self.assertTrue(
                owner.lib.nqs_debug_generated_counts(owner.context, counts, 6)
            )
            self.assertGreater(counts[0], 0)
            self.assertGreater(counts[1], 0)
            self.assertGreater(counts[2], 0)
            self.assertEqual(counts[0], counts[2] + counts[3] + counts[4])
            self.assertEqual(counts[4], 0)
            self.assertLess(counts[5], 1024)
