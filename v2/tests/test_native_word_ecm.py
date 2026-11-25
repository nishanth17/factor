"""Independent integer oracles for the optional QS word cofactor splitter."""

import os
import unittest
from math import gcd, prod
from pathlib import Path
from random import Random

from v2.qs.native_siqs import NativeSIQS
from v2.qs.native_siqs_parameters import NativeSIQSConfig


def prime(n):
    """Deterministic u64 oracle, using Python modular powers."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        value = pow(a, d, n)
        if value in (1, n - 1):
            continue
        for _ in range(s - 1):
            value = value * value % n
            if value == n - 1:
                break
        else:
            return False
    return True


def ladder(point, scalar, s, n):
    def double(p):
        x, z = p
        aa, bb = (x + z) ** 2 % n, (x - z) ** 2 % n
        delta = (aa - bb) % n
        return aa * bb % n, delta * (bb + s * delta) % n

    def add(a, b):
        u = (a[0] - a[1]) * (b[0] + b[1]) % n
        v = (a[0] + a[1]) * (b[0] - b[1]) % n
        return point[1] * (u + v) ** 2 % n, point[0] * (u - v) ** 2 % n

    a, b = point, double(point)
    for bit in bin(scalar)[3:]:
        joined = add(a, b)
        if bit == "1":
            a, b = joined, double(b)
        else:
            a, b = double(a), joined
    return a


@unittest.skipUnless(
    os.environ.get("FACTOR_NATIVE_SIQS_BUILD"),
    "explicit native SIQS build not selected",
)
class NativeWordECMTests(unittest.TestCase):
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

    def require_word_ecm(self):
        if not self.owner.manifest.get("word_ecm", False):
            self.skipTest("optional word ECM build not selected")

    def test_selected_path_and_domain_fallback(self):
        selected = self.ffi.new("uint64_t[3]")
        direct = self.ffi.new("uint64_t[7]")
        enabled = self.owner.manifest.get("word_ecm", False)
        for value in (
            1009 * 1013,
            65537**2,
            1000003 * 1000033,
            10000019 * 10000169,
            1000000007 * 1000000009,
        ):
            self.assertTrue(self.lib.nqs_debug_word_ecm(value, 0, direct, 7))
            self.assertTrue(
                self.lib.nqs_debug_split_selected(value, 7, 0, selected, 3)
            )
            self.assertEqual(selected[2], enabled)
            factor = int(selected[0])
            if factor:
                self.assertTrue(1 < factor < value and value % factor == 0)
            if direct[0]:
                self.assertEqual(selected[0], direct[0])
                # Proves production used fixed curves rather than rho.
                self.assertEqual(selected[1], 7)
            else:
                original = self.ffi.new("uint64_t[7]")
                self.assertTrue(
                    self.lib.nqs_debug_split_equivalence(
                        value, 7, 0, original, 7
                    )
                )
                self.assertEqual(
                    (selected[0], selected[1]), (original[1], original[3])
                )
            if not enabled:
                self.assertEqual(list(direct), [0] * 7)

    def test_positive_reduction_full_input_width(self):
        self.require_word_ecm()
        random = Random(826)
        result = self.ffi.new("uint64_t *")
        for n in (2**32 + 1, 2**33 - 9, 2**40 + 1, 2**48 - 59, 2**52 - 1):
            cases = [
                (a, b)
                for a in (0, 1, n - 1, n, 2**64 - 1)
                for b in (0, 1, n - 1)
            ]
            cases += [
                (random.getrandbits(64), random.randrange(n))
                for _ in range(32)
            ]
            for a, b in cases:
                self.assertTrue(
                    self.lib.nqs_debug_word_ecm_product(a, b, n, result)
                )
                self.assertEqual(result[0], a * b * pow(2**64, -1, n) % n)
        for n in (0, 1, 2**32 - 1, 2**40, 2**52 + 1):
            self.assertFalse(
                self.lib.nqs_debug_word_ecm_product(0, 0, n, result)
            )

    def test_fixed_curves_and_stage1_against_integer_ladder(self):
        self.require_word_ecm()
        values = self.ffi.new("uint64_t[9]")
        odd_primes = (
            3,
            5,
            7,
            11,
            13,
            17,
            19,
            23,
            29,
            31,
            37,
            41,
            43,
            47,
            53,
            59,
            61,
            67,
            71,
            73,
            79,
            83,
        )
        for bits in (33, 39, 40, 41, 44, 45, 48, 49, 52):
            n = 2 ** (bits - 1) + 123
            while not prime(n):
                n += 2
            b1 = (
                27
                if bits <= 40
                else 47
                if bits <= 44
                else 70
                if bits <= 48
                else 85
            )
            powers = {p: 1 for p in odd_primes if p <= b1}
            powers[3], powers[5] = (4 if b1 in (47, 85) else 3), 2
            if b1 >= 70:
                powers[7] = 2
            if b1 == 47:
                del powers[47]
            even = 1
            while even < 2 * b1:
                even *= 2
            multiplier = even * prod(p**e for p, e in powers.items())
            for index, sigma in enumerate((11, 61, 56, 81, 83, 7, 30, 51)):
                self.assertTrue(
                    self.lib.nqs_debug_word_ecm_curve(n, index, values, 9)
                )
                u, v = sigma**2 - 5, 4 * sigma
                denominator = 16 * u**3 * v
                expected_gcd = gcd(denominator, n)
                if expected_gcd != 1:
                    self.assertEqual(values[8], expected_gcd)
                    continue
                s = (v - u) ** 3 * (3 * u + v) * pow(denominator, -1, n) % n
                point = (u**3 % n, v**3 % n)
                self.assertEqual(tuple(values[0:4]), (*point, s, b1))
                expected = ladder(point, multiplier, s, n)
                actual = (int(values[4]), int(values[5]))
                self.assertNotEqual(expected, (0, 0))
                self.assertNotEqual(actual, (0, 0))
                self.assertEqual(
                    actual[0] * expected[1] % n, actual[1] * expected[0] % n
                )
                self.assertLess(values[6], n)
                self.assertEqual(values[7], 2**64 % n)

        n = 29 * 1000000000039
        self.assertTrue(self.lib.nqs_debug_word_ecm_curve(n, 0, values, 9))
        self.assertEqual(values[8], gcd(16 * (11**2 - 5) ** 3 * 44, n))

    def test_every_injected_poll_and_finite_curve_exhaustion(self):
        self.require_word_ecm()
        n = 2**51 + 123
        while not prime(n):
            n += 2
        values = self.ffi.new("uint64_t[7]")
        self.assertTrue(self.lib.nqs_debug_word_ecm(n, 0, values, 7))
        self.assertEqual(values[0], 0)
        self.assertEqual(list(values[1:4]), [8, 8, 8])
        polls = int(values[4])
        for stop_after in range(1, polls + 1):
            self.assertTrue(
                self.lib.nqs_debug_word_ecm(n, stop_after, values, 7)
            )
            self.assertEqual(
                (values[0], values[4], values[5]), (0, stop_after, 1)
            )
            self.assertLessEqual(values[1], 8)
        selected = self.ffi.new("uint64_t[3]")
        self.assertTrue(
            self.lib.nqs_debug_split_selected(
                1000003 * 1000033, 7, 1, selected, 3
            )
        )
        self.assertEqual((selected[0], selected[1]), (0, 7))
