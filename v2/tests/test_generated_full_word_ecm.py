"""Independent full-u64 arithmetic and lifecycle checks for native word ECM."""

import math
import os
import random
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from v2.ecm import core
from v2.native_siqs import NativeSIQS, NativeSIQSConfig


@unittest.skipUnless(
    os.environ.get("FACTOR_NATIVE_SIQS_BUILD"),
    "explicit native SIQS build not selected",
)
class GeneratedFullWordTests(unittest.TestCase):
    def setUp(self):
        number = int(
            "3769859261608038995436223980485720541"
            "822813250615483112470266436399997"
        )
        config = NativeSIQSConfig.for_input(
            number, threads=1, factor_base_size=128
        )
        self.owner = NativeSIQS(
            number,
            config,
            build_directory=Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"]),
        )
        self.addCleanup(self.owner.close)
        if not self.owner.manifest.get("generated_full_word", False):
            self.skipTest("full-word generated ECM not selected")
        self.ffi, self.lib = self.owner.ffi, self.owner.lib

    def test_products_all_widths_and_readonly_refusals(self):
        result = self.ffi.new("uint64_t *")
        radix = 2**64
        moduli = (
            2**32 + 1,
            2**40 - 1,
            2**48 - 1,
            2**52 - 1,
            2**52 + 1,
            2**60 - 1,
            2**63 - 1,
            2**63 + 1,
            radix - 59,
            radix - 1,
        )
        for n in moduli:
            rng = random.Random(n ^ 104729)
            inverse_radix = pow(radix, -1, n)
            edges = sorted(
                {
                    0,
                    1,
                    n // 2,
                    n - 2,
                    n - 1,
                    2**32 % n,
                    *(
                        value * inverse_radix % n
                        for value in (1, 2**32, n - 1)
                    ),
                }
            )
            pairs = [(a, b) for a in edges for b in edges]
            pairs += [(rng.randrange(n), rng.randrange(n)) for _ in range(96)]
            for a, b in pairs:
                self.assertTrue(
                    self.lib.nqs_debug_generated_product(a, b, n, result)
                )
                self.assertEqual(result[0], a * b % n)
            for a, b in ((n, 0), (0, n)):
                result[0] = 165
                self.assertFalse(
                    self.lib.nqs_debug_generated_product(a, b, n, result)
                )
                self.assertEqual(result[0], 165)
        for n in (0, 1, 2**32 - 1, 2**32 + 2, radix - 2):
            result[0] = 165
            self.assertFalse(
                self.lib.nqs_debug_generated_product(0, 0, n, result)
            )
            self.assertEqual(result[0], 165)
        self.assertFalse(
            self.lib.nqs_debug_generated_product(
                0, 0, radix - 1, self.ffi.NULL
            )
        )

    def test_every_curve_setup_wide_and_nonunit(self):
        values = self.ffi.new("uint64_t[7]")
        moduli = {2**52 + 1, 2**63 - 1, 2**63 + 1, 2**64 - 59, 2**64 - 1}
        for curve in range(32):
            sigma = 6 + curve
            u, v = sigma**2 - 5, 4 * sigma
            numerator = (v - u) ** 3 * (3 * u + v)
            denominator = 16 * u**3 * v
            singular = next(
                q for q in range(3, 1371, 2) if denominator % q == 0
            )
            quotient = (2**64 - 1) // singular
            quotient -= 1 - (quotient & 1)
            for n in sorted(moduli | {singular * quotient}):
                divisor = math.gcd(denominator, n)
                accepted = divisor == 1
                if accepted:
                    a24 = numerator * pow(denominator, -1, n) % n
                    divisor = math.gcd((4 * a24 - 2) ** 2 - 4, n)
                    accepted = divisor == 1
                factor = divisor if 1 < divisor < n else 0
                self.assertTrue(
                    self.lib.nqs_debug_generated_setup(n, curve, values, 7)
                )
                self.assertEqual(bool(values[4]), accepted)
                self.assertEqual(values[3], factor)
                if accepted:
                    self.assertEqual(
                        list(values[0:3]), [u**3 % n, v**3 % n, a24]
                    )
                else:
                    self.assertEqual(list(values[0:3]), [0, 0, 0])

    def test_wide_scalar_actions_against_python_ecm(self):
        values = self.ffi.new("uint64_t[7]")
        output = self.ffi.new("uint64_t[2]")
        for n in (2**61 - 1, 2**64 - 59):
            for curve in (0, 7, 31):
                self.assertTrue(
                    self.lib.nqs_debug_generated_setup(n, curve, values, 7)
                )
                self.assertTrue(values[4])
                x, z, a24 = map(int, values[0:3])
                for scalar in (0, 1, 2, 3, 4, 7, 29, 60, 112):
                    self.assertTrue(
                        self.lib.nqs_debug_generated_multiply(
                            n, x, z, a24, scalar, output, 2
                        )
                    )
                    expected = core.scalar_multiply(scalar, x, z, n, a24)
                    actual = list(map(int, output))
                    self.assertTrue(all(0 <= value < n for value in actual))
                    self.assertNotEqual(actual, [0, 0])
                    self.assertEqual(
                        actual[0] * expected[1] % n,
                        actual[1] * expected[0] % n,
                    )

    def test_wide_execution_stops_and_concurrent_scratch(self):
        prime = 2**64 - 59
        values = self.ffi.new("uint64_t[10]")
        self.assertTrue(
            self.lib.nqs_debug_generated_ecm(prime, 1, 0, values, 10)
        )
        self.assertEqual(
            (values[0], values[1], values[6], values[7]), (0, 1, 0, 1)
        )
        polls = int(values[5])
        self.assertTrue(0 < polls < 4096)
        for stop in range(1, polls + 1):
            self.assertTrue(
                self.lib.nqs_debug_generated_ecm(prime, 1, stop, values, 10)
            )
            self.assertEqual(
                (values[0], values[5], values[6], values[7]), (0, stop, 1, 1)
            )

        numbers = (
            2**64 - 1,
            4294967291 * 4294967279,
            1000000007 * 1000000009,
            65537 * 65539,
        ) * 2

        def split(number):
            output = self.ffi.new("uint64_t[10]")
            self.assertTrue(
                self.lib.nqs_debug_generated_ecm(number, 8, 0, output, 10)
            )
            factor = int(output[0])
            self.assertTrue(output[7])
            self.assertFalse(output[6])
            if factor:
                self.assertTrue(1 < factor < number and number % factor == 0)
            return tuple(map(int, output))

        expected = [split(number) for number in numbers]
        self.assertTrue(any(value[0] for value in expected[:3]))
        with ThreadPoolExecutor(max_workers=3) as executor:
            self.assertEqual(list(executor.map(split, numbers)), expected)


if __name__ == "__main__":
    unittest.main()
