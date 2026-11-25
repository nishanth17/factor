"""Independent polynomial and recovery oracles for small-prime scores."""

import os
import unittest
from itertools import product

from v2.tests import test_native_siqs as native_tests


def initial_weight(norm, cutoff, twos_cap):
    remaining, twos = abs(norm), 0
    while twos < twos_cap and remaining % 2 == 0:
        remaining //= 2
        twos += 1
    return twos + 2 * int(cutoff > 3 and norm % 3 == 0)


@unittest.skipUnless(
    os.environ.get("FACTOR_NATIVE_SIQS_PRESIEVE_FIXTURE"),
    "explicit native presieve fixture not selected",
)
class PresievePrimitiveTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import cffi

        cls.ffi = cffi.FFI()
        cls.ffi.cdef(
            "int nqs_fixture_presieve6(uint8_t *, const uint32_t *, "
            "const char *);"
            "int nqs_fixture_presieve6_recovery(const uint32_t *, uint64_t *);"
            "uint32_t nqs_fixture_presieve_twos(void);"
        )
        cls.lib = cls.ffi.dlopen(
            os.environ["FACTOR_NATIVE_SIQS_PRESIEVE_FIXTURE"]
        )
        cls.twos_cap = int(cls.lib.nqs_fixture_presieve_twos())
        if cls.twos_cap not in (1, 4):
            raise AssertionError("unsupported native presieve exponent")
        expected = os.environ.get("FACTOR_NATIVE_SIQS_PRESIEVE_TWOS")
        if expected is not None and cls.twos_cap != int(expected):
            raise AssertionError("native presieve fixture mode differs")

    def check_fill(self, coefficients, length, blocks, threshold, cutoff, q2):
        a, b, c = coefficients
        output = self.ffi.new("uint8_t[]", [0xA5] * (length + 32))
        config = self.ffi.new(
            "uint32_t[5]", [length, blocks, threshold, cutoff, q2]
        )
        packed = b"".join(
            str(value).encode().ljust(192, b"\0") for value in coefficients
        )
        before = list(config)
        mode = self.lib.nqs_fixture_presieve6(output + 16, config, packed)
        self.assertIn(mode, (48, 192))
        expected = bytearray(length)
        for offset in range(length):
            x = offset - blocks * 32768
            norm = a * x * x + (b if q2 else 2 * b) * x + c
            weight = initial_weight(norm, cutoff, self.twos_cap)
            expected[offset] = (threshold - weight) % 256
        self.assertEqual(bytes(self.ffi.buffer(output + 16, length)), expected)
        self.assertEqual(list(output)[:16] + list(output)[-16:], [0xA5] * 32)
        self.assertEqual(list(config), before)

    def test_all_residues_centered_coefficients_and_chunk_tails(self):
        modulus = 16 if self.twos_cap == 4 else 6
        centered = range(-modulus // 2, modulus // 2)
        for a, b, c, q2 in product(
            range(1, modulus + 1), centered, centered, (0, 1)
        ):
            for cutoff in (3, 4):
                self.check_fill((a, b, c), 64, 1 + (a % 3), 1, cutoff, q2)
        for blocks in range(1, 9):
            for length in (16, 32, 48, 192, 208, blocks * 65536):
                self.check_fill(
                    (2**511 + 37, -(2**509 + 19), -(2**510 + 23)),
                    length,
                    blocks,
                    127,
                    256,
                    blocks % 2,
                )

    def test_invalid_inputs_leave_output_untouched(self):
        output = self.ffi.new("uint8_t[80]", [0xA5] * 80)
        packed = b"1\0".ljust(192, b"\0") * 3
        for index, value in (
            (0, 0),
            (0, 17),
            (0, 65552),
            (1, 0),
            (1, 9),
            (2, 0),
            (2, 128),
            (3, 1),
            (3, 1025),
            (4, 2),
        ):
            config = [48, 1, 71, 256, 0]
            config[index] = value
            self.assertFalse(
                self.lib.nqs_fixture_presieve6(
                    output, self.ffi.new("uint32_t[5]", config), packed
                )
            )
            self.assertEqual(list(output), [0xA5] * 80)

    def test_small_credit_and_score_exit_restore_registered_scores(self):
        checked_reports = 0
        for cutoff, e2, e3, e5, e257 in product(
            (2, 3, 4, 256), range(6), range(4), range(4), (0, 1, 4)
        ):
            norm = 2**e2 * 3**e3 * 5**e5 * 257**e257
            score = 2 * int(e3 > 0 and cutoff <= 3)
            score += 2 * int(e5 > 0 and cutoff <= 5) + 8 * int(e257 > 0)
            initial = min(e2, self.twos_cap) + 2 * int(e3 > 0 and cutoff > 3)
            byte = (1 - score - initial) % 256
            config = self.ffi.new(
                "uint32_t[7]", [cutoff, 1, byte, norm.bit_length(), e2, e3, e5]
            )
            output = self.ffi.new("uint64_t[3]")
            self.assertIn(
                self.lib.nqs_fixture_presieve6_recovery(config, output),
                (48, 192),
            )
            self.assertEqual(output[1], 8 * int(e257 > 0))
            self.assertEqual(output[2], int(e257 > 0))
            if byte & 128:
                credit = score + e2
                if cutoff > 3:
                    credit += 2 * e3
                if cutoff > 5:
                    credit += 2 * e5
                self.assertEqual(output[0], credit)
                checked_reports += 1
        self.assertGreater(checked_reports, 500)


@unittest.skipUnless(
    os.environ.get("FACTOR_NATIVE_SIQS_BUILD"),
    "explicit native SIQS build not selected",
)
class PresievePipelineTests(unittest.TestCase):
    def test_current_polynomials_match_every_score_byte(self):
        oracle = native_tests.NativeBackendTests()
        for multiplier, cutoff, blocks in (
            (2, 256, 1),
            (145, 256, 1),
            (5, 2, 2),
            (5, 3, 3),
            (5, 4, 4),
            (2, 256, 8),
        ):
            with oracle.owner(
                n=native_tests.N,
                threads=1,
                multiplier=multiplier,
                small_prime_cutoff=cutoff,
                blocks=blocks,
                factor_base_size=8015,
            ) as owner:
                power16 = bool(owner.manifest.get("presieve_power16"))
                if not (owner.manifest.get("presieve_period6") or power16):
                    self.skipTest("small-prime initializer not selected")
                for gray in (0, 1, 3):
                    coefficients, entries, expected = oracle.expected_scores(
                        owner, 7, gray
                    )
                    a, b, c = coefficients
                    q2 = multiplier * owner.n % 8 == 1
                    for offset in range(len(expected)):
                        x = offset - blocks * 32768
                        norm = a * x * x + (b if q2 else 2 * b) * x + c
                        initial = initial_weight(
                            norm, cutoff, 4 if power16 else 1
                        )
                        expected[offset] = (expected[offset] - initial) % 256
                    tile = owner.ffi.new("uint8_t[32768]")
                    for block in range(2 * blocks):
                        self.assertTrue(
                            owner.lib.nqs_debug_sieve_block(
                                owner.context, 7, gray, block, tile, 32768
                            )
                        )
                        self.assertEqual(
                            bytes(owner.ffi.buffer(tile, 32768)),
                            expected[block * 32768 : (block + 1) * 32768],
                            (multiplier, cutoff, blocks, gray, block),
                        )
                self.assertEqual(owner.snapshot()["blocks"], 0)
