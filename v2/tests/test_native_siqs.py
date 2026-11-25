"""Independent polynomial oracles for the separate native SIQS engine."""

import os
import unittest
from dataclasses import replace
from math import log2, prod
from pathlib import Path

from v2.qs.factor_base import modular_square_roots
from v2.qs.native_siqs_parameters import NativeSIQSConfig

N = 3769859261608038995436223980485720541822813250615483112470266436399997


class ParameterTests(unittest.TestCase):
    def test_larger_starting_rows_and_certified_training_inputs(self):
        import json

        from v2.benchmarks.suites.build_phase_two_corpus import (
            verify_certificates,
        )

        for bits, size in ((281, 26767), (298, 35247), (299, 36991)):
            row = NativeSIQSConfig.for_input(1 << (bits - 1))
            self.assertEqual(row.factor_base_size, size)
            self.assertEqual(row.blocks, 3)
            self.assertEqual(row.dlp_exponent100, 174)
            self.assertEqual(row.dlp_denominator, 1)
        self.assertEqual(NativeSIQSConfig.for_input(10**90 - 1).blocks, 3)
        with self.assertRaises(ValueError):
            NativeSIQSConfig.for_input(1 << 299)
        row = NativeSIQSConfig.for_input(10**89, factor_base_size=60000)
        self.assertLess(row.factor_base_size + row.row_excess + 1, 65536)
        with self.assertRaises(ValueError):
            replace(row, factor_base_size=60001)

        path = Path(__file__).resolve().parents[1] / (
            "benchmarks/inputs/corpora/native_siqs_90_training.json"
        )
        corpus = json.loads(path.read_text())
        verify_certificates(corpus["certificates"])
        self.assertEqual(len(corpus["fixtures"]), 3)
        seen = set()
        for fixture in corpus["fixtures"]:
            p, q = (item[0] for item in fixture["factors"])
            self.assertEqual(fixture["n"], p * q)
            self.assertNotEqual(p, q)
            self.assertEqual(len(str(p)), 45)
            self.assertEqual(len(str(q)), 45)
            self.assertEqual(len(str(p * q)), 90)
            self.assertEqual(fixture["split"], "training")
            seen.add(p * q)
        self.assertEqual(len(seen), 3)

    def test_exact_table_rows_and_falling_interpolation(self):
        row = NativeSIQSConfig.for_input(1 << 231)
        self.assertEqual(row.factor_base_size, 8015)
        self.assertEqual(row.threshold, 71)
        self.assertEqual(row.blocks, 1)
        self.assertEqual(row.dlp_exponent100, 162)
        self.assertEqual(
            NativeSIQSConfig.for_input(1 << 197).factor_base_size, 5887
        )
        self.assertEqual(
            NativeSIQSConfig.for_input(1 << 247).factor_base_size, 14959
        )
        sixty = NativeSIQSConfig.for_input(
            184588327429134665274371130716524279307810464092225802093243
        )
        self.assertEqual((sixty.factor_base_size, sixty.threshold), (5727, 69))
        between = NativeSIQSConfig.for_input(1 << 232)
        self.assertEqual(
            (between.dlp_exponent100, between.dlp_denominator), (1301, 8)
        )

    def test_explicit_selection_and_limits(self):
        config = NativeSIQSConfig.for_input(N, threads=1, multiplier=2)
        self.assertEqual(config.threads, 1)
        for changes in (
            {"threads": True},
            {"blocks": 0},
            {"threshold": 128},
            {"max_relations": 128},
            {"dlp_exponent100": 99},
        ):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                replace(config, **changes)
        with self.assertRaises(ValueError):
            NativeSIQSConfig.for_input(123)


@unittest.skipUnless(
    os.environ.get("FACTOR_NATIVE_SIQS_BUILD"),
    "explicit native SIQS build not selected",
)
class NativePolynomialTests(unittest.TestCase):
    def test_exact_score_budget_integer_bound_and_wrapping(self):
        from v2.qs.native_siqs import NativeSIQS

        directory = Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"])
        config = NativeSIQSConfig.for_input(N, threads=1, factor_base_size=128)
        with NativeSIQS(N, config, build_directory=directory) as owner:
            budget = owner.lib.nqs_debug_score_budget
            unknown = 2**32 - 1
            for bits, min_log, admitted in (
                (128, 1, True),
                (129, 1, False),
                (227, 8, True),
                (228, 8, True),
                (229, 8, False),
                (238, 13, True),
                (239, 13, False),
                (255, 31, False),
                (256, 31, False),
            ):
                for threshold in (0, 71, 127):
                    for score in range(256):
                        byte = (threshold - score) % 256
                        for removed in (0, score // 2, score):
                            self.assertEqual(
                                budget(
                                    bits, min_log, threshold, byte, removed
                                ),
                                score - removed if admitted else unknown,
                                (bits, min_log, threshold, score, removed),
                            )
            for args in (
                (0, 8, 71, 200, 0),
                (100, 0, 71, 200, 0),
                (100, 32, 71, 200, 0),
                (100, 8, 128, 200, 0),
                (100, 8, 71, 256, 0),
                (100, 8, 71, 200, 256),
                (100, 8, 71, 70, 2),
            ):
                self.assertEqual(budget(*args), unknown, args)

            # Real integer products independently check the score's relation
            # to the norm, including repeated factors that score only once.
            primes = (257, 263, 509, 65521, 524287)
            for power in (1, 2, 5, 10, 20):
                norm = 1
                score = 0
                for p in primes:
                    norm *= p**power
                    score += round(log2(p))
                    actual = budget(
                        norm.bit_length(), 8, 71, (71 - score) % 256, 0
                    )
                    if actual != unknown:
                        self.assertEqual(actual, score)

    def test_group_hit_predicate_coordinates_tags_and_tails(self):
        from v2.qs.native_siqs import NativeSIQS

        directory = Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"])
        config = NativeSIQSConfig.for_input(N, threads=1, factor_base_size=128)
        with NativeSIQS(N, config, build_directory=directory) as owner:
            ffi, lib = owner.ffi, owner.lib
            for bits in (16, 17, 18):
                width = 1 << bits
                bitmap = ffi.new("uint64_t[]", width // 64)
                positions = [0, 63, 64, width - 1, width // 2, 127, 128]
                hits = ffi.new(
                    "uint32_t[]",
                    [(0xFF << 24) | (15 << bits) | x for x in positions],
                )
                for length in range(len(positions) + 1):
                    for selected in (None, *positions, 1, width - 2):
                        if selected is not None:
                            bitmap[selected >> 6] = 1 << (selected & 63)
                        self.assertEqual(
                            lib.nqs_debug_group_hit_filter(
                                hits, length, bitmap, width // 64, bits
                            ),
                            1 + (selected in positions[:length]),
                            (bits, length, selected),
                        )
                        if selected is not None:
                            bitmap[selected >> 6] = 0

                for count, words, field_bits in (
                    (257, width // 64, bits),
                    (1, 0, bits),
                    (1, width // 64 + 1, bits),
                    (1, 1, 15),
                    (1, 1, 19),
                    (4, 1, bits),
                ):
                    self.assertFalse(
                        lib.nqs_debug_group_hit_filter(
                            hits, count, bitmap, words, field_bits
                        )
                    )
                self.assertFalse(
                    lib.nqs_debug_group_hit_filter(
                        ffi.NULL, 0, bitmap, width // 64, bits
                    )
                )
                self.assertFalse(
                    lib.nqs_debug_group_hit_filter(
                        hits, 0, ffi.NULL, width // 64, bits
                    )
                )
                self.assertFalse(any(bitmap))

                full_group = ffi.new("uint32_t[256]", [width - 1] * 256)
                self.assertEqual(
                    lib.nqs_debug_group_hit_filter(
                        full_group, 256, bitmap, width // 64, bits
                    ),
                    1,
                )
                bitmap[width // 64 - 1] = 1 << 63
                self.assertEqual(
                    lib.nqs_debug_group_hit_filter(
                        full_group, 256, bitmap, width // 64, bits
                    ),
                    2,
                )

    def test_registered_compression_empty_full_and_guard_stores(self):
        from v2.qs.native_siqs import NativeSIQS

        directory = Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"])
        config = NativeSIQSConfig.for_input(N, threads=1, factor_base_size=128)
        with NativeSIQS(N, config, build_directory=directory) as owner:
            ffi, lib = owner.ffi, owner.lib
            enabled = (
                owner.manifest.get("branchfree_hits")
                and owner.manifest["neon"]
            )
            words = (0xFFFFFFFF, 0x12345678, 0x80000001, 0)
            source = ffi.new("uint32_t[4]", words)
            marker = 0xA5A5A5A5
            for mask in range(16):
                selected = [words[i] for i in range(4) if mask & (1 << i)]
                for initial in (0, 1, 4, 7, 8):
                    output = ffi.new("uint32_t[14]", [marker] * 14)
                    count = ffi.new("uint32_t *", marker)
                    accepted = lib.nqs_debug_registered_compression(
                        mask, initial, source, output + 1, 12, count
                    )
                    expected = [marker] * 14
                    if enabled and initial + len(selected) <= 8:
                        self.assertTrue(accepted)
                        self.assertEqual(count[0], initial + len(selected))
                        expected[1 + initial : 5 + initial] = selected + [
                            0
                        ] * (4 - len(selected))
                    else:
                        self.assertFalse(accepted)
                        self.assertEqual(count[0], marker)
                    self.assertEqual(list(output), expected, (mask, initial))

            output = ffi.new("uint32_t[12]", [marker] * 12)
            count = ffi.new("uint32_t *", marker)
            for mask, initial, length in ((16, 0, 12), (0, 9, 12), (0, 0, 11)):
                self.assertFalse(
                    lib.nqs_debug_registered_compression(
                        mask, initial, source, output, length, count
                    )
                )
            self.assertFalse(
                lib.nqs_debug_registered_compression(
                    0, 0, ffi.NULL, output, 12, count
                )
            )
            self.assertFalse(
                lib.nqs_debug_registered_compression(
                    0, 0, source, output, 12, output
                )
            )
            self.assertFalse(
                lib.nqs_debug_registered_compression(
                    0, 0, output, output, 12, count
                )
            )
            self.assertEqual(list(output), [marker] * 12)
            self.assertEqual(count[0], marker)
            self.assertEqual(owner.snapshot()["polynomials"], 0)

    def test_exact_euclidean_inverse_and_refusals(self):
        from math import gcd

        from v2.qs.native_siqs import NativeSIQS

        directory = Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"])
        config = NativeSIQSConfig.for_input(N, threads=1, factor_base_size=128)
        with NativeSIQS(N, config, build_directory=directory) as owner:
            result = owner.ffi.new("uint32_t *")
            inverse = owner.lib.nqs_debug_euclid_inverse
            for p in (
                2,
                3,
                5,
                7,
                31,
                127,
                257,
                65521,
                131071,
                524287,
                999983,
                1999993,
                2000000,
            ):
                values = (
                    range(1, p)
                    if p <= 257
                    else (1, 2, 3, p // 3, p // 2, p - 3, p - 2, p - 1)
                )
                for a in values:
                    result[0] = 0x12345678
                    ok = bool(inverse(a, p, result))
                    self.assertEqual(ok, gcd(a, p) == 1, (a, p))
                    if ok:
                        self.assertEqual(result[0], pow(a, -1, p))
                    else:
                        self.assertEqual(result[0], 0x12345678)
            for a, p in (
                (0, 3),
                (3, 3),
                (1, 1),
                (1, 2000001),
                (6, 15),
                (1000000, 2000000),
            ):
                result[0] = 0x12345678
                self.assertFalse(inverse(a, p, result))
                self.assertEqual(result[0], 0x12345678)
            self.assertFalse(inverse(1, 2, owner.ffi.NULL))

    def test_registered_a_pool_and_every_gray_root(self):
        import json

        from v2.qs.native_siqs import NativeSIQS

        directory = Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"])
        manifest = json.loads((directory / "manifest.json").read_text())
        pool_size = manifest.get("a_pool_size", 0)
        if not pool_size:
            self.skipTest("explicit alternate A-prime pool not selected")

        corpus = Path(__file__).resolve().parents[1] / (
            "benchmarks/inputs/corpora/native_siqs_90_training.json"
        )
        larger = json.loads(corpus.read_text())["fixtures"][0]["n"]
        smaller = int(
            "521797001504156993266828076902523215349085476769671836064656"
            "88133194424427499101"
        )
        for value, multiplier in ((smaller, 2), (larger, 7)):
            config = NativeSIQSConfig.for_input(
                value, threads=1, multiplier=multiplier, factor_base_size=2048
            )
            with NativeSIQS(value, config, build_directory=directory) as owner:
                initial, entries = owner.debug_polynomial(7, 0)
                a = initial[0]
                indices = [
                    i for i, (p, _, _) in enumerate(entries) if a % p == 0
                ]
                primes = [entries[i][0] for i in indices]
                self.assertGreater(len(primes), 2)
                self.assertLessEqual(len(primes), 20)
                self.assertEqual(a, prod(primes))
                self.assertTrue(all(i < pool_size for i in indices))
                self.assertTrue(all(p < 32768 for p in primes))
                if pool_size >= 512:
                    self.assertTrue(any(p > 4000 for p in primes))
                self.assertEqual(
                    owner.debug_polynomial(7, 0), (initial, entries)
                )

                q2 = multiplier * value % 8 == 1
                roots = {
                    p: modular_square_roots(multiplier * value, p)
                    for p, _, _ in entries
                    if p != 2 and a % p
                }
                inverses = {p: pow((2 if q2 else 1) * a, -1, p) for p in roots}
                for gray in range(2 ** (len(primes) - 1)):
                    (actual_a, b, c), actual = owner.debug_polynomial(7, gray)
                    self.assertEqual(actual_a, a)
                    self.assertEqual(
                        b * b - multiplier * value, (4 if q2 else 1) * a * c
                    )
                    for p, r1, r2 in actual:
                        if p == 2 or a % p == 0:
                            self.assertEqual((r1, r2), (2**32 - 1,) * 2)
                            continue
                        expected = {
                            (r - b) * inverses[p] % p for r in roots[p]
                        }
                        self.assertEqual({r1, r2}, expected, (gray, p))
                with self.assertRaises(ValueError):
                    owner.debug_polynomial(7, 2 ** (len(primes) - 1))
                self.assertEqual(owner.snapshot()["polynomials"], 0)

    def test_gray_coefficients_and_every_ordinary_root(self):
        from v2.qs.native_siqs import NativeSIQS

        directory = Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"])
        for multiplier in (2, 5, 145):
            config = NativeSIQSConfig.for_input(
                N, threads=1, multiplier=multiplier, factor_base_size=1024
            )
            with NativeSIQS(N, config, build_directory=directory) as owner:
                (initial_a, _, _), initial_entries = owner.debug_polynomial(
                    7, 0
                )
                roots = {
                    p: modular_square_roots(multiplier * N, p)
                    for p, _, _ in initial_entries
                    if p != 2 and initial_a % p
                }
                q2 = multiplier * N % 8 == 1
                inverses = {
                    p: pow((2 if q2 else 1) * initial_a, -1, p) for p in roots
                }
                factor_count = sum(
                    initial_a % p == 0 for p, _, _ in initial_entries
                )
                previous = None
                for gray in range(2 ** (factor_count - 1)):
                    (a, b, c), entries = owner.debug_polynomial(7, gray)
                    q2 = multiplier * N % 8 == 1
                    divisor = 4 * a if q2 else a
                    self.assertEqual(b * b - multiplier * N, divisor * c)
                    if previous is not None:
                        self.assertEqual(a, previous)
                    previous = a
                    for p, r1, r2 in entries:
                        if p == 2 or a % p == 0:
                            self.assertEqual((r1, r2), (2**32 - 1,) * 2)
                            continue
                        expected = {
                            (root - b) * inverses[p] % p for root in roots[p]
                        }
                        self.assertEqual(
                            {r1, r2}, expected, (multiplier, gray, p)
                        )
                        self.assertTrue(0 <= r1 < p and 0 <= r2 < p)
                with self.assertRaises(ValueError):
                    owner.debug_polynomial(7, 2**19)
            owner.close()
            with self.assertRaises(RuntimeError):
                owner.debug_polynomial(7, 0)


@unittest.skipUnless(
    os.environ.get("FACTOR_NATIVE_SIQS_BUILD"),
    "explicit native SIQS build not selected",
)
class NativeBackendTests(unittest.TestCase):
    small = 3276000000000417782448000009450104461301

    def owner(self, n=None, **overrides):
        from v2.qs.native_siqs import NativeSIQS

        n = self.small if n is None else n
        config = NativeSIQSConfig.for_input(n, **overrides)
        return NativeSIQS(
            n, config, build_directory=os.environ["FACTOR_NATIVE_SIQS_BUILD"]
        )

    def expected_scores(self, owner, family, gray):
        """Independently score the separately checked canonical root stream."""
        coefficients, entries = owner.debug_polynomial(family, gray)
        width = 2 * owner.config.blocks * 32768
        scores = bytearray([owner.config.threshold]) * width
        for p, r1, r2 in entries:
            if p < owner.config.small_prime_cutoff or r1 == 2**32 - 1:
                continue
            weight = round(log2(p))
            for root in {r1, r2}:
                first = (root + owner.config.blocks * 32768) % p
                for offset in range(first, width, p):
                    scores[offset] = (scores[offset] - weight) % 256
        return coefficients, entries, scores

    def expected_sparse_survivors(self, owner, coefficients, entries, scores):
        """Reconstruct norms and small-prime credit without native recovery."""
        a, b, c = coefficients
        multiplier = owner.snapshot()["multiplier"]
        q2 = multiplier * owner.n % 8 == 1
        survivors = []
        for offset, score in enumerate(scores):
            if not score & 128:
                continue
            x = offset - owner.config.blocks * 32768
            norm = a * x * x + (b if q2 else 2 * b) * x + c
            if not norm:
                continue
            credit = owner.config.threshold + 256 - score
            remaining = abs(norm)
            for i, (p, _, _) in enumerate(entries):
                if p >= owner.config.small_prime_cutoff and i != 0:
                    continue
                while remaining % p == 0:
                    remaining //= p
                    credit += round(log2(p))
            if (
                credit
                >= owner.config.threshold + owner.manifest["small_credit"]
            ):
                survivors.append(offset)
        return survivors

    def assert_relations(self, owner, result):
        from v2.common.utils import is_prime_bf

        ffi, lib = owner.ffi, owner.lib
        largest = owner.snapshot()["pmax"]
        seen_primes = set()
        for combined, total in (
            (0, result.stats["relations"]),
            (1, result.stats["cycles"]),
        ):
            for index in range(total):
                u, square = ffi.new("char[192]"), ffi.new("char[192]")
                factors = ffi.new(
                    "nqs_factor[]", owner.config.factor_base_size
                )
                count, sign = (
                    ffi.new("uint32_t *"),
                    ffi.new("uint32_t *"),
                )
                lp1, lp2 = ffi.new("uint64_t *"), ffi.new("uint64_t *")
                self.assertTrue(
                    lib.nqs_debug_relation(
                        owner.context,
                        combined,
                        index,
                        u,
                        square,
                        192,
                        factors,
                        owner.config.factor_base_size,
                        count,
                        sign,
                        lp1,
                        lp2,
                    )
                )
                for prime in (int(lp1[0]), int(lp2[0])):
                    if prime == 1 or prime in seen_primes:
                        continue
                    self.assertGreater(prime, largest)
                    self.assertLessEqual(
                        prime,
                        largest * owner.config.large_prime_multiplier,
                    )
                    self.assertTrue(is_prime_bf(prime), prime)
                    seen_primes.add(prime)
                rhs = int(ffi.string(square)) ** 2 * int(lp1[0]) * int(lp2[0])
                for j in range(count[0]):
                    p = lib.nqs_prime(owner.context, factors[j].index)
                    rhs = rhs * pow(p, factors[j].exponent, owner.n) % owner.n
                if sign[0]:
                    rhs = -rhs
                self.assertEqual(
                    pow(int(ffi.string(u)), 2, owner.n),
                    rhs % owner.n,
                )

    def global_mode(self, owner):
        return owner.config.blocks == 1 or (
            2 <= owner.config.blocks <= 4
            and owner.manifest["wide_direct"]
            and owner.manifest["neon"]
            and owner.snapshot()["pmax"] >= 32768
        )

    def test_carried_medium_views_scores_order_and_polynomial_reuse(self):
        identities = ((0, 0), (0, 3), (9, 1))
        for blocks, multiplier in ((2, 2), (3, 5), (4, 2)):
            with self.owner(
                n=N,
                threads=1,
                multiplier=multiplier,
                blocks=blocks,
                factor_base_size=2048,
                max_polynomials=8,
                row_excess=4096,
            ) as owner:
                ffi, lib = owner.ffi, owner.lib
                enabled = (
                    owner.manifest.get("carried_medium_roots")
                    and self.global_mode(owner)
                    and (
                        owner.manifest["small_split_sink"]
                        or owner.manifest["medium_split_sink"]
                    )
                )
                families = ffi.new("uint64_t[]", [x[0] for x in identities])
                grays = ffi.new("uint32_t[]", [x[1] for x in identities])
                oracles = [owner.debug_polynomial(*x)[1] for x in identities]
                # Ending at block0 leaves next=1. The following trajectory
                # starts at1, exposing a missing polynomial/family reset.
                for sequence in (
                    tuple(range(2 * blocks)),
                    (1, 2, 2, 0, 1, 2, 0),
                ):
                    visits = len(identities) * len(sequence)
                    root_length = visits * 2 * owner.config.factor_base_size
                    score_length = visits * 32768
                    block_order = ffi.new("uint32_t[]", sequence)
                    roots = ffi.new("uint32_t[]", root_length)
                    scores = ffi.new("uint8_t[]", score_length)
                    counts = ffi.new("uint64_t[2]", [17, 19])
                    arguments = (
                        owner.context,
                        families,
                        grays,
                        len(identities),
                        block_order,
                        len(sequence),
                        roots,
                        root_length,
                        scores,
                        score_length,
                        counts,
                        2,
                    )
                    self.assertEqual(
                        bool(lib.nqs_debug_carried_blocks(*arguments)),
                        bool(enabled),
                    )
                    if not enabled:
                        self.assertEqual(list(counts), [17, 19])
                        continue
                    self.assertGreater(counts[0], counts[1])
                    self.assertGreater(counts[1], 0)
                    for t, entries in enumerate(oracles):
                        for j, block in enumerate(sequence):
                            visit = t * len(sequence) + j
                            expected = (
                                bytearray([owner.config.threshold]) * 32768
                            )
                            tracked = 0
                            for i, (p, r1, r2) in enumerate(entries):
                                at = visit * 2 * len(entries) + 2 * i
                                if roots[at] != 2**32 - 1:
                                    self.assertLess(p, 32768)
                                    self.assertNotEqual(r1, 2**32 - 1)
                                    self.assertEqual(
                                        {roots[at], roots[at + 1]},
                                        {
                                            (r + (blocks - block - 1) * 32768)
                                            % p
                                            for r in (r1, r2)
                                        },
                                    )
                                    tracked += 1
                                if (
                                    p < owner.config.small_prime_cutoff
                                    or r1 == 2**32 - 1
                                ):
                                    continue
                                weight = round(log2(p))
                                for root in {r1, r2}:
                                    start = (
                                        root + (blocks - block) * 32768
                                    ) % p
                                    for offset in range(start, 32768, p):
                                        expected[offset] = (
                                            expected[offset] - weight
                                        ) % 256
                            self.assertGreater(tracked, 0)
                            actual = bytes(
                                ffi.buffer(scores + visit * 32768, 32768)
                            )
                            self.assertEqual(
                                actual, expected, (blocks, t, block)
                            )

                    before = list(counts)
                    invalid = list(arguments)
                    invalid[7] -= 1
                    self.assertFalse(lib.nqs_debug_carried_blocks(*invalid))
                    block_order[0] = 2 * blocks
                    self.assertFalse(lib.nqs_debug_carried_blocks(*arguments))
                    self.assertEqual(list(counts), before)
                self.assertEqual(owner.snapshot()["polynomials"], 0)

    def test_larger_global_scores_roots_recovery_and_reciprocal_widths(self):
        import json

        path = Path(__file__).resolve().parents[1] / (
            "benchmarks/inputs/corpora/native_siqs_90_training.json"
        )
        value = json.loads(path.read_text())["fixtures"][0]["n"]
        repaired = upper_recovered = 0
        for blocks, multiplier in ((3, 2), (4, value % 8)):
            with self.owner(
                n=value, threads=1, blocks=blocks, multiplier=multiplier
            ) as owner:
                ffi, lib = owner.ffi, owner.lib
                global_available = self.global_mode(owner)
                self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
                self.assertGreater(owner.config.factor_base_size, 32768)
                width = 2 * blocks * 32768
                for gray in (0, 1, 3):
                    coefficients, entries = owner.debug_polynomial(7, gray)
                    a, b, c = coefficients
                    q2 = multiplier * value % 8 == 1
                    self.assertEqual(
                        b * b - multiplier * value, a * c * (4 if q2 else 1)
                    )
                    self.assertGreater(a.bit_length(), 128)
                    for p, r1, r2 in entries:
                        if p == 2 or a % p == 0:
                            self.assertEqual((r1, r2), (2**32 - 1,) * 2)
                            continue
                        roots = modular_square_roots(multiplier * value, p)
                        inverse = pow((2 if q2 else 1) * a, -1, p)
                        self.assertEqual(
                            {r1, r2}, {(r - b) * inverse % p for r in roots}
                        )

                    for block in range(2 * blocks):
                        expected = bytearray([owner.config.threshold]) * 32768
                        for p, r1, r2 in entries:
                            if (
                                p < owner.config.small_prime_cutoff
                                or r1 == 2**32 - 1
                            ):
                                continue
                            weight = round(log2(p))
                            for root in {r1, r2}:
                                start = (root + (blocks - block) * 32768) % p
                                for offset in range(start, 32768, p):
                                    expected[offset] = (
                                        expected[offset] - weight
                                    ) % 256
                        output = ffi.new("uint8_t[32768]")
                        medium, large = (
                            ffi.new("uint32_t *"),
                            ffi.new("uint32_t *"),
                        )
                        mode = lib.nqs_debug_sieve_counts(
                            owner.context,
                            7,
                            gray,
                            block,
                            output,
                            32768,
                            medium,
                            large,
                        )
                        self.assertEqual(mode, 2 if global_available else 1)
                        self.assertEqual(large[0] > 0, self.global_mode(owner))
                        self.assertEqual(bytes(ffi.buffer(output)), expected)

                    if self.global_mode(owner):
                        offsets = (131071, 131072, width - 2, width - 1)
                        self.report_resieve_oracle(
                            owner,
                            gray,
                            coefficients,
                            entries,
                            offsets,
                            wide=True,
                        )
                        upper_recovered += 1

                for index, (p, _, _) in enumerate(entries):
                    if p >= 32768:
                        break
                    inverse = ((1 << 32) + p - 1) // p
                    boundary = ((width - 1) // p) * p - 1
                    for offset in (131071, 131072, width - 1, boundary):
                        if not 0 <= offset < width:
                            continue
                        actual = lib.nqs_debug_mod32_wide(
                            owner.context, index, offset
                        )
                        if owner.manifest["wide_direct"]:
                            self.assertEqual(actual, offset % p)
                            repaired += ((offset * inverse) >> 32) * p > offset
                        else:
                            self.assertEqual(actual, 2**32 - 1)
        self.assertEqual(upper_recovered > 0, global_available)
        self.assertEqual(repaired > 0, bool(owner.manifest["wide_direct"]))

    def test_larger_native_execution_gmp_fallback_and_interruption(self):
        import json

        path = Path(__file__).resolve().parents[1] / (
            "benchmarks/inputs/corpora/native_siqs_90_training.json"
        )
        value = json.loads(path.read_text())["fixtures"][0]["n"]
        for force_gmp in (0, 1):
            for interrupted in (False, True):
                with self.owner(
                    n=value, threads=1, max_polynomials=128, row_excess=4096
                ) as owner:
                    ffi, lib = owner.ffi, owner.lib
                    self.assertEqual(owner.config.blocks, 3)
                    self.assertTrue(
                        lib.nqs_debug_audit_recovery(owner.context, 1)
                    )
                    observing = bool(
                        lib.nqs_debug_word_mode(owner.context, force_gmp)
                    )
                    self.assertEqual(observing, owner.manifest["word_roots"])
                    eligible = self.global_mode(owner)
                    stopped = (
                        interrupted
                        and eligible
                        and owner.manifest["report_resieve"]
                    )
                    if stopped:
                        self.assertTrue(
                            lib.nqs_debug_stop_resieve(owner.context, 1)
                        )
                    result = owner.run()
                    self.assertEqual(
                        result.status, "cancelled" if stopped else "exhausted"
                    )
                    self.assertEqual(result.stats["verification_failures"], 0)
                    self.assertEqual(
                        result.stats["positions"],
                        result.stats["blocks"] * 32768,
                    )
                    if eligible:
                        self.assertEqual(result.stats["blocks"] % 6, 0)
                    if not stopped:
                        self.assertEqual(result.stats["polynomials"], 128)
                        self.assertGreater(result.stats["relations"], 0)
                        self.assert_relations(owner, result)
                    else:
                        self.assertEqual(result.stats["relations"], 0)
                    modes = ffi.new("uint64_t[2]")
                    self.assertTrue(
                        lib.nqs_debug_word_counts(owner.context, modes, 2)
                    )
                    if observing:
                        wide = owner.manifest.get("wide_word_roots", False)
                        if wide and not force_gmp:
                            self.assertGreater(modes[0], 0)
                            self.assertEqual(modes[1], 0)
                        else:
                            self.assertEqual(modes[0], 0)
                            self.assertGreater(modes[1], 0)
                    if eligible:
                        flow = ffi.new("uint64_t[4]")
                        self.assertTrue(
                            lib.nqs_debug_flow_counts(owner.context, flow, 4)
                        )
                        self.assertGreater(flow[0], 0)
                        self.assertGreater(flow[1], 0)
                owner.close()

    def assert_complete_base(self, owner):
        from v2.common.prime_sieve import prime_sieve

        actual = [
            owner.lib.nqs_prime(owner.context, index)
            for index in range(owner.config.factor_base_size)
        ]
        target = owner.n * owner.snapshot()["multiplier"]
        expected = [
            prime
            for prime in prime_sieve(actual[-1] + 1)
            if prime == 2
            or pow(target % prime, (prime - 1) // 2, prime) in (0, 1)
        ]
        self.assertEqual(actual, expected)

    def test_complete_base_and_exhaustive_recovery_audit(self):
        totals = [0] * 4
        cases = (
            (N, 2, 1, 256, 8015, 71, 16),
            (N, 5, 2, 256, 8015, 71, 16),
            (N, 145, 1, 2, 8015, 71, 16),
            (self.small, 1, 1, 256, 512, 1, 1),
            (self.small, 1, 2, 256, 512, 1, 1),
        )
        for (
            n,
            multiplier,
            blocks,
            cutoff,
            size,
            threshold,
            polynomials,
        ) in cases:
            with self.subTest(multiplier=multiplier, blocks=blocks, size=size):
                with self.owner(
                    n=n,
                    threads=1,
                    multiplier=multiplier,
                    blocks=blocks,
                    small_prime_cutoff=cutoff,
                    factor_base_size=size,
                    threshold=threshold,
                    max_polynomials=polynomials,
                    row_excess=4096,
                ) as owner:
                    self.assert_complete_base(owner)
                    ffi, lib = owner.ffi, owner.lib
                    self.assertTrue(
                        lib.nqs_debug_audit_recovery(owner.context, 1)
                    )
                    self.assertFalse(
                        lib.nqs_debug_audit_recovery(owner.context, 2)
                    )
                    counters = ffi.new("uint64_t[4]", [123] * 4)
                    self.assertFalse(
                        lib.nqs_debug_recovery_counts(
                            owner.context, counters, 3
                        )
                    )
                    self.assertEqual(list(counters), [123] * 4)

                    result = owner.run()
                    self.assertIn(result.status, ("exhausted", "factored"))
                    self.assertEqual(result.stats["polynomials"], polynomials)
                    self.assertEqual(
                        result.stats["blocks"], 2 * blocks * polynomials
                    )
                    self.assertEqual(result.stats["verification_failures"], 0)
                    self.assertTrue(
                        lib.nqs_debug_recovery_counts(
                            owner.context, counters, 4
                        )
                    )
                    credit = ffi.new("uint64_t[3]")
                    self.assertTrue(
                        lib.nqs_debug_credit_counts(owner.context, credit, 3)
                    )
                    self.assertEqual(
                        counters[0] + credit[1], result.stats["reports"]
                    )
                    if not owner.manifest["small_credit"]:
                        self.assertEqual(list(credit), [0, 0, 0])
                    self.assertGreater(counters[0], 0)
                    if threshold == 1:
                        self.assertGreater(counters[0], 16384)
                    self.assertFalse(
                        lib.nqs_debug_audit_recovery(owner.context, 0)
                    )
                    flow = ffi.new("uint64_t[4]")
                    self.assertTrue(
                        lib.nqs_debug_flow_counts(owner.context, flow, 4)
                    )
                    if self.global_mode(owner):
                        self.assertEqual(flow[0], polynomials)
                        self.assertEqual(flow[3], 0)
                        self.assertEqual(
                            2 * blocks * flow[1] + flow[2],
                            2 * blocks * polynomials,
                        )
                        if threshold == 1:
                            self.assertEqual(flow[1], 0)
                            self.assertEqual(flow[2], 2)
                        else:
                            self.assertGreater(flow[1], 0)
                    else:
                        self.assertEqual(
                            list(flow), [0, 0, 0, 2 * blocks * polynomials]
                        )
                    self.assert_relations(owner, result)
                    totals = [
                        left + int(right)
                        for left, right in zip(totals, counters)
                    ]
        self.assertTrue(all(totals), totals)

    def test_sparse_and_dense_reuse_within_one_polynomial_family(self):
        expected_reports = (
            71,
            65,
            63,
            68,
            84,
            74,
            89,
            75,
            84,
            66,
            68,
            96,
            78,
            57,
            76,
            72,
        )
        with self.owner(
            n=N,
            threads=1,
            multiplier=2,
            threshold=58,
            factor_base_size=8015,
            max_polynomials=16,
            row_excess=4096,
        ) as owner:
            ffi, lib = owner.ffi, owner.lib
            self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
            oracle_reports = []
            for gray in range(16):
                _, _, scores = self.expected_scores(owner, 0, gray)
                oracle_reports.append(
                    sum(bool(score & 128) for score in scores)
                )
            if not owner.manifest.get("a_pool_size"):
                self.assertEqual(tuple(oracle_reports), expected_reports)
            expected_reports = oracle_reports
            sparse = sum(count <= 64 for count in expected_reports)
            self.assertTrue(0 < sparse < 16)
            result = owner.run()
            self.assertIn(result.status, ("exhausted", "factored"))
            self.assertEqual(result.stats["polynomials"], 16)
            self.assertEqual(result.stats["blocks"], 32)
            self.assertEqual(result.stats["reports"], sum(expected_reports))
            self.assertEqual(result.stats["verification_failures"], 0)
            counters = ffi.new("uint64_t[4]")
            self.assertTrue(
                lib.nqs_debug_recovery_counts(owner.context, counters, 4)
            )
            credit = ffi.new("uint64_t[3]")
            self.assertTrue(
                lib.nqs_debug_credit_counts(owner.context, credit, 3)
            )
            self.assertEqual(counters[0] + credit[1], sum(expected_reports))
            self.assertTrue(
                lib.nqs_debug_flow_counts(owner.context, counters, 4)
            )
            self.assertEqual(
                list(counters), [16, sparse, 2 * (16 - sparse), 0]
            )
            resieve = ffi.new("uint64_t[2]")
            self.assertTrue(
                lib.nqs_debug_resieve_counts(owner.context, resieve, 2)
            )
            self.assertEqual(
                sum(resieve) > 0, owner.manifest["report_resieve"]
            )
            root_counts = ffi.new("uint64_t[2]")
            self.assertTrue(
                lib.nqs_debug_root_counts(owner.context, root_counts, 2)
            )
            self.assertGreater(sum(root_counts), 0)
            self.assertEqual(root_counts[0] > 0, owner.manifest["neon"])
            self.assert_relations(owner, result)

    def test_worker_gray_trajectory_matches_independent_family_and_roots(self):
        from math import prod

        for multiplier in (2, 5, 145):
            for blocks in (1, 2):
                with self.owner(
                    threads=1,
                    multiplier=multiplier,
                    blocks=blocks,
                    factor_base_size=4096,
                ) as owner:
                    ffi, lib = owner.ffi, owner.lib
                    count = owner.config.factor_base_size
                    primes = [
                        int(lib.nqs_prime(owner.context, i))
                        for i in range(count)
                    ]
                    large_count = sum(prime >= 32768 for prime in primes)
                    self.assertGreater(large_count, 0)
                    roots = ffi.new("uint32_t[]", 2 * count)
                    stored_roots = ffi.new("uint32_t[]", 2 * count)
                    relative = ffi.new("uint8_t[]", count)
                    indices = ffi.new("uint32_t[20]")
                    factors = ffi.new("uint32_t *")
                    counts = ffi.new("uint64_t[2]")
                    strings = [ffi.new("char[192]") for _ in range(3)]

                    def polynomial(gray):
                        self.assertTrue(
                            lib.nqs_debug_worker_polynomial(
                                owner.context,
                                7,
                                gray,
                                *strings,
                                192,
                                roots,
                                2 * count,
                                indices,
                                20,
                                factors,
                                counts,
                                2,
                            )
                        )
                        return tuple(
                            int(ffi.string(value)) for value in strings
                        )

                    a, _, _ = polynomial(0)
                    selected = [primes[indices[j]] for j in range(factors[0])]
                    self.assertEqual(len(set(selected)), factors[0])
                    self.assertEqual(prod(selected), a)
                    self.assertTrue(all(p < 32768 for p in selected))
                    kn = multiplier * self.small
                    square_roots = {
                        p: modular_square_roots(kn, p)
                        for p in primes
                        if p != 2
                    }
                    terms = []
                    for p in selected:
                        quotient = a // p
                        gamma = square_roots[p][0] * pow(quotient, -1, p) % p
                        gamma = min(gamma, p - gamma)
                        terms.append(2 * gamma * quotient)
                    q2 = kn % 8 == 1
                    initial_b = sum(terms) // 2
                    if q2 and initial_b % 2 == 0:
                        initial_b += a
                    inverses = {
                        p: pow((2 if q2 else 1) * a, -1, p)
                        for p in primes
                        if p != 2 and a % p
                    }

                    for gray in range(2 ** (factors[0] - 1)):
                        current_a, b, c = polynomial(gray)
                        gray_bits = gray ^ (gray >> 1)
                        expected_b = initial_b - sum(
                            term
                            for j, term in enumerate(terms)
                            if gray_bits & (1 << j)
                        )
                        self.assertEqual(current_a, a)
                        self.assertEqual(b, expected_b)
                        self.assertEqual(b * b - kn, (4 if q2 else 1) * a * c)
                        expected_roots = {}
                        for i, p in enumerate(primes):
                            actual = {int(roots[2 * i]), int(roots[2 * i + 1])}
                            if p == 2 or a % p == 0:
                                expected = {2**32 - 1}
                            else:
                                expected = {
                                    (root - b) * inverses[p] % p
                                    for root in square_roots[p]
                                }
                            expected_roots[p] = expected
                            self.assertEqual(
                                actual,
                                expected,
                                (multiplier, blocks, gray, p),
                            )

                        for canonical in (0, 1):
                            self.assertEqual(
                                lib.nqs_debug_worker_coordinates(
                                    owner.context,
                                    7,
                                    gray,
                                    canonical,
                                    stored_roots,
                                    2 * count,
                                    relative,
                                    count,
                                ),
                                1,
                            )
                            for i, p in enumerate(primes):
                                self.assertIn(relative[i], (0, 1))
                                expected = expected_roots[p]
                                if relative[i]:
                                    self.assertFalse(canonical)
                                    self.assertGreaterEqual(p, 32768)
                                    self.assertNotIn(2**32 - 1, expected)
                                    expected = {
                                        (root + blocks * 32768) % p
                                        for root in expected
                                    }
                                self.assertEqual(
                                    {
                                        int(stored_roots[2 * i]),
                                        int(stored_roots[2 * i + 1]),
                                    },
                                    expected,
                                    (multiplier, blocks, gray, p, canonical),
                                )
                            self.assertEqual(
                                any(relative),
                                not canonical
                                and owner.manifest["neon"]
                                and self.global_mode(owner),
                            )
                        if self.global_mode(owner):
                            self.assertEqual(
                                4 * counts[0] + counts[1], gray * large_count
                            )
                            self.assertEqual(
                                counts[0] > 0,
                                bool(gray and owner.manifest["neon"]),
                            )
                        else:
                            self.assertEqual(list(counts), [0, 0])
                    before = bytes(ffi.buffer(stored_roots))
                    for root_count, mask, mask_count, canonical in (
                        (2 * count - 1, relative, count, 0),
                        (2 * count, relative, count - 1, 0),
                        (2 * count, relative, count, 2),
                        (
                            2 * count,
                            ffi.cast("uint8_t *", stored_roots),
                            count,
                            0,
                        ),
                    ):
                        self.assertEqual(
                            lib.nqs_debug_worker_coordinates(
                                owner.context,
                                7,
                                0,
                                canonical,
                                stored_roots,
                                root_count,
                                mask,
                                mask_count,
                            ),
                            0,
                        )
                        self.assertEqual(
                            bytes(ffi.buffer(stored_roots)), before
                        )
                    self.assertEqual(owner.snapshot()["polynomials"], 0)

    def test_certificate_and_generic_primality_above_the_square_bound(self):
        from v2.common.prime_sieve import prime_sieve

        with self.owner(
            n=(2**61 - 1) ** 2,
            threads=1,
            multiplier=1,
            factor_base_size=128,
            large_prime_multiplier=1000,
        ) as owner:
            self.assert_complete_base(owner)
            ffi, lib = owner.ffi, owner.lib
            largest = owner.snapshot()["pmax"]
            small = next(
                prime for prime in prime_sieve(2 * largest) if prime > largest
            )
            square_bound = largest**2
            limit = largest * owner.config.large_prime_multiplier
            self.assertLess(square_bound, 524287)
            self.assertLessEqual(524287, limit)
            self.assertTrue(square_bound < small**2 <= limit)
            self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))

            self.assertEqual(
                lib.nqs_debug_certified_prime(owner.context, small), 1
            )
            self.assertEqual(
                lib.nqs_debug_certified_prime(owner.context, 524287), 1
            )
            self.assertEqual(
                lib.nqs_debug_certified_prime(owner.context, small**2), 0
            )
            for invalid in (0, 1, largest, square_bound, 2 * small):
                self.assertEqual(
                    lib.nqs_debug_certified_prime(owner.context, invalid), -1
                )
            self.assertEqual(
                lib.nqs_debug_certified_prime(ffi.NULL, small), -1
            )
            counters = ffi.new("uint64_t[4]")
            self.assertTrue(
                lib.nqs_debug_recovery_counts(owner.context, counters, 4)
            )
            self.assertEqual(list(counters), [0, 1, 0, 2])
            owner.cancel()
            self.assertEqual(
                lib.nqs_debug_certified_prime(owner.context, small), -1
            )
            self.assertFalse(lib.nqs_debug_audit_recovery(owner.context, 0))

    def test_small_inverse_membership_masks_boundaries_and_refusals(self):
        from random import Random

        random = Random(104729)
        with self.owner() as owner:
            ffi, lib = owner.ffi, owner.lib
            enabled = owner.manifest.get("small_inverse", False)
            fixtures = []
            for mask in range(16):
                fixtures.append(
                    (
                        [3, 5, 7, 11],
                        [0 if mask & (1 << lane) else 1 for lane in range(4)],
                        [0 if mask & (1 << lane) else 2 for lane in range(4)],
                        [0] * 4,
                        0,
                    )
                )
            for offset in (0, 1, 65535, 131071, 196607, 262143, 524287):
                for _ in range(64):
                    primes = [random.randrange(3, 1024, 2) for _ in range(4)]
                    first = [random.randrange(p) for p in primes]
                    second = [random.randrange(p) for p in primes]
                    shifts = [random.randrange(p) for p in primes]
                    fixtures.append((primes, first, second, shifts, offset))
            fixtures.append(
                (
                    [3, 5, 7, 1021],
                    [2**32 - 1, 1, 2**32 - 1, 1020],
                    [0, 2**32 - 1, 2**32 - 1, 1020],
                    [2, 4, 6, 1020],
                    0,
                )
            )
            for primes, first, second, shifts, offset in fixtures:
                mask = sum(
                    (1 << lane)
                    for lane, (p, a, b, shift) in enumerate(
                        zip(primes, first, second, shifts)
                    )
                    if a == 2**32 - 1
                    or b == 2**32 - 1
                    or (offset - a - shift) % p == 0
                    or (offset - b - shift) % p == 0
                )
                inputs = [
                    ffi.new("uint32_t[]", values)
                    for values in (primes, first, second, shifts)
                ]
                self.assertEqual(
                    lib.nqs_debug_small_inverse(*inputs, offset),
                    1 + mask if enabled else 0,
                )
                self.assertEqual(
                    [list(array) for array in inputs],
                    [primes, first, second, shifts],
                )

            for defect in ("prime", "even", "first", "shift", "offset"):
                values = [[3, 5, 7, 11], [0] * 4, [1] * 4, [0] * 4]
                if defect in ("prime", "even"):
                    values[0][0] = 1025 if defect == "prime" else 4
                if defect == "first":
                    values[1][0] = 3
                if defect == "shift":
                    values[3][0] = 3
                inputs = [ffi.new("uint32_t[]", x) for x in values]
                self.assertEqual(
                    lib.nqs_debug_small_inverse(
                        *inputs, 524288 if defect == "offset" else 0
                    ),
                    0,
                )
                self.assertEqual([list(x) for x in inputs], values)

    def test_report_inverse_membership_boundaries_and_refusals(self):
        from random import Random

        random = Random(104729)
        none = 2**32 - 1
        with self.owner() as owner:
            ffi, lib = owner.ffi, owner.lib
            enabled = owner.manifest.get("report_inverse", False)
            fixtures = []
            for mask in range(16):
                fixtures.append(
                    (
                        [3, 257, 8191, 32767],
                        [0 if mask & (1 << lane) else 1 for lane in range(4)],
                        [0 if mask & (1 << lane) else 2 for lane in range(4)],
                        [0] * 4,
                        0,
                    )
                )
            for offset in (0, 1, 32767, 65535, 131071, 262143, 524287):
                for _ in range(96):
                    primes = [random.randrange(3, 32768, 2) for _ in range(4)]
                    shifts = [random.randrange(p) for p in primes]
                    first = [random.randrange(p) for p in primes]
                    second = [random.randrange(p) for p in primes]
                    for lane in range(4):
                        if random.randrange(2):
                            first[lane] = (offset - shifts[lane]) % primes[
                                lane
                            ]
                        if random.randrange(8) == 0:
                            first[lane] = none
                        if random.randrange(8) == 0:
                            second[lane] = none
                    fixtures.append((primes, first, second, shifts, offset))
            fixtures.append(
                (
                    [3, 5, 7, 32767],
                    [none, 4, none, 32766],
                    [0, none, none, 32766],
                    [2, 4, 6, 32766],
                    0,
                )
            )
            for primes, first, second, shifts, offset in fixtures:
                mask = sum(
                    1 << lane
                    for lane, (p, a, b, shift) in enumerate(
                        zip(primes, first, second, shifts)
                    )
                    if (a != none and (offset - shift - a) % p == 0)
                    or (b != none and (offset - shift - b) % p == 0)
                )
                values = [primes, first, second, shifts]
                inputs = [ffi.new("uint32_t[]", value) for value in values]
                self.assertEqual(
                    lib.nqs_debug_report_inverse(*inputs, offset),
                    1 + mask if enabled else 0,
                )
                self.assertEqual([list(value) for value in inputs], values)

            for defect in (
                "prime",
                "two",
                "even",
                "first",
                "second",
                "shift",
                "offset",
            ):
                values = [[3, 5, 7, 11], [0] * 4, [1] * 4, [0] * 4]
                if defect in ("prime", "two", "even"):
                    values[0][0] = {"prime": 32769, "two": 2, "even": 4}[
                        defect
                    ]
                if defect in ("first", "second", "shift"):
                    values[{"first": 1, "second": 2, "shift": 3}[defect]][
                        0
                    ] = 3
                inputs = [ffi.new("uint32_t[]", value) for value in values]
                self.assertEqual(
                    lib.nqs_debug_report_inverse(
                        *inputs, 524288 if defect == "offset" else 0
                    ),
                    0,
                )
                self.assertEqual([list(value) for value in inputs], values)
            for index in range(4):
                inputs = [
                    ffi.new("uint32_t[]", value)
                    for value in [[3, 5, 7, 11], [0] * 4, [1] * 4, [0] * 4]
                ]
                inputs[index] = ffi.NULL
                self.assertEqual(lib.nqs_debug_report_inverse(*inputs, 0), 0)

    def test_quad_report_masks_all_patterns_and_boundaries(self):
        from random import Random

        none = 2**32 - 1
        with self.owner() as owner:
            ffi, lib = owner.ffi, owner.lib
            enabled = owner.manifest.get("quad_report_queries", False)

            def check(values):
                primes, first, second, shifts, offsets = values
                expected = sum(
                    1 << (4 * query + lane)
                    for query, offset in enumerate(offsets)
                    for lane, (p, a, b, shift) in enumerate(
                        zip(primes, first, second, shifts)
                    )
                    if (a != none and (offset - shift - a) % p == 0)
                    or (b != none and (offset - shift - b) % p == 0)
                )
                inputs = [ffi.new("uint32_t[]", value) for value in values]
                self.assertEqual(
                    lib.nqs_debug_quad_report_masks(*inputs),
                    1 + expected if enabled else 0,
                )
                self.assertEqual([list(x) for x in inputs], values)

            # CRT supplies an independent offset for every four-prime mask.
            # Combining four offsets exercises every packed16-bit result.
            primes = [3, 5, 7, 11]
            modulus = prod(primes)
            offsets = []
            for mask in range(16):
                offsets.append(
                    sum(
                        (0 if mask & (1 << lane) else 1)
                        * (modulus // p)
                        * pow(modulus // p, -1, p)
                        for lane, p in enumerate(primes)
                    )
                    % modulus
                )
            patterns = range(65536) if enabled else (0, 65535, 43690)
            for pattern in patterns:
                check(
                    [
                        primes,
                        [0] * 4,
                        [none] * 4,
                        [0] * 4,
                        [offsets[(pattern >> (4 * j)) & 15] for j in range(4)],
                    ]
                )

            random = Random(1378)
            for _ in range(128):
                primes = [random.randrange(3, 32768, 2) for _ in range(4)]
                first = [random.randrange(p) for p in primes]
                second = [random.randrange(p) for p in primes]
                shifts = [random.randrange(p) for p in primes]
                offsets = [random.randrange(524288) for _ in range(4)]
                for lane in range(4):
                    first[lane] = (offsets[lane] - shifts[lane]) % primes[lane]
                    if random.randrange(4) == 0:
                        first[lane] = none
                    if random.randrange(4) == 0:
                        second[lane] = none
                check([primes, first, second, shifts, offsets])
            for offset in (0, 1, 32767, 65535, 131071, 262143, 524287):
                check(
                    [
                        [3, 257, 8191, 32767],
                        [none, 256, 0, 32766],
                        [0, none, 8190, 32766],
                        [2, 256, 8190, 32766],
                        [offset] * 4,
                    ]
                )

            for index, value in (
                (0, 0),
                (0, 2),
                (0, 4),
                (0, 32769),
                (1, 3),
                (2, 3),
                (3, 3),
                (4, 524288),
            ):
                values = [[3, 5, 7, 11], [0] * 4, [1] * 4, [0] * 4, [0] * 4]
                values[index][0] = value
                inputs = [ffi.new("uint32_t[]", row) for row in values]
                self.assertEqual(lib.nqs_debug_quad_report_masks(*inputs), 0)
                self.assertEqual([list(x) for x in inputs], values)
            for index in range(5):
                inputs = [ffi.new("uint32_t[4]") for _ in range(5)]
                inputs[index] = ffi.NULL
                self.assertEqual(lib.nqs_debug_quad_report_masks(*inputs), 0)

    def test_medium_gray_family18_exceptional_group_anchors(self):
        # This family's exceptional p|A lane caught a wrong aligned lookup:
        # medium groups start at trial, which need not be divisible by eight.
        none = 2**32 - 1
        for cutoff in (2, 1024):
            with self.owner(
                N, threads=1, multiplier=2, small_prime_cutoff=cutoff
            ) as owner:
                ffi, lib = owner.ffi, owner.lib
                count = owner.config.factor_base_size
                primes = [
                    int(lib.nqs_prime(owner.context, i)) for i in range(count)
                ]
                roots = ffi.new("uint32_t[]", 2 * count)
                indices = ffi.new("uint32_t[20]")
                factors = ffi.new("uint32_t *")
                counts = ffi.new("uint64_t[2]")
                strings = [ffi.new("char[192]") for _ in range(3)]

                def polynomial(gray):
                    self.assertTrue(
                        lib.nqs_debug_worker_polynomial(
                            owner.context,
                            18,
                            gray,
                            *strings,
                            192,
                            roots,
                            2 * count,
                            indices,
                            20,
                            factors,
                            counts,
                            2,
                        )
                    )
                    return tuple(int(ffi.string(value)) for value in strings)

                a, _, _ = polynomial(0)
                selected = [primes[indices[j]] for j in range(factors[0])]
                self.assertEqual(prod(selected), a)
                kn = 2 * N
                q2 = kn % 8 == 1
                square_roots = {
                    p: modular_square_roots(kn, p) for p in primes if p != 2
                }
                terms = []
                for p in selected:
                    quotient = a // p
                    gamma = square_roots[p][0] * pow(quotient, -1, p) % p
                    terms.append(2 * min(gamma, p - gamma) * quotient)
                initial_b = sum(terms) // 2
                if q2 and initial_b % 2 == 0:
                    initial_b += a
                inverses = {
                    p: pow((2 if q2 else 1) * a, -1, p)
                    for p in primes
                    if p != 2 and a % p
                }
                for gray in range(2 ** (factors[0] - 1)):
                    current_a, b, c = polynomial(gray)
                    gray_bits = gray ^ (gray >> 1)
                    self.assertEqual(current_a, a)
                    self.assertEqual(
                        b,
                        initial_b
                        - sum(
                            term
                            for j, term in enumerate(terms)
                            if gray_bits & (1 << j)
                        ),
                    )
                    self.assertEqual(b * b - kn, (4 if q2 else 1) * a * c)
                    for i, p in enumerate(primes):
                        expected = (
                            {none}
                            if p == 2 or a % p == 0
                            else {
                                (root - b) * inverses[p] % p
                                for root in square_roots[p]
                            }
                        )
                        self.assertEqual(
                            {int(roots[2 * i]), int(roots[2 * i + 1])},
                            expected,
                            (cutoff, gray, p),
                        )
                self.assertEqual(owner.snapshot()["positions"], 0)

    def test_short_cycle_factor_merge_and_refusals(self):
        import random

        maximum = 2**32 - 1
        cases = [
            ([], []),
            ([(0, 2), (31, 7)], []),
            ([], [(2, 3)]),
            ([(0, 2), (31, 7)], [(0, 5), (2, 3)]),
            ([(31, maximum - 1)], [(31, 1)]),
            ([(31, maximum)], [(31, 1)]),
        ]
        generator = random.Random(998)
        for _ in range(256):
            pair = []
            for _ in range(2):
                indices = sorted(
                    generator.sample(range(32), generator.randrange(33))
                )
                pair.append(
                    [
                        (index, generator.randrange(1, 1000))
                        for index in indices
                    ]
                )
            cases.append(tuple(pair))

        with self.owner(threads=1, factor_base_size=512) as owner:
            ffi = owner.ffi
            merge = owner.lib.nqs_debug_short_cycle_merge

            def factors(values):
                return ffi.new("nqs_factor[]", values) if values else ffi.NULL

            for first, second in cases:
                expected = {}
                for index, exponent in first + second:
                    expected[index] = expected.get(index, 0) + exponent
                overflow = any(value > maximum for value in expected.values())
                expected = sorted(expected.items())
                a, b = factors(first), factors(second)

                output = ffi.new("nqs_factor[64]", [(91, 93)] * 64)
                actual = merge(a, len(first), b, len(second), 32, output, 64)
                if overflow:
                    self.assertEqual(actual, -1)
                    self.assertEqual(
                        [(item.index, item.exponent) for item in output],
                        [(91, 93)] * 64,
                    )
                    continue
                self.assertEqual(actual, len(expected))
                self.assertEqual(
                    [
                        (output[i].index, output[i].exponent)
                        for i in range(actual)
                    ],
                    expected,
                )

                if expected:
                    refused = ffi.new("nqs_factor[64]", [(91, 93)] * 64)
                    self.assertEqual(
                        merge(
                            a,
                            len(first),
                            b,
                            len(second),
                            32,
                            refused,
                            len(expected) - 1,
                        ),
                        -1,
                    )
                    self.assertTrue(
                        all(
                            (item.index, item.exponent) == (91, 93)
                            for item in refused
                        )
                    )

            invalid = (
                ([(32, 1)], [], 32),
                ([(0, 0)], [], 32),
                ([(1, 2), (0, 3)], [], 32),
                ([(1, 2), (1, 3)], [], 32),
                ([], [], 0),
                ([], [], 60001),
            )
            for first, second, base in invalid:
                output = ffi.new("nqs_factor[4]", [(91, 93)] * 4)
                self.assertEqual(
                    merge(
                        factors(first),
                        len(first),
                        factors(second),
                        len(second),
                        base,
                        output,
                        4,
                    ),
                    -1,
                )
                self.assertTrue(
                    all(
                        (item.index, item.exponent) == (91, 93)
                        for item in output
                    )
                )

            output = ffi.new("nqs_factor[4]")
            self.assertEqual(
                merge(ffi.NULL, 1, ffi.NULL, 0, 32, output, 4), -1
            )
            self.assertEqual(
                merge(ffi.NULL, 0, ffi.NULL, 1, 32, output, 4), -1
            )
            self.assertEqual(
                merge(ffi.NULL, 0, ffi.NULL, 0, 32, ffi.NULL, 4), -1
            )

    def test_native_factor_and_independent_relation_verification(self):
        for threads in (1, 4):
            with (
                self.subTest(threads=threads),
                self.owner(threads=threads) as owner,
            ):
                result = owner.run()
                self.assertEqual(result.status, "factored")
                self.assertEqual(
                    result.factors[0] * result.factors[1], self.small
                )
                self.assertEqual(result.stats["verification_failures"], 0)
                self.assertGreater(result.stats["polynomials"], 0)
                self.assertGreater(result.stats["slp"], 0)
                self.assertEqual(
                    result.stats["positions"], result.stats["blocks"] * 32768
                )
                self.assert_relations(owner, result)
                matrix_counts = owner.ffi.new("uint64_t[3]")
                self.assertTrue(
                    owner.lib.nqs_debug_matrix_counts(
                        owner.context, matrix_counts, 3
                    )
                )
                selected = owner.manifest.get("cached_matrix", False)
                self.assertEqual(bool(matrix_counts[0]), selected)
                if owner.manifest.get("matrix_d1"):
                    lanczos = owner.ffi.new("nqs_lanczos_stats *")
                    self.assertTrue(
                        owner.lib.nqs_debug_lanczos_stats(
                            owner.context, lanczos
                        )
                    )
                    self.assertGreater(lanczos.runs, 0)
                    self.assertGreater(lanczos.proof[5], 0)
                    if threads == 1:
                        self.assertEqual(lanczos.fallbacks, 0)
                    else:
                        # Scheduling changes the collected matrix. Finite
                        # seeded exhaustion or only trivial congruences may
                        # use the retained exact solver, as documented.
                        self.assertIn(lanczos.fallbacks, (0, 1))
                        self.assertIn(lanczos.status, (1, 2))
                        if lanczos.fallbacks and selected:
                            self.assertGreater(matrix_counts[1], 0)
                    if not lanczos.fallbacks or lanczos.status == 1:
                        self.assertGreater(lanczos.proof[7], 0)
                        self.assertGreater(lanczos.checked, 0)
                elif selected:
                    self.assertGreater(matrix_counts[1], 0)
                    self.assertGreater(matrix_counts[2], 0)
                else:
                    self.assertEqual(list(matrix_counts), [0, 0, 0])
                with self.assertRaises(RuntimeError):
                    owner.run()
            owner.close()
            with self.assertRaises(RuntimeError):
                owner.snapshot()

    def test_deterministic_mid_polynomial_stop_and_dense_output(self):
        with self.owner(threads=1, blocks=2) as owner:
            self.assertTrue(
                owner.lib.nqs_debug_stop_after_blocks(owner.context, 1)
            )
            result = owner.run()
            self.assertEqual(result.status, "cancelled")
            self.assertEqual(result.stats["blocks"], 1)
            self.assertEqual(result.stats["positions"], 32768)
            self.assertEqual(result.factors, ())
        self.dense_oracle(1)

    def test_dense_negative_block_coordinates(self):
        self.dense_oracle(2)

    def test_compressed_masks_and_store_capacity(self):
        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            words = (0xFFFFFFFF, 0x12345678, 0x80000001, 0)
            input_words = ffi.new("uint32_t[4]", words)
            marker = 0xA5A5A5A5
            for mask in range(16):
                expected = [words[i] for i in range(4) if mask & (1 << i)]
                for capacity in range(5):
                    with self.subTest(mask=mask, capacity=capacity):
                        output = ffi.new("uint32_t[8]", [marker] * 8)
                        count = ffi.new("uint32_t *")
                        accepted = lib.nqs_debug_compression(
                            mask, input_words, output, capacity, count
                        )
                        if len(expected) > capacity:
                            self.assertFalse(accepted)
                            self.assertEqual(list(output), [marker] * 8)
                            self.assertEqual(count[0], 0)
                        else:
                            self.assertTrue(accepted)
                            self.assertEqual(count[0], len(expected))
                            self.assertEqual(
                                list(output)[: count[0]], expected
                            )
                            self.assertEqual(list(output)[4:], [marker] * 4)
            self.assertFalse(
                lib.nqs_debug_compression(16, input_words, output, 4, count)
            )

    def test_paired_marker_matches_every_byte(self):
        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            initial = bytes(range(256)) * 128
            primes = (
                2,
                3,
                251,
                257,
                8191,
                8209,
                10909,
                10939,
                16381,
                16411,
                32749,
            )
            for p in primes:
                roots = (
                    (0, p - 1),
                    (p - 1, 0),
                    (p // 2, p // 2),
                    (p - 2, p - 1),
                )
                for first, second in roots:
                    with self.subTest(p=p, first=first, second=second):
                        expected = bytearray(initial)
                        for root in {first, second}:
                            for offset in range(root, 32768, p):
                                expected[offset] = (
                                    expected[offset] - 31
                                ) % 256
                        tile = ffi.new("uint8_t[32768]", initial)
                        self.assertTrue(
                            lib.nqs_debug_mark_pair(tile, p, first, second, 31)
                        )
                        self.assertEqual(
                            bytes(ffi.buffer(tile, 32768)), expected
                        )
            for prime, first, second, weight in (
                (1, 0, 0, 1),
                (32768, 0, 0, 1),
                (257, 257, 0, 1),
                (257, 0, 257, 1),
                (257, 0, 1, 256),
            ):
                self.assertFalse(
                    lib.nqs_debug_mark_pair(tile, prime, first, second, weight)
                )
            self.assertFalse(lib.nqs_debug_mark_pair(ffi.NULL, 2, 0, 1, 1))

    def test_split_progressions_and_private_sink_guards(self):
        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            initial = bytes((i * 37 + 19) % 256 for i in range(32768))
            marker = 0xA5
            fixtures = (
                (2,) * 8,
                (3, 5, 7, 11, 13, 17, 19, 23),
                (251, 257, 263, 269, 271, 277, 281, 283),
                (8191,) * 8,
                (8192, 8193, 8194, 8195, 8196, 8197, 8198, 8199),
                (16381,) * 8,
                (32749,) * 8,
                (32767,) * 8,
                (2, 3, 5, 8191, 8192, 16381, 32749, 32767),
                (2, 3, 5, 257, 4093, 8101, 8179, 8191),
            )
            for primes in fixtures:
                kernel = (
                    lib.nqs_debug_small_split
                    if max(primes) < 8192
                    else lib.nqs_debug_medium_split
                )
                for reverse in (False, True):
                    first = [
                        p - 1 if reverse else lane % p
                        for lane, p in enumerate(primes)
                    ]
                    second = [
                        0 if reverse else (a + 1) % p
                        for p, a in zip(primes, first)
                    ]
                    for weight in (0, 1, 31, 255):
                        expected = bytearray(initial)
                        for p, a, b in zip(primes, first, second):
                            for root in (a, b):
                                for offset in range(root, 32768, p):
                                    expected[offset] = (
                                        expected[offset] - weight
                                    ) % 256
                        tile = ffi.new("uint8_t[32770]")
                        ffi.buffer(tile)[:] = (
                            bytes([marker]) + initial + bytes([marker])
                        )
                        sink = ffi.new("uint8_t[160]", [marker] * 160)
                        arrays = [
                            ffi.new("uint32_t[]", values)
                            for values in (primes, first, second)
                        ]
                        mode = kernel(
                            tile + 1,
                            32768,
                            sink + 16,
                            128,
                            *arrays,
                            weight,
                        )
                        self.assertEqual(
                            mode, 2 if owner.manifest["neon"] else 1
                        )
                        self.assertEqual(
                            bytes(ffi.buffer(tile + 1, 32768)), expected
                        )
                        self.assertEqual(
                            (tile[0], tile[32769]), (marker, marker)
                        )
                        self.assertEqual(list(sink)[:16], [marker] * 16)
                        self.assertEqual(list(sink)[144:], [marker] * 16)
                        for array, values in zip(
                            arrays, (primes, first, second)
                        ):
                            self.assertEqual(list(array), list(values))

            primes, first, second = fixtures[2], [0] * 8, [1] * 8
            for kernel, limit in (
                (lib.nqs_debug_small_split, 8192),
                (lib.nqs_debug_medium_split, 32768),
            ):
                for defect in (
                    "length",
                    "sink_length",
                    "small",
                    "large",
                    "order",
                    "first",
                    "second",
                    "repeated",
                    "weight",
                    "alias",
                ):
                    p, a, b = list(primes), list(first), list(second)
                    length, sink_length, weight = 32768, 128, 31
                    sink_pointer = sink + 16
                    if defect == "length":
                        length -= 1
                    elif defect == "sink_length":
                        sink_length -= 1
                    elif defect == "small":
                        p[0] = 1
                    elif defect == "large":
                        p[-1] = limit
                    elif defect == "order":
                        p[0], p[-1] = p[-1], p[0]
                    elif defect == "first":
                        a[0] = p[0]
                    elif defect == "second":
                        b[0] = p[0]
                    elif defect == "repeated":
                        b[0] = a[0]
                    elif defect == "weight":
                        weight = 256
                    else:
                        sink_pointer = tile + 33
                    before = bytes(ffi.buffer(tile)), bytes(ffi.buffer(sink))
                    self.assertFalse(
                        kernel(
                            tile + 1,
                            length,
                            sink_pointer,
                            sink_length,
                            ffi.new("uint32_t[]", p),
                            ffi.new("uint32_t[]", a),
                            ffi.new("uint32_t[]", b),
                            weight,
                        ),
                        defect,
                    )
                    self.assertEqual(
                        (bytes(ffi.buffer(tile)), bytes(ffi.buffer(sink))),
                        before,
                    )

    def test_registered_split_groups_on_every_fixture_polynomial(self):
        seen = seen_medium = 0
        for multiplier, cutoff in ((2, 256), (5, 256), (145, 2)):
            with self.owner(
                threads=1,
                multiplier=multiplier,
                small_prime_cutoff=cutoff,
                factor_base_size=1024,
            ) as owner:
                (a, _, _), entries = owner.debug_polynomial(7, 0)
                factor_count = sum(a % p == 0 for p, _, _ in entries)
                ffi, lib = owner.ffi, owner.lib
                for gray in range(2 ** (factor_count - 1)):
                    _, entries = owner.debug_polynomial(7, gray)
                    small = sum(p < cutoff for p, _, _ in entries)
                    trial = sum(p < 8192 for p, _, _ in entries)
                    medium = sum(p < 32768 for p, _, _ in entries)

                    def eligible_groups(first, end):
                        total = 0
                        for i in range(first, end - 7, 8):
                            group = entries[i : i + 8]
                            valid = all(
                                r1 != 2**32 - 1
                                and r2 != 2**32 - 1
                                and r1 != r2
                                for _, r1, r2 in group
                            )
                            if (
                                valid
                                and len({round(log2(p)) for p, _, _ in group})
                                == 1
                            ):
                                total += 1
                        return total

                    eligible = eligible_groups((small + 7) // 8 * 8, trial)
                    eligible_medium = eligible_groups(trial, medium)
                    seen += eligible
                    seen_medium += eligible_medium
                    expected_split = 0
                    expected_groups = 0
                    if owner.manifest["neon"]:
                        expected_groups = sum(
                            not any(
                                r1 != 2**32 - 1 and r1 == r2
                                for _, r1, r2 in entries[i : i + 8]
                            )
                            for i in range(trial, medium - 7, 8)
                        )
                        if owner.manifest["small_split_sink"]:
                            expected_groups += eligible
                            expected_split += eligible
                        if owner.manifest["medium_split_sink"]:
                            expected_split += eligible_medium
                    for block in (0, 1):
                        expected = bytearray([owner.config.threshold]) * 32768
                        for p, r1, r2 in entries:
                            if p < cutoff or r1 == 2**32 - 1:
                                continue
                            weight = round(log2(p))
                            for root in {r1, r2}:
                                for offset in range(
                                    (root + (1 - block) * 32768) % p, 32768, p
                                ):
                                    expected[offset] = (
                                        expected[offset] - weight
                                    ) % 256
                        scores = ffi.new("uint8_t[32768]")
                        groups = ffi.new("uint32_t *")
                        large = ffi.new("uint32_t *")
                        split = ffi.new("uint32_t *")
                        self.assertTrue(
                            lib.nqs_debug_sieve_split_counts(
                                owner.context,
                                7,
                                gray,
                                block,
                                scores,
                                32768,
                                groups,
                                large,
                                split,
                            )
                        )
                        self.assertEqual(groups[0], expected_groups)
                        self.assertEqual(split[0], expected_split)
                        self.assertEqual(bytes(ffi.buffer(scores)), expected)
                self.assertEqual(owner.snapshot()["positions"], 0)
        self.assertGreater(seen, 0)
        self.assertGreater(seen_medium, 0)

    def test_bounded_global_root_compression_and_guards(self):
        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            marker = 0xFEDCBA98
            for primes in (
                (32771, 32779, 65521, 65537),
                (65537, 65539, 1999993, 2000000),
                (32771,) * 4,
            ):
                for mask in range(16):
                    for boundary in (0, 1, 32767, 65535):
                        positions = [
                            min(boundary, p - 1)
                            if mask & (1 << lane)
                            else 65536
                            for lane, p in enumerate(primes)
                        ]
                        expected = [
                            (17 << 24) | (lane << 16) | (position + step * p)
                            for step in range(2)
                            for lane, (p, position) in enumerate(
                                zip(primes, positions)
                            )
                            if position + step * p < 65536
                        ]
                        output = ffi.new("uint32_t[12]", [marker] * 12)
                        count = ffi.new("uint32_t *")
                        mode = lib.nqs_debug_global_roots(
                            ffi.new("uint32_t[4]", primes),
                            ffi.new("uint32_t[4]", positions),
                            output,
                            12,
                            count,
                        )
                        full_first = (
                            owner.manifest["neon"]
                            and owner.manifest.get("nb1_full_first", False)
                            and all(
                                position < prime < 65536
                                for prime, position in zip(primes, positions)
                            )
                        )
                        expected_mode = 2 if owner.manifest["neon"] else 1
                        if full_first:
                            expected_mode = 4
                        self.assertEqual(mode, expected_mode)
                        self.assertEqual(list(output)[: count[0]], expected)
                        self.assertEqual(
                            list(output)[count[0] + 3 :],
                            [marker] * (9 - count[0]),
                        )
            for primes, positions in (
                ((32767,) * 4, (0,) * 4),
                ((2000001,) * 4, (0,) * 4),
                ((32771,) * 4, (32771,) * 4),
                ((32771,) * 4, (2**32 - 1,) * 4),
            ):
                output = ffi.new("uint32_t[12]", [marker] * 12)
                count = ffi.new("uint32_t *", 123)
                self.assertFalse(
                    lib.nqs_debug_global_roots(
                        ffi.new("uint32_t[4]", primes),
                        ffi.new("uint32_t[4]", positions),
                        output,
                        12,
                        count,
                    )
                )
                self.assertEqual(list(output), [marker] * 12)
                self.assertEqual(count[0], 123)

    def test_nb1_full_first_all_second_masks(self):
        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            primes = (32769, 40009, 60013, 65535)
            observed = set()
            for mask in range(16):
                # Normalized roots below p<width prove the first store full;
                # the next hit is exactly width-1 or width in every lane.
                positions = [
                    65536 - prime - bool(mask & (1 << lane))
                    for lane, prime in enumerate(primes)
                ]
                expected = [
                    (17 << 24) | (lane << 16) | (position + step * prime)
                    for step in range(2)
                    for lane, (prime, position) in enumerate(
                        zip(primes, positions)
                    )
                    if position + step * prime < 65536
                ]
                output = ffi.new("uint32_t[12]", [0xFEDCBA98] * 12)
                count = ffi.new("uint32_t *")
                mode = lib.nqs_debug_global_roots(
                    ffi.new("uint32_t[4]", primes),
                    ffi.new("uint32_t[4]", positions),
                    output,
                    12,
                    count,
                )
                observed.add(mode)
                self.assertEqual(list(output)[: count[0]], expected)
                self.assertEqual(
                    list(output)[count[0] + 3 :],
                    [0xFEDCBA98] * (9 - count[0]),
                )
            if owner.manifest["neon"]:
                expected_mode = (
                    4 if owner.manifest.get("nb1_full_first", False) else 2
                )
            else:
                expected_mode = 1
            self.assertEqual(observed, {expected_mode})

    def test_wide_words_progressions_guards_and_refusals(self):
        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            marker = 0xA5A5A5A5
            for primes in (
                (32768, 32771, 65537, 131101),
                (65537, 131071, 131101, 1999993),
                (131101,) * 4,
            ):
                inputs = ffi.new("uint32_t[4]", primes)
                for mask in range(16):
                    for boundary in (0, 1, 65535, 65536, 131071):
                        positions = [
                            min(boundary, p - 1)
                            if mask & (1 << lane)
                            else 131072
                            for lane, p in enumerate(primes)
                        ]
                        expected = [
                            (17 << 24) | (lane << 17) | (start + step * p)
                            for step in range(4)
                            for lane, (p, start) in enumerate(
                                zip(primes, positions)
                            )
                            if start + step * p < 131072
                        ]
                        output = ffi.new("uint32_t[20]", [marker] * 20)
                        count = ffi.new("uint32_t *", 123)
                        mode = lib.nqs_debug_wide_roots(
                            inputs,
                            ffi.new("uint32_t[4]", positions),
                            output,
                            20,
                            count,
                        )
                        if not owner.manifest["wide_direct"]:
                            self.assertEqual(mode, 0)
                            self.assertEqual(list(output), [marker] * 20)
                            self.assertEqual(count[0], 123)
                            continue
                        self.assertEqual(
                            mode, 2 if owner.manifest["neon"] else 1
                        )
                        self.assertEqual(count[0], len(expected))
                        self.assertEqual(list(output)[: count[0]], expected)
                        self.assertEqual(
                            list(output)[count[0] + 3 :],
                            [marker] * (17 - count[0]),
                        )
            for primes, positions in (
                ((32767,) * 4, (0,) * 4),
                ((2000001,) * 4, (0,) * 4),
                ((32771,) * 4, (32771,) * 4),
                ((32771,) * 4, (2**32 - 1,) * 4),
            ):
                output = ffi.new("uint32_t[20]", [marker] * 20)
                count = ffi.new("uint32_t *", 123)
                self.assertFalse(
                    lib.nqs_debug_wide_roots(
                        ffi.new("uint32_t[4]", primes),
                        ffi.new("uint32_t[4]", positions),
                        output,
                        20,
                        count,
                    )
                )
                self.assertEqual(list(output), [marker] * 20)
                self.assertEqual(count[0], 123)
            output = ffi.new("uint32_t[20]", [marker] * 20)
            count = ffi.new("uint32_t *", 123)
            for first, second, target, length, total in (
                (ffi.NULL, inputs, output, 20, count),
                (inputs, ffi.NULL, output, 20, count),
                (inputs, inputs, ffi.NULL, 20, count),
                (inputs, inputs, output, 19, count),
                (inputs, inputs, output, 20, ffi.NULL),
                (output, inputs, output, 20, count),
                (inputs, inputs, output, 20, output),
            ):
                self.assertFalse(
                    lib.nqs_debug_wide_roots(
                        first, second, target, length, total
                    )
                )
                self.assertEqual(list(output), [marker] * 20)
                self.assertEqual(count[0], 123)

    def test_bounded_wide_root_masks_order_guards_and_actual_body(self):
        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            executed = set()
            sentinel = 0xDEADBEEF
            for width in (131072, 196608, 262144):
                half = width // 2
                groups = (
                    (32768, 32769, half - 1, half),
                    (half - 1, half, half + 1, width - 1),
                    (half, half + 1, width - 1, width),
                    (half, half + 1, half + 7, width - 1),
                    (width - 1, width - 1, width - 1, width - 1),
                    (width, width + 1, width + 7, 2000000),
                    (2000000, 2000000, 2000000, 2000000),
                )
                for primes in groups:
                    for pattern in range(3):
                        for active_mask in range(16):
                            positions = [
                                (0, p - 1, (17 * p + 7919) % p)[pattern]
                                if active_mask & (1 << lane)
                                else width
                                for lane, p in enumerate(primes)
                            ]
                            storage = ffi.new("uint32_t[38]", [sentinel] * 38)
                            count = ffi.new("uint32_t *", sentinel)
                            result = lib.nqs_debug_bounded_wide_roots(
                                ffi.new("uint32_t[4]", primes),
                                ffi.new("uint32_t[4]", positions),
                                width,
                                storage + 1,
                                36,
                                count,
                            )
                            if not owner.manifest["wide_direct"]:
                                self.assertEqual(result, 0)
                                self.assertEqual(count[0], sentinel)
                                self.assertEqual(
                                    list(storage), [sentinel] * 38
                                )
                                continue
                            expected_mode = 1
                            if owner.manifest["neon"]:
                                bounded = (
                                    owner.manifest.get("bounded_wide_hits")
                                    and half <= min(primes) < width
                                )
                                full = (
                                    bounded
                                    and owner.manifest.get("full_first_hits")
                                    and max(primes) < width
                                    and all(r < width for r in positions)
                                )
                                expected_mode = (
                                    4 if full else 2 if bounded else 3
                                )
                            self.assertEqual(result, expected_mode)
                            executed.add(result)
                            bits = 17 if width == 131072 else 18
                            expected = [
                                (17 << 24) | (lane << bits) | offset
                                for step in range(width // 32768)
                                for lane, (p, r) in enumerate(
                                    zip(primes, positions)
                                )
                                if (offset := r + step * p) < width
                            ]
                            self.assertEqual(count[0], len(expected))
                            self.assertEqual(
                                list(storage[1 : 1 + count[0]]), expected
                            )
                            self.assertEqual(storage[0], sentinel)
                            self.assertEqual(storage[37], sentinel)

            self.assertEqual(
                2 in executed,
                bool(
                    owner.manifest.get("bounded_wide_hits")
                    and owner.manifest["neon"]
                ),
            )
            self.assertEqual(
                4 in executed,
                bool(
                    owner.manifest.get("full_first_hits")
                    and owner.manifest["neon"]
                ),
            )
            primes = ffi.new("uint32_t[4]", [65536] * 4)
            positions = ffi.new("uint32_t[4]", [0] * 4)
            storage = ffi.new("uint32_t[38]", [sentinel] * 38)
            count = ffi.new("uint32_t *", sentinel)
            for width, length, output, counter in (
                (0, 36, storage + 1, count),
                (65536, 36, storage + 1, count),
                (131072, 35, storage + 1, count),
                (131072, 36, ffi.NULL, count),
                (131072, 36, storage + 1, ffi.NULL),
                (131072, 36, primes, count),
                (131072, 36, storage + 1, storage + 2),
            ):
                self.assertEqual(
                    lib.nqs_debug_bounded_wide_roots(
                        primes, positions, width, output, length, counter
                    ),
                    0,
                )
                self.assertEqual(list(storage), [sentinel] * 38)
                self.assertEqual(count[0], sentinel)
            for prime, position in ((32767, 0), (2000001, 0), (65536, 65536)):
                primes[0], positions[0] = prime, position
                self.assertEqual(
                    lib.nqs_debug_bounded_wide_roots(
                        primes, positions, 131072, storage + 1, 36, count
                    ),
                    0,
                )
                self.assertEqual(list(storage), [sentinel] * 38)
                self.assertEqual(count[0], sentinel)

    def test_wide_reciprocals_and_every_gray_score_and_recovery(self):
        for multiplier in (2, 5, 145):
            with self.owner(
                threads=1,
                blocks=2,
                multiplier=multiplier,
                factor_base_size=8015,
            ) as owner:
                ffi, lib = owner.ffi, owner.lib
                self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
                (a, _, _), entries = owner.debug_polynomial(7, 0)
                factors = sum(a % p == 0 for p, _, _ in entries)
                for i, (p, _, _) in enumerate(entries):
                    if p >= 32768:
                        break
                    for value in (0, p - 1, p, 65535, 65536, 131070, 131071):
                        result = lib.nqs_debug_mod32_wide(
                            owner.context, i, value
                        )
                        expected = (
                            value % p
                            if owner.manifest["wide_direct"]
                            else 2**32 - 1
                        )
                        self.assertEqual(result, expected, (p, value))
                self.assertEqual(
                    lib.nqs_debug_mod32_wide(owner.context, 0, 131072),
                    2**32 - 1,
                )
                for gray in range(2 ** (factors - 1)):
                    coefficients, entries = owner.debug_polynomial(7, gray)
                    for block in range(4):
                        expected = bytearray([owner.config.threshold]) * 32768
                        for p, r1, r2 in entries:
                            if (
                                p < owner.config.small_prime_cutoff
                                or r1 == 2**32 - 1
                            ):
                                continue
                            weight = round(log2(p))
                            for root in {r1, r2}:
                                for offset in range(
                                    (root + (2 - block) * 32768) % p, 32768, p
                                ):
                                    expected[offset] = (
                                        expected[offset] - weight
                                    ) % 256
                        scores = ffi.new("uint8_t[32768]")
                        medium, large = (
                            ffi.new("uint32_t *"),
                            ffi.new("uint32_t *"),
                        )
                        mode = lib.nqs_debug_sieve_counts(
                            owner.context,
                            7,
                            gray,
                            block,
                            scores,
                            32768,
                            medium,
                            large,
                        )
                        self.assertEqual(
                            mode, 2 if self.global_mode(owner) else 1
                        )
                        self.assertEqual(large[0] > 0, self.global_mode(owner))
                        self.assertEqual(bytes(ffi.buffer(scores)), expected)
                    if self.global_mode(owner):
                        self.report_resieve_oracle(
                            owner,
                            gray,
                            coefficients,
                            entries,
                            (
                                0,
                                32767,
                                32768,
                                65535,
                                65536,
                                98303,
                                98304,
                                131071,
                            ),
                            wide=True,
                        )
                self.assertEqual(owner.snapshot()["polynomials"], 0)

    def test_wide_dense_stream_and_partial_recovery_charges(self):
        with self.owner(
            threads=1,
            blocks=2,
            threshold=1,
            factor_base_size=4096,
            max_polynomials=1,
            row_excess=4096,
        ) as owner:
            if self.global_mode(owner):
                ffi, lib = owner.ffi, owner.lib
                (a, b, c), entries = owner.debug_polynomial(0, 0)
                q2 = owner.snapshot()["multiplier"] * owner.n % 8 == 1
                expected_reports = []
                for block in range(4):
                    scores = bytearray([1]) * 32768
                    for p, r1, r2 in entries:
                        if (
                            p < owner.config.small_prime_cutoff
                            or r1 == 2**32 - 1
                        ):
                            continue
                        weight = round(log2(p))
                        for root in {r1, r2}:
                            for offset in range(
                                (root + (2 - block) * 32768) % p, 32768, p
                            ):
                                scores[offset] = (
                                    scores[offset] - weight
                                ) % 256
                    total = 0
                    for offset, score in enumerate(scores):
                        x = (block - 2) * 32768 + offset
                        if (
                            score & 128
                            and (a * x + (b if q2 else 2 * b)) * x + c
                        ):
                            total += 1
                    expected_reports.append(total)
                self.assertGreater(min(expected_reports), 64)
                self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
                result = owner.run()
                self.assertEqual(result.stats["blocks"], 4)
                self.assertEqual(result.stats["positions"], 131072)
                self.assertEqual(result.stats["verification_failures"], 0)
                flow = ffi.new("uint64_t[4]")
                self.assertTrue(
                    lib.nqs_debug_flow_counts(owner.context, flow, 4)
                )
                self.assertEqual((flow[0], flow[1], flow[3]), (1, 0, 0))
                self.assertTrue(1 <= flow[2] <= 4)
                self.assertEqual(
                    result.stats["reports"], sum(expected_reports[: flow[2]])
                )
                credit = ffi.new("uint64_t[3]")
                self.assertTrue(
                    lib.nqs_debug_credit_counts(owner.context, credit, 3)
                )
                self.assertEqual(list(credit)[:2], [0, 0])
                self.assertEqual(
                    credit[2],
                    result.stats["reports"]
                    if owner.manifest["small_credit"]
                    else 0,
                )
                if flow[2] < 4:
                    self.assertEqual(result.stats["cycles"], 8193)
                self.assert_relations(owner, result)
        with self.owner(n=N, threads=1, blocks=2, max_polynomials=16) as owner:
            if (
                not self.global_mode(owner)
                or not owner.manifest["report_resieve"]
            ):
                return
            ffi, lib = owner.ffi, owner.lib
            self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
            self.assertTrue(lib.nqs_debug_stop_resieve(owner.context, 1))
            result = owner.run()
            self.assertEqual(result.status, "cancelled")
            self.assertEqual(
                result.stats["blocks"], 4 * result.stats["polynomials"]
            )
            self.assertEqual(
                result.stats["positions"], 131072 * result.stats["polynomials"]
            )
            self.assertEqual(result.stats["relations"], 0)
            counters = ffi.new("uint64_t[2]")
            self.assertTrue(
                lib.nqs_debug_resieve_counts(owner.context, counters, 2)
            )
            self.assertEqual(sum(counters), 1)
            self.assert_relations(owner, result)

    def test_direct_interval_scores_match_every_byte(self):
        for multiplier, cutoff, blocks in (
            (2, 256, 1),
            (2, 256, 2),
            (5, 256, 1),
            (5, 256, 2),
            (145, 2, 1),
            (145, 2, 2),
        ):
            with self.owner(
                n=N,
                threads=1,
                blocks=blocks,
                factor_base_size=8015,
                multiplier=multiplier,
                small_prime_cutoff=cutoff,
            ) as owner:
                _, entries = owner.debug_polynomial(7, 3)
                ffi, lib = owner.ffi, owner.lib
                tile = ffi.new("uint8_t[32768]")
                for block in range(2 * blocks):
                    expected = bytearray([owner.config.threshold]) * 32768
                    for p, r1, r2 in entries:
                        if p < cutoff or r1 == 2**32 - 1:
                            continue
                        weight = round(log2(p))
                        for root in {r1, r2}:
                            start = (root + (blocks - block) * 32768) % p
                            for offset in range(start, 32768, p):
                                expected[offset] = (
                                    expected[offset] - weight
                                ) % 256
                    medium = ffi.new("uint32_t *")
                    large = ffi.new("uint32_t *")
                    mode = lib.nqs_debug_sieve_counts(
                        owner.context,
                        7,
                        3,
                        block,
                        tile,
                        32768,
                        medium,
                        large,
                    )
                    self.assertEqual(mode, 2 if self.global_mode(owner) else 1)
                    if owner.manifest["neon"]:
                        self.assertGreater(medium[0], 0)
                    else:
                        self.assertEqual(medium[0], 0)
                    if owner.manifest["neon"] and self.global_mode(owner):
                        self.assertGreater(large[0], 0)
                    else:
                        self.assertEqual(large[0], 0)
                    self.assertEqual(
                        bytes(ffi.buffer(tile, 32768)),
                        expected,
                        (multiplier, block),
                    )
                self.assertEqual(owner.snapshot()["blocks"], 0)
                for block, length in ((2 * blocks, 32768), (0, 32767)):
                    self.assertFalse(
                        lib.nqs_debug_sieve_block(
                            owner.context, 7, 3, block, tile, length
                        )
                    )

    def test_large_prime_recovery_in_both_interval_modes(self):
        for multiplier, blocks in ((2, 1), (5, 2)):
            with self.owner(
                n=N,
                threads=1,
                multiplier=multiplier,
                blocks=blocks,
                max_polynomials=128,
            ) as owner:
                result = owner.run()
                self.assertEqual(result.status, "exhausted")
                self.assertEqual(result.stats["polynomials"], 128)
                self.assertGreater(result.stats["relations"], 0)
                self.assertEqual(result.stats["verification_failures"], 0)
                self.assert_relations(owner, result)

    def test_group_hit_filter_executes_with_exact_recovery(self):
        for blocks in (1, 2, 3, 4):
            with self.owner(
                n=N,
                threads=1,
                multiplier=5,
                blocks=blocks,
                factor_base_size=8015,
                threshold=71,
                max_polynomials=16,
                row_excess=4096,
            ) as owner:
                ffi, lib = owner.ffi, owner.lib
                counts = ffi.new("uint64_t[3]", [17, 19, 23])
                self.assertFalse(
                    lib.nqs_debug_hit_filter_counts(owner.context, counts, 3)
                )
                self.assertEqual(list(counts), [17, 19, 23])
                self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
                result = owner.run()
                self.assertTrue(
                    lib.nqs_debug_hit_filter_counts(owner.context, counts, 3)
                )
                enabled = bool(owner.manifest.get("group_hit_filter"))
                self.assertEqual(counts[0], enabled)
                if (
                    enabled
                    and owner.manifest["neon"]
                    and self.global_mode(owner)
                ):
                    self.assertGreater(counts[1], counts[2])
                    self.assertGreater(counts[2], 0)
                else:
                    self.assertEqual(list(counts)[1:], [0, 0])
                self.assertEqual(result.status, "exhausted")
                self.assertEqual(result.stats["polynomials"], 16)
                self.assertEqual(result.stats["verification_failures"], 0)
                audit = ffi.new("uint64_t[4]")
                self.assertTrue(
                    lib.nqs_debug_recovery_counts(owner.context, audit, 4)
                )
                self.assertGreater(audit[0], 0)
                credit = ffi.new("uint64_t[3]")
                self.assertTrue(
                    lib.nqs_debug_credit_counts(owner.context, credit, 3)
                )
                self.assertEqual(audit[0] + credit[1], result.stats["reports"])
                self.assert_relations(owner, result)

    def test_exact_score_exit_recovery_and_bound_fallback(self):
        totals = [0] * 6
        for blocks, cutoff in ((1, 256), (2, 256), (3, 256), (4, 256), (1, 2)):
            with self.owner(
                n=N,
                threads=1,
                multiplier=5,
                blocks=blocks,
                factor_base_size=8015,
                small_prime_cutoff=cutoff,
                threshold=71,
                max_polynomials=16,
                row_excess=4096,
            ) as owner:
                ffi, lib = owner.ffi, owner.lib
                counts = ffi.new("uint64_t[8]", [17] * 8)
                self.assertFalse(
                    lib.nqs_debug_score_counts(owner.context, counts, 8)
                )
                self.assertEqual(list(counts), [17] * 8)
                self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
                result = owner.run()
                self.assertTrue(
                    lib.nqs_debug_score_counts(owner.context, counts, 8)
                )
                selected = bool(owner.manifest.get("exact_score_exit"))
                self.assertEqual(counts[0], selected)
                eligible = (
                    selected
                    and owner.manifest["neon"]
                    and self.global_mode(owner)
                )
                if eligible:
                    self.assertGreater(counts[1], 0)
                    self.assertEqual(counts[7], 0)
                    self.assertEqual(counts[2], counts[4] + counts[5])
                    if cutoff == 256:
                        self.assertGreater(counts[2], 0)
                    else:
                        self.assertGreater(counts[3], 0)
                else:
                    self.assertEqual(list(counts)[2:], [0] * 6)
                totals = [a + b for a, b in zip(totals, list(counts)[2:])]
                self.assertEqual(result.status, "exhausted")
                self.assertEqual(result.stats["polynomials"], 16)
                self.assertEqual(result.stats["verification_failures"], 0)
                audit, credit = ffi.new("uint64_t[4]"), ffi.new("uint64_t[3]")
                self.assertTrue(
                    lib.nqs_debug_recovery_counts(owner.context, audit, 4)
                )
                self.assertTrue(
                    lib.nqs_debug_credit_counts(owner.context, credit, 3)
                )
                self.assertEqual(audit[0] + credit[1], result.stats["reports"])
                self.assert_relations(owner, result)
        if selected and owner.manifest["neon"]:
            self.assertGreater(totals[2], 0)
            self.assertGreater(totals[3], 0)
            self.assertGreater(totals[4], 0)

    def test_setup_factor_has_no_polynomial_or_interval_state(self):
        with self.owner(n=3 * N, threads=1) as owner:
            with self.assertRaises(ValueError):
                owner.debug_polynomial(0, 0)
            tile = owner.ffi.new("uint8_t[32768]")
            self.assertFalse(
                owner.lib.nqs_debug_sieve_block(
                    owner.context, 0, 0, 0, tile, 32768
                )
            )
            result = owner.run()
            self.assertEqual(result.status, "factored")
            self.assertIn(3, result.factors)
            self.assertEqual(result.factors[0] * result.factors[1], 3 * N)

    def dense_oracle(self, blocks):
        with self.owner(
            threads=1,
            blocks=blocks,
            threshold=1,
            max_polynomials=1,
            row_excess=4096,
        ) as owner:
            (_, _, _), entries = owner.debug_polynomial(0, 0)
            width = 2 * owner.config.blocks * 32768
            scores = bytearray([1]) * width
            for p, r1, r2 in entries:
                if p < owner.config.small_prime_cutoff or r1 == 2**32 - 1:
                    continue
                weight = round(log2(p))
                for root in {r1, r2}:
                    for offset in range((root + width // 2) % p, width, p):
                        scores[offset] = (scores[offset] - weight) % 256
            expected = sum(value >= 128 for value in scores)
            result = owner.run()
            self.assertIn(result.status, ("factored", "exhausted"))
            self.assertEqual(result.stats["reports"], expected)
            self.assertGreater(result.stats["reports"], 16384)
            self.assertEqual(result.stats["polynomials"], 1)
            self.assertEqual(result.stats["verification_failures"], 0)

    def test_callback_and_prestart_budget_refusal(self):
        from v2.execution.budget import Budget, BudgetExhaustedError

        with self.owner(threads=1) as owner:
            with Budget(seconds=0) as budget:
                with self.assertRaises(BudgetExhaustedError):
                    owner.run(budget=budget)
            self.assertEqual(owner.snapshot()["status"], 0)
            self.assertEqual(owner.run().status, "factored")
        with self.owner(n=N, threads=2) as owner:

            def stop():
                if owner.snapshot()["blocks"] < 1:
                    return False
                with self.assertRaises(RuntimeError):
                    owner.debug_polynomial(0, 0)
                with self.assertRaises(RuntimeError):
                    owner.close()
                return True

            with Budget(seconds=5, cancelled=stop) as budget:
                with self.assertRaises(BudgetExhaustedError):
                    owner.run(budget=budget)
            self.assertEqual(owner.snapshot()["status"], 4)

    def test_native_cofactor_domain(self):
        with self.owner(threads=1) as owner:
            for n in (2, 3, 65537, 18446744073709551557):
                self.assertTrue(owner.lib.nqs_debug_prime64(n))
            for n in (
                0,
                1,
                341,
                561,
                3215031751,
                3825123056546413051,
                2**64 - 1,
            ):
                self.assertFalse(owner.lib.nqs_debug_prime64(n))
            for n in (1009 * 1013, 65537**2, 1000003 * 1000033):
                factor = owner.lib.nqs_debug_split64(owner.context, n, 7)
                self.assertTrue(1 < factor < n and n % factor == 0, n)

    def test_exact_normalized_cofactor_operations(self):
        from random import Random

        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            result = ffi.new("uint64_t *")
            moduli = (
                2,
                3,
                41,
                65537,
                2**32 - 5,
                2**32 - 1,
                2**32,
                2**32 + 15,
                2**63 - 25,
                2**63,
                2**64 - 59,
                2**64 - 1,
            )
            cases = [
                (a, b, n)
                for n in moduli
                for a in (0, 1, n // 2, n - 1)
                for b in (0, 1, n // 2, n - 1)
            ]
            random = Random(104729)
            for _ in range(256):
                n = random.randrange(2, 2**64)
                cases.append((random.randrange(n), random.randrange(n), n))

            for a, b, n in cases:
                for operation, expected in enumerate((a * b % n, (a + b) % n)):
                    self.assertTrue(
                        lib.nqs_debug_modular64(a, b, n, operation, result)
                    )
                    self.assertEqual(result[0], expected, (a, b, n, operation))

            for a, b, n, operation in (
                (0, 0, 0, 0),
                (0, 0, 1, 0),
                (2, 0, 2, 0),
                (0, 2, 2, 1),
                (0, 0, 2, 2),
            ):
                result[0] = 123
                self.assertFalse(
                    lib.nqs_debug_modular64(a, b, n, operation, result)
                )
                self.assertEqual(result[0], 123)
            self.assertFalse(lib.nqs_debug_modular64(0, 0, 2, 0, ffi.NULL))

    def test_montgomery_widths_and_independent_integer_products(self):
        from random import Random

        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            values = ffi.new("uint64_t[7]")
            radix = 2**64
            moduli = (2**32 + 1, 2**32 + 15, 2**61 - 1, 2**63 - 25, 2**63 - 1)
            cases = [
                (a, b, n)
                for n in moduli
                for a in (0, 1, n // 2, n - 1)
                for b in (0, 1, n // 2, n - 1)
            ]
            random = Random(104729)
            for _ in range(256):
                n = random.randrange(2**32 + 1, 2**63) | 1
                cases.append((random.randrange(n), random.randrange(n), n))
            for a, b, n in cases:
                self.assertTrue(lib.nqs_debug_montgomery64(a, b, n, values, 7))
                expected = [
                    radix % n,
                    radix**2 % n,
                    -pow(n, -1, radix) % radix,
                    a * radix % n,
                    b * radix % n,
                    a * b * radix % n,
                    a * b % n,
                ]
                self.assertEqual(list(values), expected, (a, b, n))
            for n in (0, 1, 2**32 - 1, 2**32, 2**32 + 16, 2**63, 2**63 + 1):
                values[0:7] = [123] * 7
                self.assertFalse(
                    lib.nqs_debug_montgomery64(0, 0, n, values, 7)
                )
                self.assertEqual(list(values), [123] * 7)

    def test_montgomery_primality_matches_python_modular_powers(self):
        from random import Random

        def prime(n):
            if n < 2:
                return False
            small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
            if any(n % p == 0 for p in small):
                return n in small
            d, s = n - 1, 0
            while d % 2 == 0:
                d //= 2
                s += 1
            for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
                if a % n == 0:
                    continue
                x = pow(a, d, n)
                if x in (1, n - 1):
                    continue
                for _ in range(s - 1):
                    x = x * x % n
                    if x == n - 1:
                        break
                else:
                    return False
            return True

        random = Random(104729)
        numbers = [
            2**32 - 5,
            2**32 + 15,
            2**61 - 1,
            2**63 - 25,
            3825123056546413051,
            2**63 + 1,
            2**64 - 59,
        ]
        numbers.extend(random.randrange(2**32, 2**64) for _ in range(128))
        with self.owner(threads=1) as owner:
            for n in numbers:
                self.assertEqual(
                    bool(owner.lib.nqs_debug_prime64(n)), prime(n), n
                )

    def test_montgomery_rho_preserves_divisor_work_random_and_stops(self):
        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            values = ffi.new("uint64_t[7]")
            numbers = (
                1009 * 1013,
                65537**2,
                1000003 * 1000033,
                32416190071 * 1000033,
                (2**31 - 1) ** 2,
                2**61 - 1,
                2**64 - 59,
            )
            for n in numbers:
                for seed in (7, 104729):
                    for stopped in (0, 1):
                        self.assertTrue(
                            lib.nqs_debug_split_equivalence(
                                n, seed, stopped, values, 7
                            )
                        )
                        self.assertEqual(
                            values[0], values[1], (n, seed, stopped)
                        )
                        self.assertEqual(values[2], values[3])
                        self.assertEqual(values[4], values[5])
                        self.assertEqual(values[6], int(2**32 < n < 2**63))
                        self.assertGreater(values[4], 0)
                        if stopped:
                            self.assertEqual(values[0], 0)
                        elif values[0]:
                            self.assertTrue(1 < values[0] < n)
                            self.assertEqual(n % values[0], 0)

    def test_cached_matrix_matches_integer_oracle_and_every_transformation(
        self,
    ):
        from random import Random

        random = Random(104729)
        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            marker = 0xFEDCBA9876543210
            for count in (1, 5, 64, 65, 129):
                for columns in (1, 63, 64, 65, 127, 129):
                    original = [
                        random.getrandbits(columns) for _ in range(count)
                    ]
                    if count >= 5:
                        original[:5] = [
                            0,
                            3 % 2**columns,
                            3 % 2**columns,
                            1 << (columns - 1),
                            1,
                        ]
                    expected_rows = original[:]
                    expected_masks = [1 << i for i in range(count)]
                    pivots, expected_xors = {}, 0
                    for i in range(count):
                        while expected_rows[i]:
                            bit = expected_rows[i].bit_length() - 1
                            if bit not in pivots:
                                pivots[bit] = i
                                break
                            previous = pivots[bit]
                            expected_rows[i] ^= expected_rows[previous]
                            expected_masks[i] ^= expected_masks[previous]
                            expected_xors += 1

                    rw, mw = (columns + 63) // 64, (count + 63) // 64
                    row_words, mask_words = count * rw, count * mw
                    rows = ffi.new("uint64_t[]", [marker] * (row_words + 2))
                    masks = ffi.new("uint64_t[]", [marker] * (mask_words + 2))
                    rows[0:row_words] = [
                        value >> (64 * word) & (2**64 - 1)
                        for value in original
                        for word in range(rw)
                    ]
                    xors = ffi.new("uint64_t *")
                    self.assertEqual(
                        lib.nqs_debug_cached_matrix(
                            count,
                            columns,
                            rows,
                            row_words,
                            masks,
                            mask_words,
                            2**64 - 1,
                            -1,
                            xors,
                        ),
                        3,
                    )
                    actual_rows = [
                        sum(
                            int(rows[i * rw + j]) << (64 * j)
                            for j in range(rw)
                        )
                        for i in range(count)
                    ]
                    actual_masks = [
                        sum(
                            int(masks[i * mw + j]) << (64 * j)
                            for j in range(mw)
                        )
                        for i in range(count)
                    ]
                    self.assertEqual(actual_rows, expected_rows)
                    self.assertEqual(actual_masks, expected_masks)
                    self.assertEqual(xors[0], expected_xors)
                    self.assertEqual(list(rows)[row_words:], [marker] * 2)
                    self.assertEqual(list(masks)[mask_words:], [marker] * 2)
                    for i, mask in enumerate(actual_masks):
                        value = 0
                        for j, source in enumerate(original):
                            if mask & (1 << j):
                                value ^= source
                        self.assertEqual(value, actual_rows[i])
                        self.assertEqual(mask >> i, 1)

    def test_cached_matrix_pair_prefixes_and_unequal_mask_widths(self):
        # Pivot indices straddling 64 exercise either longer mask tail.
        first_long = [1, 3] + [0] * 63 + [5, 4]
        second_long = [1, 5] + [0] * 63 + [3, 6]
        cases = [
            (
                [1, 3, 5, 7, 7, 0],
                [
                    (3, 2, 12),
                    (3, 1, 14),
                    (3, 0, 15),
                    (4, 2, 20),
                    (4, 1, 22),
                    (4, 0, 23),
                ],
            ),
            (
                first_long,
                [
                    (66, 1, (1 << 66) ^ (1 << 65)),
                    (66, 0, (1 << 66) ^ (1 << 65) ^ 1),
                ],
            ),
            (
                second_long,
                [(66, 3, (1 << 66) ^ 2), (66, 0, (1 << 66) ^ (1 << 65) ^ 2)],
            ),
            (
                [1, (1 << 64) | 1, 1 << 64, 0],
                [(2, 1, 6), (2, 0, 7)],
            ),
        ]
        marker = 0xFEDCBA9876543210

        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            for original, updates in cases:
                for shift in (0, 64):
                    # A shifted row forces a two-word NEON update; the last
                    # case also crosses words and must use single steps.
                    columns = 65 + shift
                    count = len(original)
                    rw, mw = (columns + 63) // 64, (count + 63) // 64
                    for limit in (*range(len(updates) + 1), 2**64 - 1):
                        expected_rows = [value << shift for value in original]
                        expected_masks = [1 << i for i in range(count)]
                        for index, value, mask in updates[:limit]:
                            expected_rows[index] = value << shift
                            expected_masks[index] = mask
                        packed = [
                            (value << shift >> (64 * word)) % 2**64
                            for value in original
                            for word in range(rw)
                        ]
                        rows = ffi.new("uint64_t[]", packed + [marker] * 2)
                        masks = ffi.new(
                            "uint64_t[]", [marker] * (count * mw + 2)
                        )
                        xors = ffi.new("uint64_t *")
                        code = lib.nqs_debug_cached_matrix(
                            count,
                            columns,
                            rows,
                            count * rw,
                            masks,
                            count * mw,
                            limit,
                            -1,
                            xors,
                        )
                        self.assertEqual(
                            code, 2 if limit <= len(updates) else 3
                        )
                        self.assertEqual(xors[0], min(limit, len(updates)))
                        actual_rows = [
                            sum(
                                int(rows[i * rw + j]) << (64 * j)
                                for j in range(rw)
                            )
                            for i in range(count)
                        ]
                        actual_masks = [
                            sum(
                                int(masks[i * mw + j]) << (64 * j)
                                for j in range(mw)
                            )
                            for i in range(count)
                        ]
                        self.assertEqual(actual_rows, expected_rows)
                        self.assertEqual(actual_masks, expected_masks)
                        self.assertEqual(
                            list(rows)[count * rw :], [marker] * 2
                        )
                        self.assertEqual(
                            list(masks)[count * mw :], [marker] * 2
                        )

    def test_cached_matrix_refusal_allocation_failure_and_stop(self):
        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            original = [3, 0, 3, 0, 1, 0, 0, 0]
            for allocations in (0, 1):
                rows = ffi.new("uint64_t[8]", original)
                masks = ffi.new("uint64_t[4]", [123] * 4)
                xors = ffi.new("uint64_t *", 456)
                self.assertEqual(
                    lib.nqs_debug_cached_matrix(
                        4, 65, rows, 8, masks, 4, 2**64 - 1, allocations, xors
                    ),
                    0,
                )
                self.assertEqual(list(rows), original)
                self.assertEqual(list(masks), [123] * 4)
                self.assertEqual(xors[0], 0)
            for limit in (0, 1):
                rows = ffi.new("uint64_t[8]", original)
                masks = ffi.new("uint64_t[4]")
                xors = ffi.new("uint64_t *")
                self.assertEqual(
                    lib.nqs_debug_cached_matrix(
                        4, 65, rows, 8, masks, 4, limit, -1, xors
                    ),
                    2,
                )
                self.assertEqual(xors[0], limit)
                for i in range(4):
                    value = 0
                    for j in range(4):
                        if masks[i] & (1 << j):
                            value ^= original[2 * j]
                    self.assertEqual(value, rows[2 * i])
                    self.assertEqual(masks[i] >> i, 1)
            rows = ffi.new("uint64_t[8]", original)
            masks = ffi.new("uint64_t[4]", [123] * 4)
            xors = ffi.new("uint64_t *", 456)
            for count, columns, row_words, mask_words, allocations in (
                (0, 65, 8, 4, -1),
                (65537, 65, 8, 4, -1),
                (4, 65537, 8, 4, -1),
                (4, 65, 7, 4, -1),
                (4, 65, 8, 3, -1),
                (4, 65, 8, 4, 3),
            ):
                self.assertFalse(
                    lib.nqs_debug_cached_matrix(
                        count,
                        columns,
                        rows,
                        row_words,
                        masks,
                        mask_words,
                        2**64 - 1,
                        allocations,
                        xors,
                    )
                )
                self.assertEqual(list(rows), original)
                self.assertEqual(list(masks), [123] * 4)
                self.assertEqual(xors[0], 456)
            self.assertFalse(
                lib.nqs_debug_cached_matrix(
                    4, 65, rows, 8, rows, 4, 2**64 - 1, -1, xors
                )
            )
            rows[1] = 2
            self.assertFalse(
                lib.nqs_debug_cached_matrix(
                    4, 65, rows, 8, masks, 4, 2**64 - 1, -1, xors
                )
            )
            self.assertEqual(list(masks), [123] * 4)

    def test_cached_and_control_replay_preserve_original_factor_and_relations(
        self,
    ):
        with self.owner(threads=1) as owner:
            ffi, lib = owner.ffi, owner.lib
            self.assertFalse(
                lib.nqs_debug_postprocess_replay(owner.context, 0)
            )
            result = owner.run()
            self.assertEqual(result.status, "factored")
            expected = owner.snapshot()
            original = [ffi.new("char[192]"), ffi.new("char[192]")]
            self.assertTrue(lib.nqs_result(owner.context, *original, 192))
            original = [ffi.string(value) for value in original]
            for cached in (0, 1, 1, 0):
                replayed = lib.nqs_debug_postprocess_replay(
                    owner.context, cached
                )
                if owner.manifest.get("matrix_d1"):
                    self.assertIn(replayed, (1, 2))
                else:
                    self.assertEqual(replayed, 1)
                self.assertEqual(owner.snapshot(), expected)
                restored = [ffi.new("char[192]"), ffi.new("char[192]")]
                self.assertTrue(lib.nqs_result(owner.context, *restored, 192))
                self.assertEqual(
                    [ffi.string(value) for value in restored], original
                )
            self.assertFalse(
                lib.nqs_debug_postprocess_replay(owner.context, 2)
            )
            counts = ffi.new("uint64_t[3]")
            self.assertTrue(
                lib.nqs_debug_matrix_counts(owner.context, counts, 3)
            )
            self.assertGreaterEqual(counts[1], 2)
            self.assertGreater(counts[2], 0)
            self.assert_relations(owner, result)
            self.assertFalse(lib.nqs_debug_postprocess_replay(ffi.NULL, 0))
            owner.cancel()
            self.assertFalse(
                lib.nqs_debug_postprocess_replay(owner.context, 1)
            )
        # Runtime cdef and precompiled ABI libraries use distinct closed-handle
        # exception classes; neither permits a call through the retired image.
        closed_error = getattr(ffi, "error", ValueError)
        with self.assertRaises((ValueError, closed_error)):
            lib.nqs_debug_postprocess_replay(owner.context, 0)

    def test_precompiled_binding_integrity_and_actual_loader(self):
        import json
        import shutil
        from tempfile import TemporaryDirectory

        from v2.qs.native_siqs import NativeSIQS

        with self.owner(threads=1) as owner:
            binding = owner.manifest.get("abi_binding")
            self.assertEqual(hasattr(owner.ffi, "cdef"), binding is None)
            if binding is None:
                return
            manifest = owner.manifest
        directory = Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"])
        raw = (directory / binding["file"]).read_bytes()
        config = NativeSIQSConfig.for_input(self.small, threads=1)
        with TemporaryDirectory() as temporary:
            copied = Path(temporary)
            shutil.copy2(
                directory / "libfactor_siqs.dylib",
                copied / "libfactor_siqs.dylib",
            )
            for defect in ("missing", "oversized", "hash", "name", "type"):
                altered = json.loads(json.dumps(manifest))
                path = copied / binding["file"]
                path.write_bytes(raw)
                if defect == "missing":
                    path.unlink()
                elif defect == "oversized":
                    path.write_bytes(b"x" * (128 * 1024 + 1))
                elif defect == "hash":
                    path.write_bytes(b"not the checked binding")
                elif defect == "name":
                    altered["abi_binding"]["file"] = "../other.abi"
                else:
                    altered["abi_binding"] = "invalid"
                (copied / "manifest.json").write_text(json.dumps(altered))
                with (
                    self.subTest(defect=defect),
                    self.assertRaisesRegex(ValueError, "binding"),
                ):
                    NativeSIQS(self.small, config, build_directory=copied)

    def test_two_binding_owners_keep_independent_library_lifetimes(self):
        left = self.owner(threads=1)
        right = self.owner(threads=1)
        try:
            self.assertIsNot(left.ffi, right.ffi)
            left.close()
            with self.assertRaises(RuntimeError):
                left.snapshot()
            self.assertEqual(right.snapshot()["polynomials"], 0)
            coefficients, entries = right.debug_polynomial(0, 0)
            self.assertGreater(coefficients[0], 1)
            self.assertEqual(len(entries), right.config.factor_base_size)
            result = right.run()
            self.assertEqual(result.status, "factored")
            self.assertEqual(result.factors[0] * result.factors[1], self.small)
            self.assert_relations(right, result)
        finally:
            left.close()
            right.close()

    def test_small_credit_every_gray_values_masks_and_guards(
        self,
    ):
        seen_raw = seen_kept = seen_rejected = 0
        word_guard, byte_guard = 2**32 - 1, 0xA5

        def check(owner, family, gray, *, raw_count=None):
            nonlocal seen_raw, seen_kept, seen_rejected
            ffi, lib = owner.ffi, owner.lib
            (a, b, _), entries = owner.debug_polynomial(family, gray)
            multiplier = owner.snapshot()["multiplier"]
            q2 = multiplier * owner.n % 8 == 1
            offsets = ffi.new("uint32_t[66]", [word_guard] * 66)
            credits = ffi.new("uint64_t[66]", [2**64 - 1] * 66)
            kept = ffi.new("uint32_t[66]", [word_guard] * 66)
            counts = ffi.new("uint32_t[4]", [word_guard] * 4)
            values = ffi.new("char[24608]")
            ffi.buffer(values)[:] = bytes([byte_guard]) * 24608
            buffers = (offsets, credits, kept, counts, values)
            before = [bytes(ffi.buffer(array)) for array in buffers]
            available = self.global_mode(owner)
            self.assertEqual(
                lib.nqs_debug_credit_batch(
                    owner.context,
                    family,
                    gray,
                    offsets + 1,
                    credits + 1,
                    kept + 1,
                    values + 16,
                    64,
                    24576,
                    counts + 1,
                    2,
                ),
                int(available),
            )
            if not available:
                self.assertEqual(
                    [bytes(ffi.buffer(array)) for array in buffers], before
                )
                return []
            raw, survivors = counts[1], counts[2]
            self.assertLessEqual(raw, 64)
            if raw_count is not None:
                self.assertEqual(raw, raw_count)
            self.assertEqual(counts[0], word_guard)
            self.assertEqual(counts[3], word_guard)
            raw_offsets = list(offsets)[1 : raw + 1]
            self.assertEqual(raw_offsets, sorted(set(raw_offsets)))
            expected_kept, expected_values = [], []
            for index, offset in enumerate(raw_offsets):
                x = offset - owner.config.blocks * 32768
                score = owner.config.threshold
                for p, r1, r2 in entries:
                    if p < owner.config.small_prime_cutoff or r1 == 2**32 - 1:
                        continue
                    if x % p in (r1, r2):
                        score = (score - round(log2(p))) % 256
                self.assertTrue(score & 128)
                credit = 256 - score + owner.config.threshold
                u = (2 if q2 else 1) * a * x + b
                norm = u * u - multiplier * owner.n
                denominator = a * (4 if q2 else 1)
                self.assertEqual(norm % denominator, 0)
                remaining = abs(norm // denominator)
                self.assertGreater(remaining, 0)
                for i, (p, _, _) in enumerate(entries):
                    if p >= owner.config.small_prime_cutoff and i != 0:
                        continue
                    while remaining % p == 0:
                        remaining //= p
                        credit += round(log2(p))
                self.assertEqual(credits[index + 1], credit)
                if credit >= (
                    owner.config.threshold + owner.manifest["small_credit"]
                ):
                    expected_kept.append(offset)
                    expected_values.append((remaining, u))
            self.assertEqual(list(kept)[1 : survivors + 1], expected_kept)
            self.assertEqual(survivors, len(expected_values))
            for i, expected in enumerate(expected_values):
                actual = tuple(
                    int(ffi.string(values + 16 + i * 384 + part * 192))
                    for part in (0, 1)
                )
                self.assertEqual(actual, expected)
            for array, used, marker in (
                (offsets, raw, word_guard),
                (credits, raw, 2**64 - 1),
                (kept, survivors, word_guard),
            ):
                self.assertEqual(array[0], marker)
                self.assertEqual(
                    list(array)[used + 1 :], [marker] * (65 - used)
                )
            self.assertEqual(
                bytes(ffi.buffer(values, 16)), bytes([byte_guard]) * 16
            )
            self.assertEqual(
                bytes(
                    ffi.buffer(
                        values + 16 + survivors * 384,
                        24592 - survivors * 384,
                    )
                ),
                bytes([byte_guard]) * (24592 - survivors * 384),
            )
            seen_raw += raw
            seen_kept += survivors
            seen_rejected += raw - survivors
            return raw_offsets

        for multiplier, cutoff, threshold in (
            (2, 256, 54),
            (5, 256, 54),
            (145, 2, 64),
        ):
            with self.owner(
                threads=1,
                factor_base_size=1024,
                multiplier=multiplier,
                small_prime_cutoff=cutoff,
                threshold=threshold,
            ) as owner:
                (a, _, _), entries = owner.debug_polynomial(7, 0)
                factor_count = sum(a % p == 0 for p, _, _ in entries)
                for gray in range(2 ** (factor_count - 1)):
                    check(owner, 7, gray)
                self.assertEqual(owner.snapshot()["reports"], 0)
                self.assertEqual(owner.snapshot()["rejected"], 0)
        boundary = (1, 2, 44)
        with self.owner(
            threads=1, factor_base_size=1024, multiplier=2, threshold=44
        ) as probe:
            if probe.manifest.get("a_pool_size") and self.global_mode(probe):
                boundary = None
                for family in range(16):
                    (a, _, _), entries = probe.debug_polynomial(family, 0)
                    factors = sum(a % p == 0 for p, _, _ in entries)
                    for gray in range(min(4, 2 ** (factors - 1))):
                        _, _, scores = self.expected_scores(
                            probe, family, gray
                        )
                        for threshold in range(40, 51):
                            raw = sum(
                                bool(((score + threshold - 44) % 256) & 128)
                                for score in scores
                            )
                            if raw == 64:
                                boundary = family, gray, threshold
                                break
                        if boundary is not None:
                            break
                    if boundary is not None:
                        break
                self.assertIsNotNone(
                    boundary, "bounded full-tile fixture not found"
                )
        family, gray, threshold = boundary
        with self.owner(
            threads=1, factor_base_size=1024, multiplier=2, threshold=threshold
        ) as owner:
            check(owner, family, gray, raw_count=64)
        with self.owner(
            threads=1, factor_base_size=1024, multiplier=2, threshold=127
        ) as owner:
            check(owner, 7, 0, raw_count=0)
        upper_offsets, wide_available = 0, False
        for multiplier in (2, 5, 145):
            with self.owner(
                n=N,
                threads=1,
                blocks=2,
                factor_base_size=8015,
                multiplier=multiplier,
                threshold=71,
            ) as owner:
                wide_available |= self.global_mode(owner)
                for gray in range(4):
                    upper_offsets += sum(
                        offset >= 65536 for offset in check(owner, 7, gray)
                    )
                self.assertEqual(owner.snapshot()["reports"], 0)
                self.assertEqual(owner.snapshot()["blocks"], 0)
        self.assertEqual(upper_offsets > 0, wide_available)
        self.assertGreater(seen_raw, 0)
        self.assertGreater(seen_kept, 0)
        if owner.manifest["small_credit"]:
            self.assertGreater(seen_rejected, 0)
        else:
            self.assertEqual(seen_rejected, 0)

    def test_wide_credit_actual_recovery_reuse_and_paid_interruption(self):
        for interrupted in (False, True):
            with self.owner(
                n=N,
                threads=1,
                blocks=2,
                multiplier=5,
                factor_base_size=8015,
                threshold=71,
                max_polynomials=8 if interrupted else 512,
                row_excess=4096,
            ) as owner:
                ffi, lib = owner.ffi, owner.lib
                self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
                positive = bool(owner.manifest["small_credit"])
                eligible = positive and self.global_mode(owner)
                if interrupted:
                    self.assertEqual(
                        bool(lib.nqs_debug_stop_credit(owner.context, 1)),
                        positive,
                    )
                result = owner.run()
                credit = ffi.new("uint64_t[3]")
                audit = ffi.new("uint64_t[4]")
                self.assertTrue(
                    lib.nqs_debug_credit_counts(owner.context, credit, 3)
                )
                self.assertTrue(
                    lib.nqs_debug_recovery_counts(owner.context, audit, 4)
                )
                self.assertEqual(result.stats["verification_failures"], 0)
                if interrupted and eligible:
                    self.assertEqual(result.status, "cancelled")
                    self.assertEqual(credit[0], 1)
                    self.assertEqual(credit[2], 0)
                    self.assertEqual(audit[0], 0)
                    self.assertEqual(result.stats["relations"], 0)
                    self.assertEqual(result.stats["blocks"], 4)
                    self.assertEqual(result.stats["positions"], 131072)
                    self.assertGreater(result.stats["reports"], 0)
                    continue

                self.assertEqual(result.status, "exhausted")
                self.assertEqual(
                    result.stats["polynomials"], 8 if interrupted else 512
                )
                self.assertEqual(
                    result.stats["blocks"], 4 * result.stats["polynomials"]
                )
                self.assertEqual(audit[0] + credit[1], result.stats["reports"])
                if eligible:
                    self.assertGreater(credit[0], 0)
                    self.assertGreater(credit[1], 0)
                elif positive:
                    self.assertEqual(list(credit)[:2], [0, 0])
                else:
                    self.assertEqual(list(credit), [0, 0, 0])
                if positive:
                    self.assertEqual(
                        credit[0] + credit[2], result.stats["reports"]
                    )
                self.assertGreater(audit[0], 0)
                self.assert_relations(owner, result)

    def test_small_credit_retained_reports_execute_medium_recovery_once(self):
        with self.owner(
            threads=1,
            multiplier=2,
            factor_base_size=1024,
            threshold=54,
            max_polynomials=8,
            row_excess=4096,
        ) as owner:
            _, entries = owner.debug_polynomial(0, 0)
            span = sum(256 <= p < 32768 for p, _, _ in entries)
            ffi, lib = owner.ffi, owner.lib
            self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
            result = owner.run()
            self.assertEqual(result.stats["polynomials"], 8)
            flow = ffi.new("uint64_t[4]")
            credit = ffi.new("uint64_t[3]")
            audit = ffi.new("uint64_t[4]")
            resieve = ffi.new("uint64_t[2]")
            self.assertTrue(lib.nqs_debug_flow_counts(owner.context, flow, 4))
            self.assertTrue(
                lib.nqs_debug_credit_counts(owner.context, credit, 3)
            )
            self.assertTrue(
                lib.nqs_debug_recovery_counts(owner.context, audit, 4)
            )
            self.assertTrue(
                lib.nqs_debug_resieve_counts(owner.context, resieve, 2)
            )
            self.assertEqual(list(flow), [8, 8, 0, 0])
            if owner.manifest["small_credit"]:
                self.assertEqual(credit[0], result.stats["reports"])
                self.assertGreater(credit[1], 0)
                self.assertEqual(credit[2], 0)
            else:
                self.assertEqual(list(credit), [0, 0, 0])
            survivors = result.stats["reports"] - credit[1]
            self.assertGreater(survivors, 0)
            self.assertEqual(audit[0], survivors)
            if owner.manifest["report_resieve"]:
                vectors = span // 4 if owner.manifest["neon"] else 0
                self.assertEqual(
                    list(resieve),
                    [vectors * survivors, (span - 4 * vectors) * survivors],
                )
            self.assertEqual(result.stats["verification_failures"], 0)
            self.assert_relations(owner, result)

    def test_small_credit_actual_execution_stop_and_uncharged_refusal(self):
        with self.owner(
            threads=1,
            multiplier=2,
            factor_base_size=1024,
            threshold=54,
            max_polynomials=64,
            row_excess=4096,
        ) as owner:
            ffi, lib = owner.ffi, owner.lib
            arrays = [
                ffi.new("uint32_t[64]"),
                ffi.new("uint64_t[64]"),
                ffi.new("uint32_t[64]"),
                ffi.new("char[24576]"),
                ffi.new("uint32_t[2]"),
            ]
            offsets, credits, kept, values, counts = arrays
            for defect in ("capacity", "values", "counts", "alias", "gray"):
                before = [bytes(ffi.buffer(array)) for array in arrays]
                self.assertFalse(
                    lib.nqs_debug_credit_batch(
                        owner.context,
                        7,
                        2**19 if defect == "gray" else 0,
                        offsets,
                        credits,
                        offsets if defect == "alias" else kept,
                        values,
                        63 if defect == "capacity" else 64,
                        24575 if defect == "values" else 24576,
                        counts,
                        1 if defect == "counts" else 2,
                    )
                )
                self.assertEqual(
                    [bytes(ffi.buffer(array)) for array in arrays], before
                )
            self.assertEqual(owner.snapshot()["reports"], 0)
            self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
            counters = ffi.new("uint64_t[3]")
            enabled = bool(owner.manifest["small_credit"])
            self.assertEqual(
                bool(lib.nqs_debug_stop_credit(owner.context, 1)), enabled
            )
            result = owner.run()
            self.assertTrue(
                lib.nqs_debug_credit_counts(owner.context, counters, 3)
            )
            if enabled:
                self.assertEqual(result.status, "cancelled")
                self.assertEqual(counters[0], 1)
                self.assertEqual(result.stats["relations"], 0)
                self.assertGreater(result.stats["reports"], 0)
                self.assertEqual(result.stats["blocks"], 2)
                self.assertEqual(result.stats["positions"], 65536)
                self.assertFalse(lib.nqs_debug_stop_credit(owner.context, 0))
            else:
                self.assertEqual(list(counters), [0, 0, 0])
            self.assertEqual(result.stats["verification_failures"], 0)
        owner.close()

    def test_zero_norm_report_is_omitted_without_partial_outputs(self):
        root = (1 << 61) - 1
        with self.owner(
            n=root * root,
            threads=1,
            multiplier=1,
            blocks=1,
            factor_base_size=1024,
        ) as owner:
            ffi, lib = owner.ffi, owner.lib
            (a, _, _), entries = owner.debug_polynomial(7, 0)
            factors = sum(a % p == 0 for p, _, _ in entries)
            found = False
            for gray in range(2 ** (factors - 1)):
                (a, b, c), _ = owner.debug_polynomial(7, gray)
                for target in (root, -root):
                    if (target - b) % (2 * a):
                        continue
                    x = (target - b) // (2 * a)
                    if not -32768 <= x < 32768:
                        continue
                    self.assertEqual((a * x + b) * x + c, 0)
                    records = ffi.new("nqs_factor[96]")
                    count = ffi.new("uint32_t *", 0xDEADBEEF)
                    remaining = ffi.new("char[192]")
                    ffi.buffer(remaining)[:] = bytes([0xA5]) * 192
                    counters = ffi.new("uint64_t[2]", [2**64 - 1] * 2)
                    arrays = (records, count, remaining, counters)
                    before = [bytes(ffi.buffer(array)) for array in arrays]
                    self.assertFalse(
                        lib.nqs_debug_report_resieve(
                            owner.context,
                            7,
                            gray,
                            x + 32768,
                            records,
                            96,
                            count,
                            remaining,
                            192,
                            counters,
                            2,
                        )
                    )
                    self.assertEqual(
                        [bytes(ffi.buffer(array)) for array in arrays], before
                    )
                    found = True
            self.assertTrue(found)
            self.assertEqual(owner.snapshot()["reports"], 0)
            self.assertEqual(owner.snapshot()["positions"], 0)

    def test_report_resieve_matches_exact_polynomials_and_prime_powers(self):
        fixtures = ((2, 256, 1024), (5, 2, 1027), (145, 256, 1026))
        for multiplier, cutoff, size in fixtures:
            with self.owner(
                n=N,
                threads=1,
                multiplier=multiplier,
                small_prime_cutoff=cutoff,
                factor_base_size=size,
            ) as owner:
                lib = owner.lib
                self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
                (a, _, _), entries = owner.debug_polynomial(7, 0)
                factors = sum(a % p == 0 for p, _, _ in entries)
                for gray in range(2 ** (factors - 1)):
                    coefficients, entries = owner.debug_polynomial(7, gray)
                    offsets = (0, 65535, gray * 104729 % 65536)
                    self.report_resieve_oracle(
                        owner, gray, coefficients, entries, offsets
                    )
                self.assertEqual(owner.snapshot()["positions"], 0)

        # Full production-sized ranges exercise the final prime below32768,
        # vector tails and both halves of the translated global interval.
        with self.owner(n=N, threads=1, factor_base_size=4096) as owner:
            self.assertTrue(
                owner.lib.nqs_debug_audit_recovery(owner.context, 1)
            )
            for gray in (0, 1, 3):
                coefficients, entries = owner.debug_polynomial(7, gray)
                self.report_resieve_oracle(
                    owner,
                    gray,
                    coefficients,
                    entries,
                    (0, 1, 32767, 32768, 65534, 65535),
                )

    def report_resieve_oracle(
        self, owner, gray, coefficients, entries, offsets, *, wide=False
    ):
        ffi, lib = owner.ffi, owner.lib
        resieve = (
            lib.nqs_debug_report_resieve_wide
            if wide
            else lib.nqs_debug_report_resieve
        )
        a, b, c = coefficients
        # Automatic multiplier selection is recorded in the native snapshot.
        q2 = owner.snapshot()["multiplier"] * owner.n % 8 == 1
        cutoff = owner.config.small_prime_cutoff
        eligible = [
            (i, p)
            for i, (p, _, _) in enumerate(entries)
            if cutoff <= p < 32768 and p != 2 and a % p
        ]
        span = sum(cutoff <= p < 32768 for p, _, _ in entries)
        neon = owner.manifest["neon"]
        expected_groups = (span // 4, span % 4) if neon else (0, span)
        marker = 0xA5A5A5A5
        for offset in offsets:
            x = offset - owner.config.blocks * 32768
            remaining = abs((a * x + (b if q2 else 2 * b)) * x + c)
            self.assertGreater(remaining, 0)
            expected = []
            for i, p in eligible:
                exponent = 0
                while remaining % p == 0:
                    remaining //= p
                    exponent += 1
                if exponent:
                    expected.append((i, exponent))
            output = ffi.new("nqs_factor[98]")
            for item in output:
                item.index = item.exponent = marker
            count = ffi.new("uint32_t *")
            value = ffi.new("char[192]")
            groups = ffi.new("uint64_t[2]")
            self.assertTrue(
                resieve(
                    owner.context,
                    7,
                    gray,
                    offset,
                    output,
                    96,
                    count,
                    value,
                    192,
                    groups,
                    2,
                ),
                (gray, offset),
            )
            self.assertEqual(
                [
                    (output[i].index, output[i].exponent)
                    for i in range(count[0])
                ],
                expected,
            )
            self.assertEqual(int(ffi.string(value)), remaining)
            self.assertEqual(tuple(groups), expected_groups)
            self.assertTrue(
                all(
                    item.index == item.exponent == marker
                    for item in list(output)[count[0] :]
                )
            )
            limit = 2 * owner.config.blocks * 32768 if wide else 65536
            for bad_offset, capacity in ((limit, 96), (offset, 95)):
                self.assertFalse(
                    resieve(
                        owner.context,
                        7,
                        gray,
                        bad_offset,
                        output,
                        capacity,
                        count,
                        value,
                        192,
                        groups,
                        2,
                    )
                )
                self.assertEqual(count[0], len(expected))

    def test_report_resieve_actual_execution_and_retained_fallbacks(self):
        for blocks, threshold, polynomials, size in (
            (1, 71, 32, 8015),
            (2, 71, 32, 1024),
            (2, 71, 32, 4096),
            (1, 1, 1, 1024),
        ):
            with self.owner(
                n=N,
                threads=1,
                blocks=blocks,
                threshold=threshold,
                max_polynomials=polynomials,
                factor_base_size=size,
                row_excess=4096,
            ) as owner:
                ffi, lib = owner.ffi, owner.lib
                self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
                result = owner.run()
                self.assertEqual(result.stats["verification_failures"], 0)
                self.assert_relations(owner, result)
                counts = ffi.new("uint64_t[2]")
                self.assertTrue(
                    lib.nqs_debug_resieve_counts(
                        owner.context,
                        counts,
                        2,
                    )
                )
                active = owner.manifest["report_resieve"] and self.global_mode(
                    owner
                )
                active = active and threshold == 71
                if active:
                    self.assertGreater(sum(counts), 0)
                    if owner.manifest["neon"]:
                        self.assertGreater(counts[0], 0)
                    else:
                        self.assertEqual(counts[0], 0)
                else:
                    self.assertEqual(tuple(counts), (0, 0))

    def test_report_resieve_injected_stop_discards_partial_recovery(self):
        for groups in (1, 17):
            with self.owner(n=N, threads=1, max_polynomials=128) as owner:
                ffi, lib = owner.ffi, owner.lib
                self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
                selected = owner.manifest["report_resieve"]
                self.assertEqual(
                    bool(
                        lib.nqs_debug_stop_resieve(
                            owner.context,
                            groups,
                        )
                    ),
                    selected,
                )
                if not selected:
                    continue
                # A changed family can begin with empty or fully rejected
                # sparse reports. Derive the first recovery site independently.
                expected_polynomials = 0
                family = gray = 0
                for _ in range(128):
                    coefficients, entries, scores = self.expected_scores(
                        owner, family, gray
                    )
                    expected_polynomials += 1
                    raw = sum(bool(score & 128) for score in scores)
                    survivors = self.expected_sparse_survivors(
                        owner, coefficients, entries, scores
                    )
                    if 0 < raw <= 64 and survivors:
                        break
                    factors = sum(
                        coefficients[0] % p == 0 for p, _, _ in entries
                    )
                    gray += 1
                    if gray == 2 ** (factors - 1):
                        family += 1
                        gray = 0
                else:
                    self.fail("bounded recovery-stop fixture not found")
                result = owner.run()
                self.assertEqual(result.status, "cancelled")
                self.assertEqual(
                    result.stats["polynomials"], expected_polynomials
                )
                self.assertEqual(
                    result.stats["blocks"], 2 * expected_polynomials
                )
                self.assertEqual(result.stats["relations"], 0)
                counts = ffi.new("uint64_t[2]")
                self.assertTrue(
                    lib.nqs_debug_resieve_counts(
                        owner.context,
                        counts,
                        2,
                    )
                )
                self.assertEqual(sum(counts), groups)
                with self.assertRaises(RuntimeError):
                    owner.run()

    def test_sparse_hit_compare_expanded_membership_and_refusals(self):
        from random import Random

        with self.owner() as owner:
            ffi, lib = owner.ffi, owner.lib
            random = Random(668)
            for bits in (16, 17, 18):
                mask = (1 << bits) - 1
                for count in range(257):
                    reports = count % 5
                    words = [random.getrandbits(32) for _ in range(count + 4)]
                    offsets = [
                        random.randrange(mask + 1) for _ in range(reports)
                    ]
                    if count and reports and count % 3 == 0:
                        offsets[0] = words[count - 1] & mask
                    hits = ffi.new("uint32_t[]", words)
                    selected = ffi.new(
                        "uint32_t[4]", offsets + [0] * (4 - reports)
                    )
                    result = lib.nqs_debug_sparse_hit_filter(
                        hits, count, count + 3, selected, reports, bits
                    )
                    expanded = (count + 3) & ~3
                    expected = any(
                        (word & mask) in offsets for word in words[:expanded]
                    )
                    actual = any(
                        (word & mask) in offsets for word in words[:count]
                    )
                    self.assertEqual(result, 1 + expected)
                    if actual:
                        self.assertEqual(result, 2)
            # A following word may keep an extra group. The positive recovery
            # loop still checks the actual membership bitmap and group end.
            hits = ffi.new("uint32_t[4]", [5, 7, 11, 13])
            selected = ffi.new("uint32_t[4]", [7, 0, 0, 0])
            self.assertEqual(
                lib.nqs_debug_sparse_hit_filter(hits, 1, 4, selected, 1, 16), 2
            )
            bitmap = ffi.new("uint64_t[1]", [0])
            self.assertEqual(
                lib.nqs_debug_group_hit_filter(hits, 1, bitmap, 1, 16), 1
            )
            for count, slots, reports, bits in (
                (257, 260, 1, 16),
                (1, 3, 1, 16),
                (1, 261, 1, 16),
                (1, 4, 5, 16),
                (1, 4, 1, 15),
                (1, 4, 1, 19),
            ):
                self.assertFalse(
                    lib.nqs_debug_sparse_hit_filter(
                        hits, count, slots, selected, reports, bits
                    )
                )
            selected[0] = 1 << 16
            self.assertFalse(
                lib.nqs_debug_sparse_hit_filter(hits, 1, 4, selected, 1, 16)
            )
            self.assertFalse(
                lib.nqs_debug_sparse_hit_filter(
                    ffi.NULL, 1, 4, selected, 1, 16
                )
            )

    def test_sparse_hit_compare_executes_with_exact_full_recovery(self):
        values = [
            int(
                "5217970015041569932668280769025232153490"
                "8547676967183606465688133194424427499101"
            ),
            int(
                "295126039218999126112303116838260462385902378522"
                "473820523384764385512212559047426101892383"
            ),
        ]
        for number in values:
            with self.owner(n=number, threads=1, max_polynomials=64) as owner:
                ffi, lib = owner.ffi, owner.lib
                counts = ffi.new("uint64_t[2]", [71, 73])
                self.assertFalse(
                    lib.nqs_debug_sparse_hit_counts(owner.context, counts, 2)
                )
                self.assertTrue(lib.nqs_debug_audit_recovery(owner.context, 1))
                self.assertFalse(
                    lib.nqs_debug_sparse_hit_counts(owner.context, counts, 1)
                )
                self.assertEqual(list(counts), [71, 73])
                result = owner.run()
                self.assertEqual(result.status, "exhausted")
                self.assertEqual(result.stats["polynomials"], 64)
                self.assertEqual(result.stats["verification_failures"], 0)
                self.assert_relations(owner, result)
                self.assertTrue(
                    lib.nqs_debug_sparse_hit_counts(owner.context, counts, 2)
                )
                enabled = bool(
                    owner.manifest.get("sparse_hit_compare")
                    and owner.manifest["neon"]
                )
                self.assertEqual(counts[0], enabled)
                if enabled and self.global_mode(owner):
                    self.assertGreater(counts[1], 0)
                else:
                    self.assertEqual(counts[1], 0)

    def test_word_remainders_and_exports_across_u192_domain(self):
        from random import Random

        random = Random(7092026)
        moduli = [
            2,
            3,
            4,
            5,
            256,
            65535,
            65537,
            2000000,
            2**31 - 1,
            2**31,
            2**32 - 5,
            2**32 - 1,
        ]
        moduli += [random.randrange(2, 2**32) for _ in range(24)]
        values = [
            0,
            1,
            2**64 - 1,
            2**64,
            2**128 - 1,
            2**128,
            2**160 - 1,
            2**160,
            2**160 + 1,
            2**191,
            2**192 - 1,
        ]
        values += [random.getrandbits(192) for _ in range(32)]
        mask = 2**64 - 1
        with self.owner(threads=1, factor_base_size=128) as owner:
            ffi, lib = owner.ffi, owner.lib
            output = ffi.new("uint32_t[3]", [123, 456, 789])
            for modulus in moduli:
                for value in values + [modulus - 1, modulus, modulus**2 - 1]:
                    self.assertTrue(
                        lib.nqs_debug_word_remainder192(
                            value & mask,
                            (value >> 64) & mask,
                            value >> 128,
                            modulus,
                            output + 1,
                        )
                    )
                    self.assertEqual(list(output), [123, value % modulus, 789])
            output[1] = 456
            for modulus in (0, 1):
                self.assertFalse(
                    lib.nqs_debug_word_remainder192(
                        1,
                        2,
                        3,
                        modulus,
                        output + 1,
                    )
                )
                self.assertEqual(list(output), [123, 456, 789])
            self.assertFalse(
                lib.nqs_debug_word_remainder192(
                    1,
                    2,
                    3,
                    7,
                    ffi.NULL,
                )
            )
            for value in values:
                words = ffi.new("uint64_t[5]", [mask] * 5)
                self.assertTrue(
                    lib.nqs_debug_word_export192(
                        str(value).encode(),
                        words + 1,
                        3,
                    )
                )
                self.assertEqual(
                    list(words),
                    [
                        mask,
                        value & mask,
                        (value >> 64) & mask,
                        value >> 128,
                        mask,
                    ],
                )
            words = ffi.new("uint64_t[5]", [mask] * 5)
            for decimal in (b"-1", str(2**192).encode(), b"", b"1x", b"+1"):
                self.assertFalse(
                    lib.nqs_debug_word_export192(decimal, words + 1, 3)
                )
                self.assertEqual(list(words), [mask] * 5)
            self.assertFalse(lib.nqs_debug_word_export192(b"1", words + 1, 2))
            self.assertFalse(
                lib.nqs_debug_word_export192(ffi.NULL, words + 1, 3)
            )
            self.assertFalse(lib.nqs_debug_word_export192(b"1", ffi.NULL, 3))
            self.assertEqual(list(words), [mask] * 5)

    def test_wide_word_family_every_gray_against_gmp_and_python(self):
        import json

        directory = Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"])
        manifest = json.loads((directory / "manifest.json").read_text())
        if not manifest.get("wide_word_roots"):
            self.skipTest("explicit three-word family path not selected")
        corpus = Path(__file__).resolve().parents[1] / (
            "benchmarks/inputs/corpora/native_siqs_90_training.json"
        )
        number = json.loads(corpus.read_text())["fixtures"][0]["n"]
        settings = dict(
            n=number,
            threads=1,
            multiplier=7,
            blocks=3,
            factor_base_size=2048,
            max_polynomials=16,
        )
        with self.owner(**settings) as word, self.owner(**settings) as gmp:
            self.assertTrue(word.lib.nqs_debug_word_mode(word.context, 0))
            self.assertTrue(gmp.lib.nqs_debug_word_mode(gmp.context, 1))
            (a, _, _), entries = word.debug_polynomial(7, 0)
            self.assertGreater(a.bit_length(), 128)
            self.assertLessEqual(a.bit_length(), 192)
            q2 = 7 * number % 8 == 1
            square_roots = {
                p: modular_square_roots(7 * number, p)
                for p, _, _ in entries
                if p != 2 and a % p
            }
            inverses = {
                p: pow((2 if q2 else 1) * a, -1, p) for p in square_roots
            }
            factors = sum(a % p == 0 for p, _, _ in entries)
            for gray in range(2 ** (factors - 1)):
                coefficients, actual = word.debug_polynomial(7, gray)
                self.assertEqual(
                    (coefficients, actual), gmp.debug_polynomial(7, gray)
                )
                actual_a, b, c = coefficients
                self.assertEqual(actual_a, a)
                self.assertEqual(b * b - 7 * number, (4 if q2 else 1) * a * c)
                for p, first, second in actual:
                    if p == 2 or a % p == 0:
                        self.assertEqual((first, second), (2**32 - 1,) * 2)
                    else:
                        expected = {
                            (root - b) * inverses[p] % p
                            for root in square_roots[p]
                        }
                        self.assertEqual({first, second}, expected, (gray, p))
            counts = word.ffi.new("uint64_t[2]")
            self.assertTrue(
                word.lib.nqs_debug_word_counts(word.context, counts, 2)
            )
            self.assertGreater(counts[0], 0)
            self.assertEqual(counts[1], 0)
            before = counts[0]
            result = word.run()
            self.assertEqual(result.status, "exhausted")
            self.assertEqual(result.stats["polynomials"], 16)
            self.assertEqual(result.stats["verification_failures"], 0)
            self.assertTrue(
                word.lib.nqs_debug_word_counts(word.context, counts, 2)
            )
            self.assertGreater(counts[0], before)
            self.assertEqual(counts[1], 0)
            forced = gmp.ffi.new("uint64_t[2]")
            self.assertTrue(
                gmp.lib.nqs_debug_word_counts(gmp.context, forced, 2)
            )
            self.assertEqual(forced[0], 0)
            self.assertGreater(forced[1], 0)
            self.assert_relations(word, result)

    def test_word_remainders_match_python_across_the_u128_domain(self):
        from random import Random

        random = Random(281474976710677)
        moduli = [
            2,
            3,
            4,
            5,
            7,
            256,
            65535,
            65536,
            65537,
            2000000,
            2**31 - 1,
            2**31,
            2**32 - 5,
            2**32 - 1,
        ] + [random.randrange(2, 2**32) for _ in range(32)]
        with self.owner(threads=1, factor_base_size=1024) as owner:
            ffi, lib = owner.ffi, owner.lib
            output = ffi.new("uint32_t[3]", [123, 456, 789])
            for p in moduli:
                values = [
                    0,
                    1,
                    p - 1,
                    p,
                    p + 1,
                    p * p - 1,
                    p * p,
                    2**64 - 1,
                    2**64,
                    2**64 + 1,
                    2**127 - 1,
                    2**127,
                    2**128 - 1,
                ] + [random.getrandbits(128) for _ in range(32)]
                for value in values:
                    self.assertTrue(
                        lib.nqs_debug_word_remainder(
                            value % 2**64, value >> 64, p, output + 1
                        )
                    )
                    self.assertEqual(output[1], value % p, (value, p))
                    self.assertEqual((output[0], output[2]), (123, 789))
            before = list(output)
            for p in (0, 1):
                self.assertFalse(
                    lib.nqs_debug_word_remainder(1, 2, p, output + 1)
                )
                self.assertEqual(list(output), before)
            self.assertFalse(lib.nqs_debug_word_remainder(1, 2, 3, ffi.NULL))

    def test_word_exports_check_sign_width_aliases_and_output_guards(self):
        with self.owner(threads=1, factor_base_size=1024) as owner:
            ffi, lib = owner.ffi, owner.lib
            output = ffi.new("uint64_t[4]", [123, 456, 789, 987])
            for value in (0, 1, 2**64 - 1, 2**64, 2**127, 2**128 - 1):
                self.assertTrue(
                    lib.nqs_debug_word_export(
                        str(value).encode(), output + 1, output + 2
                    )
                )
                self.assertEqual(output[1] + 2**64 * output[2], value)
                self.assertEqual((output[0], output[3]), (123, 987))
            before = list(output)
            for text in (
                b"",
                b"-",
                b"-1",
                b"1 2",
                b"+1",
                b"x",
                b"0x10",
                str(2**128).encode(),
                b"9" * 193,
            ):
                self.assertFalse(
                    lib.nqs_debug_word_export(text, output + 1, output + 2)
                )
                self.assertEqual(list(output), before)
            for low, high in (
                (ffi.NULL, output + 2),
                (output + 1, ffi.NULL),
                (output + 1, output + 1),
                (
                    output + 1,
                    ffi.cast("uint64_t *", ffi.cast("char *", output + 1) + 4),
                ),
            ):
                self.assertFalse(lib.nqs_debug_word_export(b"1", low, high))
                self.assertEqual(list(output), before)
            self.assertFalse(
                lib.nqs_debug_word_export(ffi.NULL, output + 1, output + 2)
            )
            self.assertEqual(list(output), before)

    def test_word_and_forced_gmp_families_match_every_gray_and_score_byte(
        self,
    ):
        for multiplier, blocks in ((2, 1), (5, 2), (145, 1)):
            config = dict(
                threads=1,
                multiplier=multiplier,
                blocks=blocks,
                factor_base_size=4096,
            )
            with self.owner(**config) as word, self.owner(**config) as gmp:
                if not word.manifest["word_roots"]:
                    self.assertFalse(
                        word.lib.nqs_debug_word_mode(word.context, 0)
                    )
                    continue
                self.assertTrue(word.lib.nqs_debug_word_mode(word.context, 0))
                self.assertTrue(gmp.lib.nqs_debug_word_mode(gmp.context, 1))
                self.assertFalse(word.lib.nqs_debug_word_mode(word.context, 2))
                (a, _, _), entries = word.debug_polynomial(7, 0)
                factors = sum(a % p == 0 for p, _, _ in entries)
                counts = word.ffi.new("uint64_t[2]")
                for gray in range(2 ** (factors - 1)):
                    self.assertEqual(
                        word.debug_polynomial(7, gray),
                        gmp.debug_polynomial(7, gray),
                    )
                    for block in range(2 * blocks):
                        scores = []
                        for owner in (word, gmp):
                            output = owner.ffi.new("uint8_t[32768]")
                            self.assertTrue(
                                owner.lib.nqs_debug_sieve_block(
                                    owner.context,
                                    7,
                                    gray,
                                    block,
                                    output,
                                    32768,
                                )
                            )
                            scores.append(bytes(owner.ffi.buffer(output)))
                        self.assertEqual(*scores)
                for owner, index in ((word, 0), (gmp, 1)):
                    counters = owner.ffi.new("uint64_t[2]")
                    self.assertTrue(
                        owner.lib.nqs_debug_word_counts(
                            owner.context, counters, 2
                        )
                    )
                    self.assertGreater(counters[index], 0)
                    self.assertEqual(counters[1 - index], 0)
                    self.assertEqual(owner.snapshot()["polynomials"], 0)
                self.assertFalse(
                    word.lib.nqs_debug_word_counts(word.context, counts, 1)
                )

    def test_word_family_observer_covers_production_and_lifecycle(self):
        for force_gmp in (0, 1):
            with self.owner(
                threads=1,
                factor_base_size=1024,
                max_polynomials=8,
                row_excess=4096,
            ) as owner:
                ffi, lib = owner.ffi, owner.lib
                enabled = bool(owner.manifest["word_roots"])
                counts = ffi.new("uint64_t[2]")
                self.assertTrue(
                    lib.nqs_debug_word_counts(owner.context, counts, 2)
                )
                self.assertEqual(list(counts), [0, 0])
                self.assertEqual(
                    bool(lib.nqs_debug_word_mode(owner.context, force_gmp)),
                    enabled,
                )
                result = owner.run()
                self.assertEqual(result.status, "exhausted")
                self.assertEqual(result.stats["polynomials"], 8)
                self.assertEqual(result.stats["verification_failures"], 0)
                self.assertFalse(lib.nqs_debug_word_mode(owner.context, 0))
                self.assertTrue(
                    lib.nqs_debug_word_counts(owner.context, counts, 2)
                )
                expected = [0, 0]
                if enabled:
                    expected[force_gmp] = result.stats["families"]
                    self.assertGreater(expected[force_gmp], 0)
                self.assertEqual(list(counts), expected)
                self.assert_relations(owner, result)
                self.assertFalse(lib.nqs_debug_word_mode(ffi.NULL, 0))
                self.assertFalse(
                    lib.nqs_debug_word_counts(ffi.NULL, counts, 2)
                )
            owner.close()
            with self.assertRaises(RuntimeError):
                owner.debug_polynomial(7, 0)

    def test_exact_registered_reciprocal_domain(self):
        with self.owner(threads=1) as owner:
            for index in range(owner.config.factor_base_size):
                p = owner.lib.nqs_prime(owner.context, index)
                for value in (0, 1, p - 1, p, p + 1, 32767):
                    actual = owner.lib.nqs_debug_mod32(
                        owner.context, index, value
                    )
                    expected = value % p if p < 8192 else 2**32 - 1
                    self.assertEqual(actual, expected, (p, value))
                for value in (32768, 65534, 65535):
                    actual = owner.lib.nqs_debug_mod32_global(
                        owner.context, index, value
                    )
                    expected = value % p if p < 8192 else 2**32 - 1
                    self.assertEqual(actual, expected, (p, value))
            self.assertEqual(
                owner.lib.nqs_debug_mod32(owner.context, 0, 32768), 2**32 - 1
            )

    def test_reference_factor_base_dimensions(self):
        cases = (
            (
                184588327429134665274371130716524279307810464092225802093243,
                67,
                5728,
                121547,
            ),
            (N, 2, 8016, 177257),
            (
                0xA90055DBBC76580214B58C6DD03EFED79431286F267FD23D4D2C7B6659,
                145,
                8016,
                176741,
            ),
        )
        for n, multiplier, columns, pmax in cases:
            with self.owner(n=n, threads=1, multiplier=multiplier) as owner:
                self.assertEqual(owner.config.factor_base_size + 1, columns)
                self.assertEqual(owner.snapshot()["pmax"], pmax)
                self.assertEqual(
                    owner.config.factor_base_size
                    + 1
                    + owner.config.row_excess,
                    columns + 64,
                )

    def test_diagnostic_workers_release_and_cancel_cleanly(self):
        from v2.execution.budget import Budget, BudgetExhaustedError

        for cancelled in (False, True):
            with self.owner(threads=2, max_polynomials=1) as owner:
                self.assertTrue(
                    owner.lib.nqs_debug_hold_workers(owner.context, 1)
                )
                observed = []

                def observe():
                    if not owner.snapshot()["workers_parked"]:
                        return False
                    observed.append(True)
                    self.assertFalse(
                        owner.lib.nqs_debug_hold_workers(owner.context, 1)
                    )
                    if not cancelled:
                        self.assertTrue(
                            owner.lib.nqs_debug_hold_workers(owner.context, 0)
                        )
                    return cancelled

                with Budget(seconds=5, cancelled=observe) as budget:
                    if cancelled:
                        with self.assertRaises(BudgetExhaustedError):
                            owner.run(budget=budget)
                    else:
                        result = owner.run(budget=budget)
                        self.assertIn(result.status, ("factored", "exhausted"))
                self.assertTrue(observed)
                self.assertEqual(owner.snapshot()["workers_active"], 0)
                self.assertEqual(owner.snapshot()["workers_parked"], 0)

    def test_dense_parallel_publication_stops_at_the_row_target(self):
        from v2.execution.budget import Budget, BudgetExhaustedError

        with self.owner(
            threads=4,
            threshold=1,
            factor_base_size=512,
            max_polynomials=1024,
            row_excess=1,
        ) as owner:
            self.assertTrue(owner.lib.nqs_debug_hold_workers(owner.context, 1))

            def stop():
                return owner.snapshot()["workers_parked"] == 4

            with Budget(
                seconds=10, cpu_seconds=40, rss_bytes=2**31, cancelled=stop
            ) as budget:
                with self.assertRaises(BudgetExhaustedError):
                    owner.run(budget=budget)
            stats = owner.snapshot()
            target = (
                owner.config.factor_base_size + 1 + owner.config.row_excess
            )
            self.assertEqual(stats["cycles"], target)
            self.assertEqual(stats["verification_failures"], 0)
            self.assertEqual(stats["workers_active"], 0)
            self.assertEqual(stats["workers_parked"], 0)


if __name__ == "__main__":
    unittest.main()
