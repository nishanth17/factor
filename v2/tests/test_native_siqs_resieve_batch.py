"""Private native mask/division admission with independent integer oracles."""

import math
import os
import unittest

FIXTURE = os.environ.get("FACTOR_NATIVE_SIQS_RESIEVE_FIXTURE")
PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)


@unittest.skipUnless(FIXTURE, "optional native resieve fixture not built")
class BatchedResieveTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import cffi

        cls.ffi = cffi.FFI()
        cls.ffi.cdef(
            "int nqs_fixture_resieve("
            "const uint32_t *, const char *, uint32_t, uint32_t, "
            "const uint32_t *, const uint32_t *, const uint32_t *, uint64_t, "
            "uint32_t, uint32_t, uint32_t *, char *, uint64_t *);"
        )
        cls.lib = cls.ffi.dlopen(FIXTURE)

    def run_case(
        self,
        offsets,
        *,
        first=None,
        second=None,
        shifts=None,
        norms=None,
        kept=2**64 - 1,
        query_stop=0,
        division_stop=0,
        prime_count=4,
        declared_count=None,
        declared_primes=None,
        raw_norms=None,
    ):
        ffi = self.ffi
        count = len(offsets)
        first = [0] * prime_count if first is None else first
        second = [1] * prime_count if second is None else second
        shifts = [0] * prime_count if shifts is None else shifts
        norms = (
            [offset * (offset - 1) + 1155 for offset in offsets]
            if norms is None
            else norms
        )
        encoded = b"".join(
            str(value).encode().ljust(128, b"\0") for value in norms
        )
        if raw_norms is not None:
            encoded = raw_norms
        arrays = [
            ffi.new("uint32_t[]", values)
            for values in (offsets or [0], first, second, shifts)
        ]
        text = ffi.new("char[]", encoded)
        exponents = ffi.new(
            "uint32_t[]", [0xA5A5A5A5] * max(1, prime_count * count)
        )
        remaining = ffi.new("char[]", b"z" * max(1, 128 * count))
        counts = ffi.new("uint64_t[]", [0xDEADBEEF] * 9)
        inputs = [bytes(ffi.buffer(value)) for value in [*arrays, text]]
        outputs = [
            bytes(ffi.buffer(value)) for value in (exponents, remaining)
        ]
        result = self.lib.nqs_fixture_resieve(
            arrays[0],
            text,
            count if declared_count is None else declared_count,
            prime_count if declared_primes is None else declared_primes,
            arrays[1],
            arrays[2],
            arrays[3],
            kept,
            query_stop,
            division_stop,
            exponents,
            remaining,
            counts,
        )
        self.assertEqual(
            inputs, [bytes(ffi.buffer(value)) for value in [*arrays, text]]
        )
        if result != 1:
            self.assertEqual(
                outputs,
                [bytes(ffi.buffer(value)) for value in (exponents, remaining)],
            )
        return (
            result,
            list(counts),
            list(exponents)[: prime_count * count],
            [
                int(ffi.string(remaining + 128 * index))
                for index in range(count)
            ]
            if result == 1
            else None,
        )

    def assert_complete_case(self, offsets, **options):
        result, counts, exponents, remaining = self.run_case(
            offsets, **options
        )
        self.assertEqual(result, 1)
        self.assertEqual(counts[4], 1)
        self.assertIn(counts[5], (0, 1))
        prime_count = options.get("prime_count", 4)
        primes = PRIMES[:prime_count]
        first = options.get("first", [0] * prime_count)
        second = options.get("second", [1] * prime_count)
        shifts = options.get("shifts", [0] * prime_count)
        norms = options.get(
            "norms", [offset * (offset - 1) + 1155 for offset in offsets]
        )
        kept = options.get("kept", 2**64 - 1)
        active = [
            index
            for index in range(len(offsets))
            if not counts[5] or kept & (1 << index)
        ]
        self.assertEqual(counts[0], len(active) * (prime_count // 4))
        self.assertEqual(counts[1], len(active) * (prime_count % 4))
        self.assertEqual(counts[3], len(active))
        expected = []
        expected_remaining = list(norms)
        selected_primes = []
        for index, offset in enumerate(offsets):
            selections = []
            for lane, prime in enumerate(primes):
                selected = (
                    first[lane] != 2**32 - 1
                    and (offset - shifts[lane] - first[lane]) % prime == 0
                ) or (
                    second[lane] != 2**32 - 1
                    and (offset - shifts[lane] - second[lane]) % prime == 0
                )
                selections.append(selected)
                exponent = 0
                if index in active and selected:
                    while expected_remaining[index] % prime == 0:
                        expected_remaining[index] //= prime
                        exponent += 1
                expected.append(exponent)
            selected_primes.append(selections)
        self.assertEqual(exponents, expected)
        self.assertEqual(remaining, expected_remaining)
        positive = 0
        order = 14695981039346656037
        for group in range(0, prime_count - 3, 4):
            for index in active:
                selected = [
                    lane
                    for lane in range(group, group + 4)
                    if selected_primes[index][lane]
                ]
                positive += bool(selected)
                for lane in selected:
                    order ^= (lane << 32) | index
                    order = order * 1099511628211 % 2**64
        self.assertEqual(counts[2], (positive + 15) // 16)
        self.assertEqual(counts[6], (positive + 6) // 7)
        self.assertEqual(counts[7], min(positive, 7))
        self.assertEqual(counts[8], order)

    def test_every_capacity_zero_dense_and_mixed_masks(self):
        for count in (0, 1, 6, 7, 8, 14, 15, 16, 17, 63, 64):
            self.assert_complete_case([1155 * index for index in range(count)])
            self.assert_complete_case(
                [2 + 1155 * index for index in range(count)]
            )
            self.assert_complete_case(list(range(count)))
            self.assert_complete_case(
                list(range(count)),
                first=[2**32 - 1] * 4,
                second=[2**32 - 1] * 4,
            )
        offsets = [0, 1, 65535, 131071, 262143, 524287]
        self.assert_complete_case(
            offsets,
            first=[2**32 - 1, 0, 1, 2**32 - 1],
            second=[1, 2**32 - 1, 1, 2**32 - 1],
            shifts=[2, 4, 6, 10],
            norms=[1155**36 * (index + 41) for index in range(len(offsets))],
            kept=0xAAAAAAAAAAAAAAAA,
        )

    def test_query_and_deferred_division_stops_are_transactional(self):
        offsets = [1155 * index for index in range(64)]
        for limit in (1, 16, 17, 63, 64):
            result, counts, _, _ = self.run_case(offsets, query_stop=limit)
            self.assertEqual(result, 2)
            consumed = (limit - 1) // 7 * 7
            self.assertEqual(counts[:3], [limit, 0, (consumed + 15) // 16])
        for limit in (1, 2, 4):
            result, counts, _, _ = self.run_case(offsets, division_stop=limit)
            self.assertEqual(result, 2)
            queries = ((16 * (limit - 1) + 1 + 6) // 7) * 7
            self.assertEqual(counts[:3], [queries, 0, limit])
        self.assert_complete_case(offsets, division_stop=5)
        self.assert_complete_case(offsets, kept=0xAAAAAAAAAAAAAAAA)

    def test_queue_resumes_across_groups_and_into_scalar_tail(self):
        for prime_count in (4, 5, 6, 7, 8, 9, 12):
            norm = math.prod(PRIMES[:prime_count]) ** 5
            for count in (7, 14, 17, 64):
                self.assert_complete_case(
                    [0] * count,
                    prime_count=prime_count,
                    norms=[norm] * count,
                )
                self.assert_complete_case(
                    list(range(count)),
                    prime_count=prime_count,
                    norms=[norm] * count,
                    kept=0xAAAAAAAAAAAAAAAA,
                )
        for limit in (65, 127, 128, 129, 191, 192):
            result, counts, _, _ = self.run_case(
                [0] * 64,
                prime_count=12,
                norms=[math.prod(PRIMES) ** 5] * 64,
                query_stop=limit,
            )
            self.assertEqual(result, 2)
            consumed = (limit - 1) // 7 * 7
            self.assertEqual(counts[:3], [limit, 0, (consumed + 15) // 16])

    def test_invalid_bounds_and_norms_preserve_outputs(self):
        defects = [
            dict(declared_count=65),
            dict(declared_primes=0),
            dict(declared_primes=13),
            dict(first=[3, 0, 0, 0]),
            dict(shifts=[3, 0, 0, 0]),
            dict(norms=[0]),
            dict(norms=[-7]),
            dict(norms=[2**384]),
            dict(raw_norms=b"1" * 128),
        ]
        for options in defects:
            result, counts, _, _ = self.run_case([0], **options)
            self.assertEqual(result, 0)
            self.assertEqual(counts, [0xDEADBEEF] * 9)
        result, counts, _, _ = self.run_case([524288])
        self.assertEqual(result, 0)
        self.assertEqual(counts, [0xDEADBEEF] * 9)
