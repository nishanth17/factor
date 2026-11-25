"""Independent exact and ordering oracles for native large-hit recovery."""

import math
import os
import unittest

FIXTURE = os.environ.get("FACTOR_NATIVE_SIQS_LARGE_RECOVERY_FIXTURE")
NONE = 2**32 - 1


@unittest.skipUnless(
    FIXTURE, "optional native large-recovery fixture not built"
)
class LargeRecoveryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import cffi

        cls.ffi = cffi.FFI()
        cls.ffi.cdef(
            "int nqs_fixture_large_recovery(uint32_t, uint32_t,"
            "const uint32_t *, uint32_t, const uint32_t *, uint32_t,"
            "const uint32_t *, uint32_t, const uint32_t *, uint32_t,"
            "const char *, size_t, uint64_t, uint32_t, uint32_t,"
            "uint32_t *, size_t, char *, size_t, uint64_t *, size_t);"
        )
        cls.lib = cls.ffi.dlopen(FIXTURE)

        limit = 1000000
        marked = bytearray(b"\1") * (limit + 1)
        marked[0:2] = b"\0\0"
        for p in range(2, math.isqrt(limit) + 1):
            if marked[p]:
                length = (limit - p * p) // p + 1
                marked[p * p :: p] = b"\0" * length
        cls.primes = [2, 3, 5, 7] + [
            p for p in range(32768, limit + 1) if marked[p]
        ][:59996]
        assert len(cls.primes) == 60000

    def run_case(
        self,
        offsets,
        groups,
        *,
        mode=1,
        bits=16,
        norms=None,
        kept=2**64 - 1,
        prime_count=None,
        stop_group=NONE,
        stop_division=0,
        raw_norms=None,
        declared_count=None,
        declared_primes=None,
        declared_groups=None,
        declared_norm_bytes=None,
        declared_exponents=None,
        declared_remaining=None,
        declared_counts=12,
        raw_ends=None,
        raw_words=None,
    ):
        ffi = self.ffi
        count = len(offsets)
        prime_count = (
            4 + 16 * len(groups) if prime_count is None else prime_count
        )
        words, ends = [], []
        for entries in groups:
            words.extend(
                (weight << 24) | (slot << bits) | offset
                for slot, offset, weight in entries
            )
            ends.append(len(words))
        if raw_ends is not None:
            ends = raw_ends
        if raw_words is not None:
            words = raw_words
        if norms is None:
            base = math.prod(self.primes[4 : min(prime_count, 12)]) ** 3
            norms = [base * (index + 1) for index in range(count)]
        encoded = b"".join(
            str(value).encode().ljust(128, b"\0") for value in norms
        )
        if raw_norms is not None:
            encoded = raw_norms
        arrays = [
            ffi.new("uint32_t[]", values or [0])
            for values in (self.primes[:prime_count], offsets, words, ends)
        ]
        text = ffi.new("char[]", encoded)
        exponents = ffi.new(
            "uint32_t[]", [0xA5A5A5A5] * max(1, count * prime_count)
        )
        remaining = ffi.new("char[]", b"z" * max(1, 128 * count))
        metadata = ffi.new("uint64_t[]", [0xDEADBEEF] * 12)
        before_inputs = [bytes(ffi.buffer(x)) for x in [*arrays, text]]
        before_outputs = [bytes(ffi.buffer(x)) for x in (exponents, remaining)]
        result = self.lib.nqs_fixture_large_recovery(
            mode,
            bits,
            arrays[0],
            prime_count if declared_primes is None else declared_primes,
            arrays[1],
            count if declared_count is None else declared_count,
            arrays[2],
            len(words),
            arrays[3],
            len(groups) if declared_groups is None else declared_groups,
            text,
            len(encoded)
            if declared_norm_bytes is None
            else declared_norm_bytes,
            kept,
            stop_group,
            stop_division,
            exponents,
            count * prime_count
            if declared_exponents is None
            else declared_exponents,
            remaining,
            128 * count if declared_remaining is None else declared_remaining,
            metadata,
            declared_counts,
        )
        self.assertEqual(
            before_inputs, [bytes(ffi.buffer(x)) for x in [*arrays, text]]
        )
        if result != 1:
            self.assertEqual(
                before_outputs,
                [bytes(ffi.buffer(x)) for x in (exponents, remaining)],
            )
        return (
            result,
            list(metadata),
            list(exponents)[: count * prime_count] if result == 1 else None,
            [
                int(ffi.string(remaining + 128 * index))
                for index in range(count)
            ]
            if result == 1
            else None,
        )

    def assert_case(self, offsets, groups, **options):
        prime_count = options.get("prime_count", 4 + 16 * len(groups))
        count = len(offsets)
        base = math.prod(self.primes[4 : min(prime_count, 12)]) ** 3
        expected_remaining = options.get(
            "norms", [base * (index + 1) for index in range(count)]
        ).copy()
        expected = [0] * (count * prime_count)
        selected = {
            offset: index
            for index, offset in enumerate(offsets)
            if options.get("kept", 2**64 - 1) & (1 << index)
        }
        positive = 0
        order = 14695981039346656037
        for group, entries in enumerate(groups):
            for slot, offset, _ in entries:
                if offset not in selected:
                    continue
                index = selected[offset]
                prime_index = 4 + 16 * group + slot
                p = self.primes[prime_index]
                positive += 1
                order = (
                    (order ^ ((prime_index << 32) | index)) * 1099511628211
                ) % 2**64
                while expected_remaining[index] % p == 0:
                    expected_remaining[index] //= p
                    expected[index * prime_count + prime_index] += 1
        outputs = []
        for mode in (0, 1):
            run_options = dict(options)
            if not mode:
                run_options["stop_division"] = 0
            result, metadata, powers, remaining = self.run_case(
                offsets, groups, mode=mode, **run_options
            )
            self.assertEqual(result, 1)
            self.assertEqual(powers, expected)
            self.assertEqual(remaining, expected_remaining)
            self.assertEqual(metadata[0:2], [1, mode])
            self.assertEqual(metadata[3], sum(map(len, groups)))
            self.assertEqual(metadata[4:6], [positive, positive])
            self.assertEqual(metadata[6], (len(groups) + 63) // 64)
            self.assertEqual(metadata[10:12], [order, 0])
            if mode:
                batches = (positive + 6) // 7
                self.assertEqual(metadata[7], (positive + 15) // 16)
                self.assertEqual(metadata[8:10], [batches, min(positive, 7)])
                self.assertIn(metadata[2], (batches, batches + 1))
            else:
                self.assertEqual(metadata[2], 0)
                self.assertEqual(metadata[7:10], [0, 0, 0])
            outputs.append((powers, remaining))
        self.assertEqual(outputs[0], outputs[1])

    def test_all_capacities_masks_and_offset_geometries(self):
        for bits in (16, 17, 18):
            for count in (0, 1, 6, 7, 8, 14, 16, 17, 63, 64):
                offsets = list(range(count))
                hits = [
                    (index % 16, offset, 255)
                    for index, offset in enumerate(offsets)
                ]
                self.assert_case(offsets, [hits], bits=bits)
                self.assert_case(offsets, [hits], bits=bits, kept=0)
                self.assert_case(
                    offsets, [hits], bits=bits, kept=0xAAAAAAAAAAAAAAAA
                )
                self.assert_case(offsets, [hits], bits=bits, norms=[1] * count)
                self.assert_case(
                    offsets,
                    [
                        [
                            (slot, offset + 128, weight)
                            for slot, offset, weight in hits
                        ]
                    ],
                    bits=bits,
                )
            offsets = [0, 63, 64, 32767, 65535, (1 << bits) - 1]
            offsets = sorted(set(offsets))
            self.assert_case(
                offsets,
                [
                    [
                        (index % 16, offset, 0)
                        for index, offset in enumerate(offsets)
                    ]
                ],
                bits=bits,
            )

    def test_group_resume_partial_tail_and_maximum_record_fields(self):
        offsets = list(range(64))
        dense = [
            (index % 16, offset, index % 256)
            for index, offset in enumerate(offsets)
        ]
        groups = [
            dense,
            [],
            [(index % 5, offset, 17) for index, offset in enumerate(offsets)],
        ]
        self.assert_case(offsets, groups, prime_count=4 + 32 + 5)
        for bits in (16, 17, 18):
            groups = [[] for _ in range(65)]
            for group in (0, 1, 63, 64):
                groups[group] = dense
            self.assert_case(offsets, groups, bits=bits)
            self.assert_case(
                offsets, groups, bits=bits, kept=0xAAAAAAAAAAAAAAAA
            )
        groups = [[] for _ in range(3750)]
        groups[-1] = [(11, (1 << 18) - 1, 255)]
        offsets = list(range(63)) + [(1 << 18) - 1]
        norms = [1] * 63 + [self.primes[-1] ** 3]
        self.assert_case(
            offsets, groups, bits=18, prime_count=60000, norms=norms
        )
        self.assert_case([], [])

    def test_group_and_consumer_stops_are_transactional(self):
        offsets = list(range(64))
        dense = [
            (index % 16, offset, 17) for index, offset in enumerate(offsets)
        ]
        groups = [[] for _ in range(65)]
        for group in (0, 1, 63, 64):
            groups[group] = dense
        for mode in (0, 1):
            for stop in (0, 64):
                result, metadata, _, _ = self.run_case(
                    offsets, groups, mode=mode, stop_group=stop
                )
                self.assertEqual(result, 2)
                self.assertEqual(metadata[11], 1)
                self.assertEqual(metadata[6], stop // 64 + 1)
            result, metadata, _, _ = self.run_case(
                [], [[] for _ in range(65)], mode=mode, stop_group=64
            )
            self.assertEqual(result, 2)
            self.assertEqual(metadata[3], 0)
            self.assertEqual(metadata[6], 2)
        for stop in (1, 2, 3, 4):
            result, metadata, _, _ = self.run_case(
                offsets, [dense], stop_division=stop
            )
            self.assertEqual(result, 2)
            self.assertEqual(metadata[7], stop)
            self.assertEqual(metadata[5], 16 * (stop - 1))
            self.assertEqual(metadata[11], 1)
        self.assert_case(offsets, [dense], stop_division=5)

    def test_invalid_shapes_and_norms_preserve_outputs(self):
        defects = (
            dict(mode=2),
            dict(bits=15),
            dict(bits=19),
            dict(declared_count=65),
            dict(declared_primes=3),
            dict(declared_primes=60001),
            dict(declared_groups=0),
            dict(declared_counts=11),
            dict(declared_exponents=1),
            dict(declared_remaining=1),
            dict(declared_norm_bytes=1),
            dict(norms=[0]),
            dict(norms=[-1]),
            dict(norms=[2**384]),
            dict(raw_norms=b"1" * 128),
            dict(raw_ends=[2]),
            dict(raw_words=[1 << 20]),
        )
        for options in defects:
            result, metadata, _, _ = self.run_case(
                [0], [[(0, 0, 17)]], **options
            )
            self.assertEqual(result, 0, options)
            self.assertEqual(metadata, [0xDEADBEEF] * 12)
        for offsets in ([1, 0], [0, 0], [1 << 16]):
            result, metadata, _, _ = self.run_case(offsets, [[(0, 0, 17)]])
            self.assertEqual(result, 0)
            self.assertEqual(metadata, [0xDEADBEEF] * 12)
        result, metadata, _, _ = self.run_case(
            [0], [[(1, 0, 17)]], prime_count=5
        )
        self.assertEqual(result, 0)
        self.assertEqual(metadata, [0xDEADBEEF] * 12)
