"""Actual native sparse-scan high-bit, order and interruption checks."""

import os
import random
import unittest


@unittest.skipUnless(
    os.environ.get("FACTOR_NATIVE_SIQS_SCAN_FIXTURE"),
    "explicit native sparse-scan fixture not selected",
)
class SparseScanTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import cffi

        cls.ffi = cffi.FFI()
        cls.ffi.cdef(
            "int nqs_fixture_sparse_scan(const uint8_t *, size_t, "
            "const uint32_t *, uint32_t *, size_t, uint32_t *, size_t);"
        )
        cls.lib = cls.ffi.dlopen(os.environ["FACTOR_NATIVE_SIQS_SCAN_FIXTURE"])

    def check_scan(self, length, selected, settings):
        marker = 0xA5A5A5A5
        storage = self.ffi.new("uint8_t[]", length + 64)
        self.ffi.buffer(storage, length + 64)[:] = b"\xff" * (length + 64)
        scores = storage + 32
        self.ffi.buffer(scores, length)[:] = bytes(
            (index * 37 + 11) & 127 for index in range(length)
        )
        for index in selected:
            scores[index] |= 128
        before = bytes(self.ffi.buffer(storage, length + 64))
        output = self.ffi.new("uint32_t[66]", [marker] * 66)
        metadata = self.ffi.new("uint32_t[5]", [marker] * 5)
        config = self.ffi.new("uint32_t[4]", settings)
        result = self.lib.nqs_fixture_sparse_scan(
            scores, length, config, output + 1, 64, metadata, 5
        )

        # The scalar oracle inspects bytes without vector grouping. A stop
        # is observed at the same 256-byte site before a possible 65th hit.
        expected = [index for index in range(length) if scores[index] & 128]
        end = expected[64] if len(expected) > 64 else length - 1
        last_poll = end // 256 * 256
        stop_at, stop_kind, stopped, done = settings
        observed_stop = 0 if stopped or done else stop_at
        if observed_stop <= last_poll:
            self.assertEqual(result, -2)
            last_poll = observed_stop
        elif len(expected) > 64:
            self.assertEqual(result, -1)
        else:
            self.assertEqual(result, len(expected))
            self.assertEqual(list(output)[1 : result + 1], expected)

        if stop_at <= last_poll:
            if stop_kind:
                done = 1
            else:
                stopped = 1
        self.assertEqual(
            list(metadata),
            [last_poll // 256 + 1, last_poll, 0, stopped, done],
        )
        unchanged_start = result + 1 if result >= 0 else 1
        self.assertEqual(
            list(output)[unchanged_start:],
            [marker] * (66 - unchanged_start),
        )
        self.assertEqual(output[0], marker)
        self.assertEqual(bytes(self.ffi.buffer(storage, length + 64)), before)
        self.assertEqual(list(config), settings)

    def test_high_bit_order_sparse_capacity_and_dense_boundary(self):
        for length in (128, 256, 65536, 196608, 262144, 524288):
            randomizer = random.Random(202611221128 + length)
            boundaries = sorted(
                {
                    index
                    for index in (
                        0,
                        15,
                        16,
                        63,
                        64,
                        127,
                        128,
                        255,
                        256,
                        length - 1,
                    )
                    if index < length
                }
            )
            patterns = [
                [],
                boundaries,
                list(range(64)),
                list(range(65)),
                [length - 1],
                list(range(128)),
            ]
            patterns += [
                sorted(randomizer.sample(range(length), count))
                for count in (1, 7, 31, 64, 65)
            ]
            for selected in patterns:
                self.check_scan(length, selected, [2**32 - 1, 0, 0, 0])

    def test_original_poll_sites_initial_and_mid_scan_stops(self):
        length = 65536
        for selected in (
            [],
            [0, 127, 128, 255, 256, length - 1],
            list(range(65)),
        ):
            for kind in (0, 1):
                for offset in (0, 256, length - 256):
                    self.check_scan(length, selected, [offset, kind, 0, 0])
            for stopped, done in ((1, 0), (0, 1), (1, 1)):
                self.check_scan(
                    length, selected, [2**32 - 1, 0, stopped, done]
                )

    def test_invalid_calls_leave_output_and_metadata_untouched(self):
        marker = 2**32 - 1
        scores = self.ffi.new("uint8_t[128]")
        config = self.ffi.new("uint32_t[4]", [marker, 0, 0, 0])
        output = self.ffi.new("uint32_t[64]", [marker] * 64)
        metadata = self.ffi.new("uint32_t[5]", [marker] * 5)
        normal = [scores, 128, config, output, 64, metadata, 5]
        cases = []
        for index in (0, 2, 3, 5):
            args = list(normal)
            args[index] = self.ffi.NULL
            cases.append(args)
        for length in (0, 127, 129, 524416):
            args = list(normal)
            args[1] = length
            cases.append(args)
        for values in (
            [128, 0, 0, 0],
            [marker, 2, 0, 0],
            [marker, 0, 2, 0],
            [marker, 0, 0, 2],
        ):
            args = list(normal)
            args[2] = self.ffi.new("uint32_t[4]", values)
            cases.append(args)
        for index, value in (
            (4, 63),
            (6, 4),
            (3, self.ffi.cast("uint32_t *", scores)),
            (5, output),
        ):
            args = list(normal)
            args[index] = value
            cases.append(args)
        for args in cases:
            self.assertEqual(self.lib.nqs_fixture_sparse_scan(*args), -3)
            self.assertEqual(list(output), [marker] * 64)
            self.assertEqual(list(metadata), [marker] * 5)
            self.assertEqual(bytes(self.ffi.buffer(scores)), b"\x00" * 128)
