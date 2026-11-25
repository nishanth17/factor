"""Ownership and failure admission for active native Gray-delta rows."""

import os
import unittest


@unittest.skipUnless(
    os.environ.get("FACTOR_NATIVE_SIQS_GRAY_ROWS_FIXTURE"),
    "explicit native Gray-row fixture not selected",
)
class GrayRowOwnershipTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import cffi

        cls.ffi = cffi.FFI()
        cls.ffi.cdef(
            "int nqs_fixture_gray_rows(const uint32_t *, uint64_t *, size_t);"
            "int nqs_fixture_gray_reuse(void *, const uint32_t *, "
            "uint32_t *, uint64_t *);"
        )
        cls.lib = cls.ffi.dlopen(
            os.environ["FACTOR_NATIVE_SIQS_GRAY_ROWS_FIXTURE"]
        )

    def test_allocation_reuse_growth_and_failed_growth_preserve_old_rows(self):
        for count, first, requested, fail in (
            (17, 0, 1, 0),
            (17, 0, 8, 1),
            (17, 3, 1, 0),
            (17, 3, 3, 1),
            (17, 1, 8, 1),
            (17, 1, 8, 0),
            (17, 18, 19, 0),
            (60000, 1, 19, 0),
            (17, 3, 0, 0),
            (17, 3, 20, 0),
            (17, 3, 2**32 - 1, 1),
        ):
            config = self.ffi.new(
                "uint32_t[4]", [count, first, requested, fail]
            )
            output = self.ffi.new("uint64_t[10]")
            self.assertTrue(self.lib.nqs_fixture_gray_rows(config, output, 10))
            eligible = 1 <= requested < 20
            growing = eligible and requested > first
            success = eligible and not (growing and fail)
            rows = requested if success and growing else first
            self.assertEqual(
                list(output)[:6],
                [
                    1,
                    int(success),
                    first,
                    rows,
                    int(first > 0),
                    int(first > 0) + int(growing),
                ],
            )
            if not growing or not success:
                self.assertEqual(output[6], 1)
            self.assertEqual(list(output)[7:], [1, rows * count * 4, 1])
            self.assertEqual(list(config), [count, first, requested, fail])

    def test_invalid_fixture_inputs_leave_output_untouched(self):
        marker = 2**64 - 1
        output = self.ffi.new("uint64_t[10]", [marker] * 10)
        for config, length in (
            ([0, 0, 1, 0], 10),
            ([60001, 0, 1, 0], 10),
            ([17, 20, 1, 0], 10),
            ([17, 0, 1, 2], 10),
            ([17, 0, 1, 0], 9),
        ):
            self.assertFalse(
                self.lib.nqs_fixture_gray_rows(
                    self.ffi.new("uint32_t[4]", config), output, length
                )
            )
            self.assertEqual(list(output), [marker] * 10)

    @unittest.skipUnless(
        os.environ.get("FACTOR_NATIVE_SIQS_BUILD"),
        "explicit native SIQS build not selected",
    )
    def test_actual_family_reuse_and_failure_match_independent_roots(self):
        from v2.qs.factor_base import modular_square_roots
        from v2.qs.native_siqs import NativeSIQS
        from v2.qs.native_siqs_parameters import NativeSIQSConfig

        number = 3276000000000417782448000009450104461301
        for fail in (0, 1):
            settings = NativeSIQSConfig.for_input(
                number, threads=1, multiplier=5, factor_base_size=1024
            )
            with NativeSIQS(
                number,
                settings,
                build_directory=os.environ["FACTOR_NATIVE_SIQS_BUILD"],
            ) as owner:
                self.assertTrue(owner.manifest["active_gray_rows"])
                config = self.ffi.new("uint32_t[6]", [4, fail, 0, 7, 2, 7])
                roots = self.ffi.new("uint32_t[]", 4 * 4 * 2 * 1024)
                metadata = self.ffi.new("uint64_t[16]")
                context = self.ffi.cast(
                    "void *", int(owner.ffi.cast("uintptr_t", owner.context))
                )
                self.assertEqual(
                    bool(
                        self.lib.nqs_fixture_gray_reuse(
                            context, config, roots, metadata
                        )
                    ),
                    not fail,
                )
                if fail:
                    message = owner.ffi.string(
                        owner.lib.nqs_error(owner.context)
                    )
                    self.assertIn(b"Gray table allocation", message)
                    self.assertEqual(owner.snapshot()["polynomials"], 0)
                    continue

                capacity = allocations = 0
                for family_index, family in enumerate((0, 7, 2, 7)):
                    factors, retained, calls, requested = metadata[
                        4 * family_index : 4 * family_index + 4
                    ]
                    if factors - 1 > capacity:
                        capacity = factors - 1
                        allocations += 1
                    self.assertEqual(
                        [retained, calls, requested],
                        [capacity, allocations, capacity * 1024 * 4],
                    )
                    for gray in range(4):
                        (a, b, _), entries = owner.debug_polynomial(
                            family, gray
                        )
                        self.assertEqual(
                            factors, sum(a % p == 0 for p, _, _ in entries)
                        )
                        offset = (family_index * 4 + gray) * 2 * 1024
                        for i, (p, first, second) in enumerate(entries):
                            actual = list(
                                roots[offset + 2 * i : offset + 2 * i + 2]
                            )
                            self.assertEqual(actual, [first, second])
                            if p == 2 or a % p == 0:
                                expected = {2**32 - 1}
                            else:
                                q2 = 5 * number % 8 == 1
                                inverse = pow((2 if q2 else 1) * a, -1, p)
                                expected = {
                                    (root - b) * inverse % p
                                    for root in modular_square_roots(
                                        5 * number, p
                                    )
                                }
                            self.assertEqual(set(actual), expected)
