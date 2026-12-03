"""Independent GF(2) and ownership checks for the optional native solver."""

import json
import os
import random
import subprocess
import sys
import unittest
from contextlib import contextmanager
from pathlib import Path

from v2.qs.native_siqs import NativeSIQS
from v2.qs.native_siqs_parameters import NativeSIQSConfig


class NativeSolverBuildArgumentTests(unittest.TestCase):
    def test_retired_experimental_build_options_are_rejected(self):
        for flag in (
            "--word-ecm",
            "--lanczos-table8",
            "--generated-full-word",
        ):
            with self.subTest(flag=flag):
                result = subprocess.run(
                    [
                        sys.executable,
                        "-B",
                        "-m",
                        "v2.qs.native.siqs_build",
                        "--gmp-prefix",
                        "/unused",
                        flag,
                    ],
                    capture_output=True,
                    text=True,
                    timeout=5,
                )
                self.assertEqual(result.returncode, 2)
                self.assertIn("unrecognized arguments", result.stderr)


@unittest.skipUnless(
    os.environ.get("FACTOR_NATIVE_SIQS_BUILD"),
    "explicit native SIQS build not selected",
)
class NativeLanczosTests(unittest.TestCase):
    small = 3276000000000417782448000009450104461301

    def setUp(self):
        import cffi

        self.directory = Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"])
        manifest = json.loads((self.directory / "manifest.json").read_text())
        if not manifest.get("matrix_lanczos"):
            self.skipTest("optional Lanczos build not selected")
        self.table4 = int(manifest.get("lanczos_table4", False))
        self.kernel = 4 if manifest.get("lanczos_table8") else self.table4
        self.ffi = cffi.FFI()
        header = (
            Path(__file__).resolve().parents[1]
            / "qs/native/siqs/lanczos/api.h"
        )
        self.ffi.cdef(
            "\n".join(
                line
                for line in header.read_text().splitlines()
                if not line.startswith("#")
            )
        )
        self.lib = self.ffi.dlopen(
            str(self.directory / "libfactor_siqs.dylib")
        )
        self.assertEqual(self.lib.lanczos_live_bytes(), 0)

    def tearDown(self):
        if hasattr(self, "lib"):
            self.assertEqual(self.lib.lanczos_live_bytes(), 0)
            self.ffi.dlclose(self.lib)

    def owner(self):
        config = NativeSIQSConfig.for_input(self.small, threads=1)
        return NativeSIQS(self.small, config, build_directory=self.directory)

    def open_solver(
        self,
        columns,
        rows,
        width=64,
        fail=-1,
        poll=None,
        iteration_limit=2**64 - 1,
        constraint_map=None,
        working_columns=None,
        layout=0,
    ):
        ffi = self.ffi
        stride = ((rows + 63) // 64) * 8
        packed = ffi.new(
            "unsigned char[]",
            b"".join(value.to_bytes(stride, "little") for value in columns),
        )
        mapping = ffi.new(
            "uint32_t[]",
            list(range(rows)) if constraint_map is None else constraint_map,
        )
        working = packed
        if working_columns is not None:
            working = ffi.new(
                "unsigned char[]",
                b"".join(
                    value.to_bytes(stride, "little")
                    for value in working_columns
                ),
            )
        data = ffi.new(
            "lanczos_input *",
            dict(
                original_rows=rows,
                original_cols=len(columns),
                working_rows=rows,
                working_cols=len(columns),
                original=packed,
                working=working,
                original_bytes=stride * len(columns),
                working_bytes=stride * len(columns),
                identity_lift=1,
                working_from_bits=1,
                constraint_map=mapping,
                map_count=rows,
            ),
        )
        options = ffi.new(
            "lanczos_options *",
            dict(
                right_kernel=self.kernel,
                inner_kernel=self.kernel,
                layout=layout,
                heavy_rows=min(rows, 4) if layout == 2 else 0,
            ),
        )
        limits = ffi.new("uint64_t[7]", [2**64 - 1] * 7)
        limits[4] = 4
        limits[3] = iteration_limit
        status, attempt = ffi.new("int *"), ffi.new("lanczos_snapshot *")
        solver = self.lib.lanczos_open(
            data,
            options,
            width,
            717,
            3,
            limits,
            ffi.new("uint64_t[7]"),
            2**28,
            poll or ffi.NULL,
            ffi.NULL,
            fail,
            status,
            attempt,
        )
        return solver, int(status[0]), attempt

    @contextmanager
    def solver(self, columns, rows, width=64):
        pointer, status, _ = self.open_solver(columns, rows, width)
        self.assertEqual(status, 0)
        self.assertNotEqual(pointer, self.ffi.NULL)
        try:
            yield pointer
        finally:
            self.lib.lanczos_close(pointer)

    @staticmethod
    def fixture():
        rng = random.Random(230317)
        return [1 << i for i in range(14)] + [
            rng.getrandbits(14) for _ in range(11)
        ]

    def test_forward_transpose_and_small_products_match_integer_oracles(self):
        columns = self.fixture()
        ffi, lib = self.ffi, self.lib
        rng = random.Random(317)
        with self.solver(columns, 14) as solver:
            for width in (1, 7, 8, 9, 31, 32, 63, 64):
                mask = (1 << width) - 1
                values = [rng.getrandbits(width) for _ in columns]
                values[:3] = [0, mask, 1 << (width - 1)]
                output = ffi.new("uint64_t[14]")
                self.assertEqual(
                    lib.lanczos_product(
                        solver,
                        1,
                        0,
                        ffi.new("uint64_t[]", values),
                        len(values),
                        width,
                        output,
                        14,
                    ),
                    0,
                )
                expected = [0] * 14
                for column, value in zip(columns, values):
                    for row in range(14):
                        if column >> row & 1:
                            expected[row] ^= value
                self.assertEqual(list(output), expected)

                transposed = ffi.new("uint64_t[]", len(columns))
                self.assertEqual(
                    lib.lanczos_product(
                        solver,
                        0,
                        1,
                        output,
                        14,
                        width,
                        transposed,
                        len(columns),
                    ),
                    0,
                )
                expected_transpose = []
                for column in columns:
                    value = 0
                    for row in range(14):
                        if column >> row & 1:
                            value ^= expected[row]
                    expected_transpose.append(value)
                self.assertEqual(list(transposed), expected_transpose)

                right = [rng.getrandbits(width) for _ in range(width)]
                expected_right = []
                for value in values:
                    product = 0
                    for bit in range(width):
                        if value >> bit & 1:
                            product ^= right[bit]
                    expected_right.append(product & mask)
                for kernel in (0, 1, 4):
                    product = ffi.new("uint64_t[]", len(values))
                    self.assertEqual(
                        lib.lanczos_right(
                            solver,
                            ffi.new("uint64_t[]", values),
                            len(values),
                            ffi.new("uint64_t[]", right),
                            width,
                            width,
                            kernel,
                            product,
                        ),
                        0,
                    )
                    self.assertEqual(list(product), expected_right)

                right_values = [rng.getrandbits(width) for _ in values]
                expected_inner = [0] * width
                for left, right_value in zip(values, right_values):
                    for bit in range(width):
                        if left >> bit & 1:
                            expected_inner[bit] ^= right_value
                for kernel in (0, 1, 4):
                    product = ffi.new("uint64_t[]", width)
                    self.assertEqual(
                        lib.lanczos_inner(
                            solver,
                            ffi.new("uint64_t[]", values),
                            ffi.new("uint64_t[]", right_values),
                            len(values),
                            width,
                            width,
                            kernel,
                            0,
                            0,
                            product,
                        ),
                        0,
                    )
                    self.assertEqual(list(product), expected_inner)

    def test_recurrence_returns_independent_original_kernel_masks(self):
        columns = self.fixture()
        ffi, lib = self.ffi, self.lib
        for width in (7, 32, 64):
            with (
                self.subTest(width=width),
                self.solver(columns, 14, width) as solver,
            ):
                snapshot = ffi.new("lanczos_snapshot *")
                for _ in range(120):
                    self.assertEqual(
                        lib.lanczos_snapshot_get(solver, snapshot), 0
                    )
                    if snapshot.phase == 3:
                        break
                    self.assertEqual(
                        lib.lanczos_step(solver, ffi.new("uint64_t *")), 0
                    )
                self.assertEqual(snapshot.phase, 3)
                self.assertGreater(snapshot.proof[5], 0)
                self.assertGreater(snapshot.proof[7], 0)
                self.assertGreater(snapshot.dependencies, 0)
                dependencies = ffi.new("uint64_t[]", snapshot.dependencies)
                histories = ffi.new(
                    "lanczos_history[]", snapshot.history_count
                )
                self.assertEqual(
                    lib.lanczos_export(
                        solver,
                        ffi.NULL,
                        ffi.NULL,
                        0,
                        dependencies,
                        snapshot.dependencies,
                        histories,
                        snapshot.history_count,
                    ),
                    0,
                )
                pivots = {}
                for selection in dependencies:
                    parity = 0
                    for index, column in enumerate(columns):
                        if selection >> index & 1:
                            parity ^= column
                    self.assertEqual(parity, 0)
                    self.assertGreater(selection, 0)
                    self.assertLess(selection, 1 << len(columns))
                    residue = selection
                    while residue:
                        pivot = residue.bit_length() - 1
                        if pivot not in pivots:
                            pivots[pivot] = residue
                            break
                        residue ^= pivots[pivot]
                    self.assertNotEqual(residue, 0)

    def test_original_correction_removes_isotropic_false_dependencies(self):
        # F is nonzero but F^T F=0. Treating ker(F^T F) as ker(F) would
        # wrongly publish coordinate selections 1 or 2 instead of only 3.
        ffi, lib = self.ffi, self.lib
        with self.solver([3, 3], 2) as solver:
            candidates = ffi.new("uint64_t[2]", [1, 2])
            corrected = ffi.new("uint64_t[64]")
            count = ffi.new("uint32_t *")
            self.assertEqual(
                lib.lanczos_correct(
                    solver, candidates, 2, 1, 0, corrected, 64, count
                ),
                0,
            )
            self.assertEqual(count[0], 1)
            self.assertEqual(corrected[0], 3)

    def test_refused_iteration_preserves_state_and_resumes_with_spent_cost(
        self,
    ):
        ffi, lib = self.ffi, self.lib
        columns = self.fixture()
        solver, code, _ = self.open_solver(
            columns, 14, width=7, iteration_limit=1
        )
        self.assertEqual(code, 0)
        try:
            for _ in range(2):
                self.assertEqual(
                    lib.lanczos_step(solver, ffi.new("uint64_t *")), 0
                )
            before = ffi.new("lanczos_snapshot *")
            self.assertEqual(lib.lanczos_snapshot_get(solver, before), 0)
            self.assertEqual(before.phase, 1)
            self.assertEqual(before.proof[5], 1)
            v, p = (ffi.new("uint64_t[]", len(columns)) for _ in range(2))
            self.assertEqual(
                lib.lanczos_export(
                    solver, v, p, len(columns), ffi.NULL, 0, ffi.NULL, 0
                ),
                0,
            )
            expected = list(v), list(p)
            self.assertEqual(
                lib.lanczos_step(solver, ffi.new("uint64_t *")), 5
            )
            after = ffi.new("lanczos_snapshot *")
            self.assertEqual(lib.lanczos_snapshot_get(solver, after), 0)
            self.assertEqual(after.phase, before.phase)
            self.assertEqual(after.iteration, before.iteration)
            self.assertEqual(list(after.used), list(before.used))
            self.assertEqual(
                lib.lanczos_export(
                    solver, v, p, len(columns), ffi.NULL, 0, ffi.NULL, 0
                ),
                0,
            )
            self.assertEqual((list(v), list(p)), expected)
            limits = ffi.new("uint64_t[7]", [2**64 - 1] * 7)
            limits[4] = 4
            self.assertEqual(lib.lanczos_limits(solver, limits), 0)
            for _ in range(120):
                self.assertEqual(
                    lib.lanczos_step(solver, ffi.new("uint64_t *")), 0
                )
                self.assertEqual(lib.lanczos_snapshot_get(solver, after), 0)
                if after.phase == 3:
                    break
            self.assertEqual(after.phase, 3)
            self.assertGreater(after.dependencies, 0)
            self.assertGreater(after.used[3], before.used[3])
        finally:
            lib.lanczos_close(solver)

    def test_allocation_refusals_and_injected_stop_release_every_owner(self):
        columns = self.fixture()
        ffi, lib = self.ffi, self.lib
        for layout in (0, 1, 2):
            success = False
            for fail in range(60):
                solver, code, _ = self.open_solver(
                    columns, 14, fail=fail, layout=layout
                )
                if solver != ffi.NULL:
                    lib.lanczos_close(solver)
                    success = True
                    break
                self.assertEqual(code, 2)
                self.assertEqual(lib.lanczos_live_bytes(), 0)
            self.assertTrue(success)
        callback = ffi.callback("int(void *)", lambda _: 1)
        solver, code, _ = self.open_solver(columns, 14, poll=callback)
        self.assertEqual(solver, ffi.NULL)
        self.assertEqual(code, 3)
        self.assertEqual(lib.lanczos_live_bytes(), 0)

    def test_shared_operator_registration_map_validation_and_layout_ownership(
        self,
    ):
        ffi, lib = self.ffi, self.lib
        columns = self.fixture()
        snapshots = []
        for separate in (False, True):
            solver, code, snapshot = self.open_solver(
                columns,
                14,
                working_columns=columns if separate else None,
            )
            self.assertEqual(code, 0)
            try:
                snapshots.append((int(snapshot.bytes), int(snapshot.used[0])))
            finally:
                lib.lanczos_close(solver)
        canonical_bytes = (len(columns) + 1) * 8 + sum(
            value.bit_count() for value in columns
        ) * 4
        self.assertEqual(snapshots[1][0] - snapshots[0][0], canonical_bytes)
        self.assertEqual(snapshots[1][1] - snapshots[0][1], 130 * len(columns))

        for original, working, mapping, valid in (
            ([1, 2], None, [1, 0], False),
            ([1, 2], None, [0, 0], False),
            ([1, 2], None, [0, 2], False),
            ([3, 3], None, [1, 0], True),
            ([1, 2], [2, 1], [1, 0], True),
        ):
            solver, code, _ = self.open_solver(
                original,
                2,
                constraint_map=mapping,
                working_columns=working,
            )
            if valid:
                self.assertEqual(code, 0)
                self.assertNotEqual(solver, ffi.NULL)
                lib.lanczos_close(solver)
            else:
                self.assertEqual(code, 1)
                self.assertEqual(solver, ffi.NULL)
            self.assertEqual(lib.lanczos_live_bytes(), 0)

        for layout in (0, 1, 2):
            solver, code, _ = self.open_solver(columns, 14, layout=layout)
            self.assertEqual(code, 0)
            try:
                inputs = ffi.new(
                    "uint64_t[]", [1 << (i % 64) for i in range(25)]
                )
                original, working = (ffi.new("uint64_t[14]") for _ in range(2))
                self.assertEqual(
                    lib.lanczos_product(
                        solver, 0, 0, inputs, 25, 64, original, 14
                    ),
                    0,
                )
                self.assertEqual(
                    lib.lanczos_product(
                        solver, 1, 0, inputs, 25, 64, working, 14
                    ),
                    0,
                )
                self.assertEqual(list(working), list(original))
            finally:
                lib.lanczos_close(solver)
            self.assertEqual(lib.lanczos_live_bytes(), 0)

    def test_integrated_path_packing_proof_and_cleanup(self):
        with self.owner() as owner:
            ffi, lib = owner.ffi, owner.lib
            self.assertEqual(
                lib.nqs_debug_lanczos_kernel(owner.context), 2**32 - 1
            )
            self.assertEqual(lib.nqs_debug_lanczos_kernel(ffi.NULL), 2**32 - 1)
            counters = ffi.new("nqs_lanczos_stats *")
            self.assertTrue(
                lib.nqs_debug_lanczos_stats(owner.context, counters)
            )
            self.assertEqual(counters.enabled, 1)
            result = owner.run()
            self.assertEqual(result.status, "factored")
            self.assertEqual(result.factors[0] * result.factors[1], self.small)
            self.assertTrue(
                lib.nqs_debug_lanczos_stats(owner.context, counters)
            )
            self.assertGreater(counters.runs, 0)
            self.assertEqual(
                lib.nqs_debug_lanczos_kernel(owner.context), self.kernel
            )
            self.assertEqual(counters.table4, self.table4)
            self.assertEqual(counters.fallbacks, 0)
            self.assertGreater(counters.checked, 0)
            self.assertGreater(counters.proof[5], 0)
            self.assertGreater(counters.proof[7], 0)
            self.assertGreater(counters.used[4], 0)
            self.assertEqual(self.lib.lanczos_live_bytes(), 0)
            self.assertGreater(counters.register_ns, 0)
            self.assertGreater(counters.iterate_ns, 0)
            self.assertGreater(counters.extract_ns, 0)

            original = [ffi.new("char[192]"), ffi.new("char[192]")]
            self.assertTrue(lib.nqs_result(owner.context, *original, 192))
            expected_factor = [ffi.string(value) for value in original]
            before = list(counters.used)
            self.assertIn(lib.nqs_debug_lanczos_replay(owner.context), (1, 2))
            self.assertTrue(lib.nqs_result(owner.context, *original, 192))
            self.assertEqual(
                [ffi.string(value) for value in original], expected_factor
            )
            self.assertTrue(
                lib.nqs_debug_lanczos_stats(owner.context, counters)
            )
            self.assertGreater(counters.used[0], before[0])
            self.assertEqual(self.lib.lanczos_live_bytes(), 0)

            count = result.stats["cycles"]
            rows = result.stats["factor_base_size"] + 1
            stride = ((rows + 63) // 64) * 8
            packed = ffi.new("unsigned char[]", stride * count)
            self.assertTrue(
                lib.nqs_debug_lanczos_rows(
                    owner.context, packed, stride * count
                )
            )
            raw = bytes(ffi.buffer(packed, stride * count))
            for index in range(count):
                factors = ffi.new("nqs_factor[]", rows)
                size, sign = ffi.new("uint32_t *"), ffi.new("uint32_t *")
                self.assertTrue(
                    lib.nqs_debug_relation(
                        owner.context,
                        1,
                        index,
                        ffi.new("char[192]"),
                        ffi.new("char[192]"),
                        192,
                        factors,
                        rows,
                        size,
                        sign,
                        ffi.new("uint64_t *"),
                        ffi.new("uint64_t *"),
                    )
                )
                expected = int(sign[0])
                for factor in factors[0 : size[0]]:
                    if factor.exponent & 1:
                        expected ^= 1 << (factor.index + 1)
                self.assertEqual(
                    int.from_bytes(
                        raw[index * stride : (index + 1) * stride], "little"
                    ),
                    expected,
                )
            self.assertFalse(lib.nqs_debug_lanczos_stop(owner.context, 1))

    def test_production_cancellation_during_registration_keeps_charges(self):
        with self.owner() as owner:
            ffi, lib = owner.ffi, owner.lib
            self.assertTrue(lib.nqs_debug_lanczos_stop(owner.context, 3))
            result = owner.run()
            self.assertEqual(result.status, "cancelled")
            self.assertEqual(result.stats["verification_failures"], 0)
            counters = ffi.new("nqs_lanczos_stats *")
            self.assertTrue(
                lib.nqs_debug_lanczos_stats(owner.context, counters)
            )
            self.assertEqual(counters.runs, 1)
            self.assertGreater(counters.used[0], 0)
            self.assertEqual(counters.fallbacks, 0)
            self.assertEqual(self.lib.lanczos_live_bytes(), 0)
            self.assertEqual(
                lib.nqs_debug_lanczos_kernel(owner.context), 2**32 - 1
            )

    def test_live_solver_hold_releases_or_cancels_without_stranding(self):
        # Prior suite fixtures can retain more than 1 GiB of PyPy arenas.
        # Give this lifecycle oracle a fresh process and keep its RSS ceiling.
        repository = Path(__file__).resolve().parents[2]
        program = """
import unittest
from v2.tests.test_native_siqs_lanczos import NativeLanczosTests

suite = unittest.TestSuite([NativeLanczosTests("_check_live_solver_hold")])
result = unittest.TextTestRunner(verbosity=2).run(suite)
raise SystemExit(not result.wasSuccessful())
"""
        child = subprocess.run(
            [sys.executable, "-B", "-c", program],
            cwd=repository,
            env=dict(
                os.environ,
                PYTHONPATH=str(repository),
                PYTHONDONTWRITEBYTECODE="1",
            ),
            capture_output=True,
            text=True,
            timeout=30,
        )
        self.assertEqual(child.returncode, 0, child.stdout + child.stderr)

    def _check_live_solver_hold(self):
        from v2.execution.budget import Budget, BudgetExhaustedError

        for cancel in (False, True):
            with self.subTest(cancel=cancel), self.owner() as owner:
                ffi, lib = owner.ffi, owner.lib
                self.assertFalse(lib.nqs_debug_hold_lanczos(owner.context, 2))
                self.assertTrue(lib.nqs_debug_hold_lanczos(owner.context, 1))
                observed = []

                def observe():
                    if not lib.nqs_debug_lanczos_ready(owner.context):
                        return False
                    observed.append(True)
                    self.assertGreater(self.lib.lanczos_live_bytes(), 0)
                    self.assertFalse(
                        lib.nqs_debug_hold_lanczos(owner.context, 1)
                    )
                    self.assertFalse(
                        lib.nqs_debug_lanczos_stats(
                            owner.context, ffi.new("nqs_lanczos_stats *")
                        )
                    )
                    self.assertEqual(
                        lib.nqs_debug_lanczos_kernel(owner.context),
                        2**32 - 1,
                    )
                    if not cancel:
                        self.assertTrue(
                            lib.nqs_debug_hold_lanczos(owner.context, 0)
                        )
                    return cancel

                with Budget(
                    seconds=10,
                    cpu_seconds=10,
                    rss_bytes=2**30,
                    cancelled=observe,
                ) as budget:
                    if cancel:
                        with self.assertRaises(BudgetExhaustedError):
                            owner.run(budget=budget)
                        self.assertEqual(budget.reason, "cancelled")
                        self.assertEqual(owner.snapshot()["status"], 4)
                    else:
                        result = owner.run(budget=budget)
                        self.assertEqual(result.status, "factored")
                self.assertTrue(observed)
                self.assertFalse(lib.nqs_debug_lanczos_ready(owner.context))
                self.assertEqual(self.lib.lanczos_live_bytes(), 0)


if __name__ == "__main__":
    unittest.main()
