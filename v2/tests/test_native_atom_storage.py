"""Exact retained-factor storage, fallback and ownership regression checks."""

import json
import os
import random
import subprocess
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


@unittest.skipUnless(
    os.environ.get("FACTOR_NATIVE_SIQS_BUILD"),
    "explicit native SIQS build not selected",
)
class AtomStorageTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        directory = Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"])
        manifest = json.loads((directory / "manifest.json").read_text())
        cls.enabled = manifest.get("compact_atom_storage", False)
        if not cls.enabled:
            return

        from cffi import FFI

        temporary = tempfile.TemporaryDirectory(prefix="factor-atom-test-")
        cls.addClassCleanup(temporary.cleanup)
        library = Path(temporary.name) / "atom_storage.dylib"
        fixture = Path(__file__).parent / "native" / "atom_storage.c"
        command = manifest["command"]
        command = command[: command.index("-dynamiclib")]
        subprocess.run(
            command + ["-dynamiclib", str(fixture), "-o", str(library)],
            check=True,
            capture_output=True,
            timeout=10,
        )

        cls.ffi = FFI()
        cls.ffi.cdef("""
            typedef struct { uint32_t index, exponent; } nqs_factor;
            int nqs_test_atom_copy(const nqs_factor *, uint32_t, uint32_t,
                                  nqs_factor *, uint64_t *, uint32_t);
            int nqs_test_atom_merge(const nqs_factor *, uint32_t,
                                   const nqs_factor *, uint32_t, uint32_t,
                                   uint32_t, nqs_factor *, uint32_t,
                                   uint64_t *);
            int nqs_test_atom_inventory(void *, uint64_t *, uint32_t);
        """)
        cls.lib = cls.ffi.dlopen(str(library))
        cls.addClassCleanup(cls.ffi.dlclose, cls.lib)

    def setUp(self):
        if not self.enabled:
            self.skipTest("compact atom storage not selected")

    def factors(self, values):
        return self.ffi.new(
            "nqs_factor[]",
            [dict(index=i, exponent=e) for i, e in values] or 1,
        )

    def check_copy(self, values, fail=False):
        source = self.factors(values)
        original = bytes(self.ffi.buffer(source))
        output = self.ffi.new("nqs_factor[]", len(values) + 4)
        self.ffi.buffer(output)[:] = b"\xa5" * self.ffi.sizeof(output)
        facts = self.ffi.new("uint64_t[3]", [99] * 3)
        before = bytes(self.ffi.buffer(output))
        status = self.lib.nqs_test_atom_copy(
            source, len(values), 60000, output, facts, int(fail)
        )
        self.assertEqual(bytes(self.ffi.buffer(source)), original)

        if fail:
            self.assertEqual(status, 2)
            self.assertEqual(list(facts), [99] * 3)
            self.assertEqual(bytes(self.ffi.buffer(output)), before)
            return

        self.assertEqual(status, 1)
        self.assertEqual(
            [
                (output[i].index, output[i].exponent)
                for i in range(len(values))
            ],
            sorted(values),
        )
        compact = int(all(i <= 65535 and e <= 65535 for i, e in values))
        self.assertEqual(
            list(facts),
            [compact, max(1, len(values)) * (4 if compact else 8), 48],
        )
        self.assertEqual(
            bytes(self.ffi.buffer(output))[8 * len(values) :], b"\xa5" * 32
        )

    def test_packing_wide_fallback_faults_and_readonly_refusals(self):
        rng = random.Random(1609)
        for count in (0, 1, 2, 16, 29, 64, 96):
            for exponent in (1, 2, 65534, 65535, 65536, 2**32 - 1):
                values = [
                    (i, exponent) for i in rng.sample(range(60000), count)
                ]
                self.check_copy(values)
                self.check_copy(values, fail=True)

        for _ in range(400):
            values = [
                (i, rng.choice((1, 2, 65535, 65536, rng.randrange(1, 2**32))))
                for i in rng.sample(range(60000), rng.randrange(97))
            ]
            self.check_copy(values)

        invalid = (
            ([(60000, 1)], 60000),
            ([(0, 0)], 60000),
            ([(1, 1), (1, 2)], 60000),
            ([(0, 1)], 0),
        )
        for values, base in invalid:
            output = self.ffi.new("nqs_factor[4]")
            facts = self.ffi.new("uint64_t[3]", [99] * 3)
            before = bytes(self.ffi.buffer(output))
            self.assertEqual(
                self.lib.nqs_test_atom_copy(
                    self.factors(values), len(values), base, output, facts, 0
                ),
                0,
            )
            self.assertEqual(bytes(self.ffi.buffer(output)), before)
            self.assertEqual(list(facts), [99] * 3)

    def check_merge(self, first_values, second_values, wide, fail):
        first, second = self.factors(first_values), self.factors(second_values)
        original = (
            bytes(self.ffi.buffer(first)),
            bytes(self.ffi.buffer(second)),
        )
        capacity = len(first_values) + len(second_values)
        output = self.ffi.new("nqs_factor[]", capacity + 4)
        self.ffi.buffer(output)[:] = b"\xa5" * self.ffi.sizeof(output)
        facts = self.ffi.new("uint64_t[3]", [99] * 3)
        before = bytes(self.ffi.buffer(output))
        expected = dict(first_values)
        for index, exponent in second_values:
            expected[index] = expected.get(index, 0) + exponent
        overflow = any(e >= 2**32 for e in expected.values())

        status = self.lib.nqs_test_atom_merge(
            first,
            len(first_values),
            second,
            len(second_values),
            wide,
            fail,
            output,
            capacity,
            facts,
        )
        self.assertEqual(
            (bytes(self.ffi.buffer(first)), bytes(self.ffi.buffer(second))),
            original,
        )
        if overflow or fail:
            self.assertEqual(status, 3 if overflow else 2)
            self.assertEqual(bytes(self.ffi.buffer(output)), before)
            self.assertEqual(list(facts), [99] * 3)
            return

        self.assertEqual(status, 1)
        self.assertEqual(facts[0], len(expected))
        self.assertEqual(
            [(output[i].index, output[i].exponent) for i in range(facts[0])],
            sorted(expected.items()),
        )
        self.assertEqual(
            bytes(self.ffi.buffer(output))[8 * len(expected) :],
            b"\xa5" * (self.ffi.sizeof(output) - 8 * len(expected)),
        )

    def test_mixed_cycle_merges_checked_widths_and_allocation_faults(self):
        rng = random.Random(1629)
        cases = [
            ([], []),
            ([(0, 65535)], [(0, 1)]),
            ([(59999, 2**32 - 1)], [(59999, 1)]),
            ([(0, 1), (59999, 65536)], [(1, 65535), (59999, 1)]),
        ]
        for _ in range(400):
            cases.append(
                [
                    sorted(
                        (i, rng.choice((1, 2, 65535, 65536, 2**32 - 1)))
                        for i in rng.sample(range(150), rng.randrange(97))
                    )
                    for _ in range(2)
                ]
            )
        for first, second in cases:
            for wide in range(4):
                for fail in (0, 1):
                    self.check_merge(first, second, wide, fail)

    def test_fault_controls_are_local_to_each_calling_thread(self):
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs = [
                pool.submit(
                    self.check_copy, [(0, 65535), (59999, exponent)], fail
                )
                for exponent in (1, 65536)
                for fail in (False, True)
                for _ in range(8)
            ]
            for job in jobs:
                job.result()

    def test_real_retained_payloads_and_independent_wide_exports(self):
        from v2.execution.budget import Budget
        from v2.native_siqs import NativeSIQS, NativeSIQSConfig
        from v2.tests.test_native_siqs import NativeBackendTests

        number = 184588327429134665274371130716524279307810464092225802093243
        config = NativeSIQSConfig.for_input(
            number,
            threads=1,
            factor_base_size=4287,
            threshold=69,
            max_polynomials=64,
            row_excess=4096,
        )
        with NativeSIQS(
            number,
            config,
            build_directory=Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"]),
        ) as owner:
            with Budget(seconds=10, cpu_seconds=20, rss_bytes=2**30) as budget:
                result = owner.run(budget=budget)
            self.assertEqual(result.status, "exhausted")
            self.assertGreater(result.stats["relations"], 0)
            NativeBackendTests().assert_relations(owner, result)

            values = self.ffi.new("uint64_t[8]")
            pointer = self.ffi.cast(
                "void *", int(owner.ffi.cast("uintptr_t", owner.context))
            )
            self.assertTrue(
                self.lib.nqs_test_atom_inventory(pointer, values, 8)
            )
            self.assertEqual(values[0], result.stats["relations"])
            self.assertEqual(values[2], 48)
            self.assertEqual(values[3], values[0])
            self.assertEqual(values[4], 0)
            self.assertEqual(values[6], 4 * values[5])
