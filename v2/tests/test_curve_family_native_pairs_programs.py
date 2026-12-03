"""Independent paired/wheel coverage transport, without native execution."""

import unittest
from dataclasses import replace
from struct import pack

from v2.common.prime_sieve import prime_sieve
from v2.ecm.curve_native_pairs_programs import (
    RECORD,
    compile_pairs,
    verify_program,
)
from v2.ecm.programs import ProgramBlock, pair_coverage
from v2.execution.budget import Budget, BudgetExhaustedError


def source(b1, b2, lo, hi, distance, budget, wheel=None, values=None):
    values = (
        tuple(p for p in prime_sieve(hi) if lo <= p)
        if values is None
        else values
    )
    block = ProgramBlock(
        lo, hi, None, b"".join(pack("<Q", p) for p in values), b""
    )
    coverage = pair_coverage(
        block, b1=b1, b2=b2, distance=distance, budget=budget, wheel=wheel
    )
    return coverage, block


def allowance(*, cancelled=None):
    return Budget(
        seconds=3, cpu_seconds=3, rss_bytes=8 * 2**30, cancelled=cancelled
    )


class PairProgramTests(unittest.TestCase):
    def test_plain_distances_segments_tails_and_empty_blocks_cover_exactly(
        self,
    ):
        with allowance() as budget:
            for b1 in (17, 31, 64):
                b2 = 151
                for distance in (0, 2, 4, 6):
                    for lo in range(b1 + 1, b2 + 1, 11):
                        hi = min(b2 + 1, lo + 11)
                        coverage, block = source(
                            b1, b2, lo, hi, distance, budget
                        )
                        program = compile_pairs(coverage, block, budget=budget)
                        self.assertTrue(verify_program(program, budget))
                        declared = sorted(
                            p
                            for row in RECORD.iter_unpack(program.records)
                            for p in row[2:]
                            if p
                        )
                        self.assertEqual(declared, block.prime_values())
                        self.assertNotEqual(
                            program.identity,
                            replace(program, b2=b2 + 1).identity,
                        )
            coverage, block = source(17, 151, 114, 127, 4, budget)
            program = compile_pairs(coverage, block)
            self.assertEqual(program.primes, b"")
            self.assertEqual(program.records, b"")

    def test_wheel_complete_cells_sparse_offsets_and_partial_bounds(self):
        with allowance() as budget:
            for wheel in (2, 6, 30, 210):
                b1, b2, lo = 17, 511, 18
                while lo < b2 + 1:
                    hi = min(b2 + 1, lo + 256)
                    if hi < b2 + 1:
                        hi -= (hi - wheel // 2) % wheel
                    coverage, block = source(
                        b1, b2, lo, hi, wheel // 2, budget, wheel
                    )
                    program = compile_pairs(
                        coverage, block, wheel=wheel, budget=budget
                    )
                    self.assertTrue(verify_program(program))
                    self.assertEqual(
                        sorted(
                            p
                            for row in RECORD.iter_unpack(program.records)
                            for p in row[2:]
                            if p
                        ),
                        block.prime_values(),
                    )
                    lo = hi
            coverage, block = source(17, 151, 18, 50, 15, budget, 30)
            with self.assertRaisesRegex(ValueError, "splits a complete cell"):
                compile_pairs(coverage, block, wheel=30)

    def test_tampering_cannot_omit_repeat_reassign_or_invent_coverage(self):
        with allowance() as budget:
            coverage, block = source(17, 151, 18, 152, 4, budget)
            program = compile_pairs(coverage, block)
            rows = list(RECORD.iter_unpack(program.records))
            index = next(i for i, row in enumerate(rows) if row[2] and row[3])
            swapped = rows[:]
            center, offset, minus, plus = swapped[index]
            swapped[index] = center, offset, plus, minus
            wrong_center = rows[:]
            center, offset, minus, plus = wrong_center[0]
            wrong_center[0] = center + 2, offset, minus, plus
            invented = rows[:]
            invented[0] = center, offset, 153, plus
            broken = (
                replace(program, records=program.records[RECORD.size :]),
                replace(
                    program,
                    records=program.records + program.records[: RECORD.size],
                ),
                replace(
                    program,
                    records=b"".join(RECORD.pack(*row) for row in swapped),
                ),
                replace(
                    program,
                    records=b"".join(
                        RECORD.pack(*row) for row in wrong_center
                    ),
                ),
                replace(
                    program,
                    records=b"".join(RECORD.pack(*row) for row in invented),
                ),
                replace(program, primes=program.primes[8:]),
                replace(program, primes=program.primes[:8] + program.primes),
                replace(program, records=program.records + b"x"),
                replace(program, records=bytearray(program.records)),
                replace(program, distance=True),
                replace(program, wheel=30),
                replace(program, hi=program.hi - 10),
            )
            for changed in broken:
                with self.assertRaises(ValueError):
                    verify_program(changed)
            for changed in (
                replace(block, bound=127),
                replace(block, powers=b"x"),
                replace(block, lo=19),
            ):
                with self.assertRaises(ValueError):
                    compile_pairs(coverage, changed)

    def test_word_boundary_centers_and_bounded_verification_stop(self):
        with allowance() as budget:
            b1, b2, prime = 2**32 - 2046, 2**32 - 1, 2**32 - 5
            coverage, block = source(
                b1, b2, b1 + 1, b2 + 1, 128, budget, values=(prime,)
            )
            program = compile_pairs(coverage, block)
            self.assertGreater(
                next(RECORD.iter_unpack(program.records))[0], 2**32
            )
            with self.assertRaises(ValueError):
                verify_program(replace(program, b2=2**32))
            with self.assertRaises(ValueError):
                compile_pairs(coverage, block, wheel=0)
            with allowance(cancelled=lambda: True) as stopped:
                with self.assertRaises(BudgetExhaustedError):
                    verify_program(program, stopped)


if __name__ == "__main__":
    unittest.main()
