"""V4 saved prime-unit ladder recovery, without v5 intermediate guards."""

import pickle
import unittest
from math import gcd
from unittest.mock import patch

from v2.ecm import core
from v2.ecm.curve_differential import Plans
from v2.ecm.curve_exact_chains import ChainStore
from v2.ecm.curve_native_differential import (
    NativeDifferentialBatch,
    NativeLadderReplay,
    compile_batch,
)
from v2.ecm.native_packet import SOURCE
from v2.execution.budget import Budget, BudgetExhaustedError
from v2.tests.test_curve_family_native_continuation import actual_family_states

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()


def allowance(**options):
    return Budget(seconds=15, cpu_seconds=15, rss_bytes=8 * 2**30, **options)


def reference(powers, point, n, coefficient):
    for prime, power in powers:
        while power > 1:
            point = core.scalar_multiply(prime, *point, n, coefficient)
            divisor = gcd(point[1], n)
            if divisor != 1:
                return None, divisor if divisor < n else None
            power //= prime
    return point, None


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativeLadderReplayTests(unittest.TestCase):
    def test_small_coordinates_and_valuations_match_exact_ladder_recovery(
        self,
    ):
        with allowance() as budget, NativeLadderReplay() as owner:
            plans = Plans(ChainStore())
            programs = [
                (powers, compile_batch(powers, plans, budget))
                for powers in (
                    ((2, 8),),
                    ((3, 9),),
                    ((5, 5),),
                    ((2, 4), (3, 3), (7, 7)),
                )
            ]
            for n in range(3, 18, 2):
                for x in range(n):
                    for z in range(n):
                        if (x, z) == (0, 0):
                            continue
                        for coefficient in (0, 1, n - 1):
                            for powers, program in programs:
                                actual = owner.replay(
                                    program, (x, z), n, coefficient, budget
                                )
                                expected = reference(
                                    powers, (x, z), n, coefficient
                                )
                                self.assertEqual(
                                    actual,
                                    expected,
                                    (n, x, z, coefficient, powers),
                                )
                                if actual[1]:
                                    factor = actual[1]
                                    self.assertTrue(1 < factor < n)
                                    self.assertEqual(factor * (n // factor), n)

    def test_final_z_observation_is_distinct_from_strict_prac_guards(self):
        with (
            allowance() as budget,
            NativeLadderReplay() as ladder,
            NativeDifferentialBatch() as strict,
        ):
            program = compile_batch(((2, 2),), Plans(ChainStore()), budget)
            self.assertEqual(
                ladder.replay(program, (5, 3), 15, 2, budget), (None, None)
            )
            self.assertEqual(
                strict.batch(program, (5, 3), 15, 2, budget, pooled=False)[1],
                3,
            )
            self.assertEqual(
                ladder.replay(program, (3, 1), 15, 2, budget), (None, 3)
            )
            self.assertEqual(
                ladder.replay(program, (1, 0), 15, 2, budget), (None, None)
            )
            self.assertEqual(
                ladder.replay(program, (0, 1), 15, 2, budget), (None, None)
            )
            with self.assertRaises(ValueError):
                ladder.replay(program, (0, 0), 15, 2, budget)
            with self.assertRaisesRegex(ValueError, "exact mode"):
                ladder.batch(program, (2, 1), 1009, 2, budget, pooled=False)
            with self.assertRaisesRegex(ValueError, "exact mode"):
                ladder.batch(program, (2, 1), 1009, 2, budget, model="cubic")

    def test_actual_width_family_images_repeated_owners_and_immutable_programs(
        self,
    ):
        with allowance() as budget, NativeLadderReplay() as owner:
            plans = Plans(ChainStore())
            powers = ((2, 16), (3, 9), (5, 25), (7, 7), (11, 121), (13, 169))
            program = compile_batch(powers, plans, budget)
            count = 0
            for n in (10**60 - 17, 10**80 - 11, 10**100 - 17):
                for (
                    family,
                    model,
                    point,
                    coefficient,
                    _,
                ) in actual_family_states(n, budget):
                    if model != "montgomery":
                        continue
                    self.assertEqual(
                        owner.replay(program, point, n, coefficient, budget),
                        reference(powers, point, n, coefficient),
                        family,
                    )
                    count += 1
            self.assertEqual(count, 18)
            self.assertEqual(owner.registrations, 1)
            self.assertEqual(owner.native_entries, count)
            self.assertEqual(owner.cache_hits, count - 1)

    def test_cancellation_charges_restart_stale_capability_and_close(self):
        owner = NativeLadderReplay()
        budget = allowance(
            cancelled=lambda: owner.last_info is not None
            and owner.last_info["position"] >= 3
        )
        try:
            program = compile_batch(
                ((2, 128), (3, 81), (5, 125)), Plans(ChainStore()), budget
            )
            with self.assertRaises(BudgetExhaustedError):
                owner.replay(program, (2, 1), 1009, 2, budget)
            self.assertGreater(budget.used, 0)
            self.assertGreaterEqual(owner.last_info["position"], 3)
            with allowance() as restored:
                restored.restore_charges(
                    work=budget.used,
                    wall=budget.wall_used,
                    cpu=budget.cpu_used,
                )
                expected = reference(
                    ((2, 128), (3, 81), (5, 125)), (2, 1), 1009, 2
                )
                self.assertEqual(
                    owner.replay(program, (2, 1), 1009, 2, restored), expected
                )
                self.assertGreater(restored.used, budget.used)
                with patch.dict(
                    owner.packet.manifest, curve_family_ladder_replay_abi=0
                ):
                    with self.assertRaisesRegex(ValueError, "ABI mismatch"):
                        owner.replay(program, (2, 1), 1009, 2, restored)
            with self.assertRaisesRegex(TypeError, "checkpoint canonical"):
                pickle.dumps(owner)
        finally:
            owner.close()
            budget.close()
        owner.close()
        with allowance() as budget:
            with self.assertRaises(RuntimeError):
                owner.replay(program, (2, 1), 1009, 2, budget)


if __name__ == "__main__":
    unittest.main()
