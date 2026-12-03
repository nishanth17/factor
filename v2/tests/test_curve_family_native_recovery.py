"""Independent Hessian recovery, exception order and native task ownership."""

import itertools
import pickle
import unittest
from unittest.mock import patch

from v2.benchmarks.ecm.curve_family import oracle
from v2.ecm import curve_exact_chains as chains
from v2.ecm import curve_jkl as reference
from v2.ecm.curve_families import PARAMETER_CAPACITY, _NonunitError
from v2.ecm.curve_native_programs import compile_full
from v2.ecm.curve_native_recovery import NativeHessianRecovery
from v2.ecm.native_packet import SOURCE
from v2.execution.budget import Budget, BudgetExhaustedError
from v2.tests.test_curve_family_native_full import hessian_image

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()


def allowance():
    return Budget(seconds=5, cpu_seconds=5, rss_bytes=8 * 2**30)


def outcome(operation):
    try:
        return "point", operation()
    except _NonunitError as error:
        return "nonunit", (error.divisor, error.name)
    except (ArithmeticError, ValueError) as error:
        return "refusal", type(error).__name__


class RecoveryCheapTests(unittest.TestCase):
    def test_identity_keeps_the_original_preload_and_validation_order(self):
        with allowance() as budget, NativeHessianRecovery() as owner:
            with patch.object(
                owner, "_ensure_loaded", side_effect=AssertionError
            ):
                for point, scalar, row in (
                    ((0, 1008, 1), 3, reference.HESSIAN[0]),
                    ((0, 0, 0), 0, None),
                    ((0, 1008, 1), object(), None),
                ):
                    self.assertEqual(
                        owner.replay(point, scalar, 1009, budget, row),
                        reference.hessian_replay(
                            point, scalar, 1009, budget, row
                        ),
                    )
                self.assertEqual(owner.native_entries, 0)


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativeRecoveryTests(unittest.TestCase):
    def test_current_source_and_33_bit_endpoint_at_actual_widths(self):
        with allowance() as budget, NativeHessianRecovery() as owner:
            for n in (10**60 - 17, 10**80 - 11, 10**100 - 17, 1009):
                point, a, d = reference.setup(n, 0, "hessian", budget)
                for scalar in (1, 2, 3, 7, 31, PARAMETER_CAPACITY):
                    self.assertEqual(
                        outcome(
                            lambda: owner.replay(point, scalar, n, budget)
                        ),
                        outcome(
                            lambda: reference.hessian_replay(
                                point, scalar, n, budget
                            )
                        ),
                        (n, scalar),
                    )
                program = compile_full(chains.binary(3), model="hessian")
                result = owner.multiply(program, point, a, d, n, budget)
                self.assertIsNotNone(result.point)
                self.assertEqual(
                    outcome(lambda: owner.replay(result.point, 7, n, budget)),
                    outcome(
                        lambda: reference.hessian_replay(
                            result.point, 7, n, budget
                        )
                    ),
                )
            self.assertGreater(owner.native_entries, 24)
            self.assertGreater(owner.last_info["calls"], 0)

    def test_named_nonunits_saturation_and_map_validation_order(self):
        reasons, proper = set(), set()
        with allowance() as budget, NativeHessianRecovery() as owner:
            for n, scalar in itertools.product(range(3, 160, 2), (1, 2, 3, 7)):
                point = 1, 4 % n, 10 % n
                actual = outcome(
                    lambda: owner.replay(point, scalar, n, budget)
                )
                self.assertEqual(
                    actual,
                    outcome(
                        lambda: reference.hessian_replay(
                            point, scalar, n, budget
                        )
                    ),
                    (n, scalar),
                )
                if actual[0] == "nonunit":
                    divisor, name = actual[1]
                    reasons.add(name)
                    if divisor < n:
                        self.assertTrue(1 < divisor < n)
                        self.assertEqual(divisor * (n // divisor), n)
                        proper.add(divisor)
            self.assertIn("JKL mu", reasons)
            self.assertTrue(proper)
            for point, scalar in itertools.product(
                ((0, 1, 1), (1, 4, 10)), (0, -1, True, PARAMETER_CAPACITY + 1)
            ):
                self.assertEqual(
                    outcome(lambda: owner.replay(point, scalar, 1009, budget)),
                    outcome(
                        lambda: reference.hessian_replay(
                            point, scalar, 1009, budget
                        )
                    ),
                )

    def test_small_affine_group_and_native_prefix_recovery(self):
        with allowance() as budget, NativeHessianRecovery() as owner:
            p = 1009
            point, a, d = reference.setup(p, 0, "hessian", budget)
            mu = 129 * pow(48, -1, p) % p
            curve_a = -27 * mu * (mu**3 + 8) % p
            affine = hessian_image(point, p)
            successes = 0
            for scalar in (1, 2, 3, 5, 7, 11, 13, 17):
                actual = outcome(
                    lambda: owner.replay(point, scalar, p, budget)
                )
                if actual[0] != "point":
                    self.assertEqual(
                        actual,
                        outcome(
                            lambda: reference.hessian_replay(
                                point, scalar, p, budget
                            )
                        ),
                    )
                    continue
                self.assertEqual(
                    hessian_image(actual[1], p),
                    oracle.multiply(scalar, affine, p, 0, curve_a),
                )
                successes += 1
            self.assertGreater(successes, 4)
            for scalar in (2, 3, 7):
                prefix = owner.multiply(
                    compile_full(chains.binary(scalar), model="hessian"),
                    point,
                    a,
                    d,
                    p,
                    budget,
                )
                self.assertIsNotNone(prefix.point)
                self.assertEqual(
                    outcome(lambda: owner.replay(prefix.point, 3, p, budget)),
                    outcome(
                        lambda: reference.hessian_replay(
                            prefix.point, 3, p, budget
                        )
                    ),
                )

    def test_each_named_initial_inverse_and_catalogue_binding(self):
        with allowance() as budget, NativeHessianRecovery() as owner:
            point = (1, 4, 10)
            rows = (
                reference.HESSIAN[0],
                (4, 0, 4096, 129, 1, 4, 10),
                (0, 1, 4096, 129, 1, 4, 10),
                (4, 1, 4097, 129, 1, 4, 10),
                (4, 1, 4096, 128, 1, 4, 10),
            )
            for row in rows:
                self.assertEqual(
                    outcome(lambda: owner.replay(point, 3, 1009, budget, row)),
                    outcome(
                        lambda: reference.hessian_replay(
                            point, 3, 1009, budget, row
                        )
                    ),
                )
            self.assertEqual(
                owner.replay(point, 3, 1009, budget),
                reference.hessian_replay(point, 3, 1009, budget),
            )

    def test_interruptions_settle_work_and_release_stale_results(self):
        with allowance() as budget, NativeHessianRecovery() as owner:
            point = (1, 4, 10)
            owner._ensure_loaded(1009, budget)
            for position in (1, 8):
                owner.lib.ecm_curve_family_faults(owner.context, position)
                before = budget.used
                with self.assertRaises(InterruptedError):
                    owner.replay(point, PARAMETER_CAPACITY - 5, 1009, budget)
                self.assertEqual(owner.last_info["position"], position)
                self.assertGreater(budget.used, before)
                self.assertNotEqual(owner._recovery_get(0), 0)
                owner.lib.ecm_curve_family_faults(owner.context, 0)
            expected = reference.hessian_replay(point, 31, 1009, budget)
            self.assertEqual(owner.replay(point, 31, 1009, budget), expected)
            before_return = owner.last_info["position"] - 1
            owner.lib.ecm_curve_family_faults(owner.context, before_return)
            with self.assertRaises(InterruptedError):
                owner.replay(point, 31, 1009, budget)
            owner.lib.ecm_curve_family_faults(owner.context, 0)
            self.assertEqual(owner.replay(point, 31, 1009, budget), expected)
            with self.assertRaisesRegex(TypeError, "checkpoint canonical"):
                pickle.dumps(owner)

    def test_charged_publication_restore_stale_capability_and_close(self):
        owner = NativeHessianRecovery()
        stopped = Budget(
            seconds=5,
            cpu_seconds=5,
            rss_bytes=8 * 2**30,
            cancelled=lambda: owner.last_info is not None
            and owner.last_info["status"] == 2,
        )
        try:
            with self.assertRaises(BudgetExhaustedError):
                owner.replay((1, 4, 10), 3, 1009, stopped)
            self.assertGreater(stopped.used, owner.last_info["work"])
            with allowance() as restored:
                restored.restore_charges(
                    work=stopped.used,
                    wall=stopped.wall_used,
                    cpu=stopped.cpu_used,
                )
                with patch.dict(
                    owner.packet.manifest, curve_family_recovery_abi=0
                ):
                    with self.assertRaisesRegex(ValueError, "ABI mismatch"):
                        owner.replay((1, 4, 10), 3, 1009, restored)
                self.assertEqual(
                    owner.replay((1, 4, 10), 3, 1009, restored),
                    reference.hessian_replay((1, 4, 10), 3, 1009, restored),
                )
                self.assertGreater(restored.used, stopped.used)
        finally:
            owner.close()
            stopped.close()
        owner.close()
        with allowance() as budget:
            with self.assertRaises(RuntimeError):
                owner.replay((1, 4, 10), 3, 1009, budget)


if __name__ == "__main__":
    unittest.main()
