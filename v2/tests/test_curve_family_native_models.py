"""Finite family supply, general-a/cubic images and retained native owners."""

import itertools
import pickle
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from v2.benchmarks.ecm.curve_family import oracle
from v2.ecm import curve_cubic_continuation as cubic
from v2.ecm import curve_exact_chains as chains
from v2.ecm import curve_jkl as reference
from v2.ecm.curve_families import _NonunitError
from v2.ecm.curve_native_models import NativeModels
from v2.ecm.curve_native_programs import compile_full
from v2.ecm.native_packet import SOURCE
from v2.execution.budget import Budget, BudgetExhaustedError

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()


def allowance():
    return Budget(seconds=5, cpu_seconds=5, rss_bytes=8 * 2**30)


def outcome(operation):
    try:
        return "point", operation()
    except _NonunitError as error:
        return "nonunit", (error.divisor, error.name)
    except ArithmeticError as error:
        return "arithmetic", type(error).__name__


class NativeModelCheapTests(unittest.TestCase):
    def test_even_characteristic_and_catalogue_exhaustion_precede_loading(
        self,
    ):
        with allowance() as budget, NativeModels() as owner:
            with patch.object(
                owner, "_ensure_loaded", side_effect=AssertionError
            ):
                for model, rows in (
                    ("edwards", reference.EDWARDS),
                    ("hessian", reference.HESSIAN),
                ):
                    for n, index in itertools.product(
                        (4, 6, 10, 18), range(len(rows))
                    ):
                        self.assertEqual(
                            outcome(
                                lambda: owner.setup(n, index, model, budget)
                            ),
                            outcome(
                                lambda: reference.setup(
                                    n, index, model, budget
                                )
                            ),
                        )
                    with self.assertRaisesRegex(
                        ValueError, "catalogue exhausted"
                    ):
                        owner.setup(1009, len(rows), model, budget)
                self.assertEqual(owner.native_entries, 0)


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativeModelTests(unittest.TestCase):
    def test_all_finite_setup_rows_and_named_recovery_on_small_moduli(self):
        reasons, factors = set(), set()
        with allowance() as budget, NativeModels() as owner:
            for model, rows in (
                ("edwards", reference.EDWARDS),
                ("hessian", reference.HESSIAN),
            ):
                for n, index in itertools.product(
                    range(3, 160, 2), range(len(rows))
                ):
                    actual = outcome(
                        lambda: owner.setup(n, index, model, budget)
                    )
                    self.assertEqual(
                        actual,
                        outcome(
                            lambda: reference.setup(n, index, model, budget)
                        ),
                        (model, n, index),
                    )
                    if actual[0] == "nonunit":
                        divisor, name = actual[1]
                        reasons.add(name)
                        if divisor < n:
                            self.assertTrue(1 < divisor < n)
                            self.assertEqual(divisor * (n // divisor), n)
                            factors.add(divisor)
            self.assertIn("discriminant", reasons)
            self.assertIn("characteristic", reasons)
            self.assertIn("formula coordinate", reasons)
            self.assertTrue(factors)

    def test_signed_multiword_catalogue_coordinates_preserve_the_curve(self):
        n = 1009
        u, v, a, d, x, y, z = reference.EDWARDS[0]
        scale = 2**96
        row = (u, v, a, d, scale * x, scale * y, scale * z)
        with allowance() as budget, NativeModels() as owner:
            base_point, ca, cd = owner.setup(n, 0, "edwards", budget)
            base = owner.montgomery(base_point, ca, cd, n, budget)
            with patch.object(reference, "EDWARDS", (row,)):
                point, ca, cd = owner.setup(n, 0, "edwards", budget)
            lifted = owner.montgomery(point, ca, cd, n, budget)
        self.assertEqual(lifted.point, base.point)
        self.assertEqual(lifted.a24, base.a24)

    def test_all_rows_and_checked_images_at_actual_decimal_widths(self):
        with allowance() as budget, NativeModels() as owner:
            count = 0
            # End with a small modulus to expose stale large native fields.
            for n in (10**60 - 17, 10**80 - 11, 10**100 - 17, 1009):
                for model, rows in (
                    ("edwards", reference.EDWARDS),
                    ("hessian", reference.HESSIAN),
                ):
                    for index, row in enumerate(rows):
                        point, a, d = owner.setup(n, index, model, budget)
                        self.assertEqual(
                            (point, a, d),
                            reference.setup(n, index, model, budget),
                        )
                        if model == "edwards":
                            self.assertNotEqual(a, n - 1)
                            actual = owner.montgomery(
                                point, a, d, n, budget, index
                            )
                            self.assertEqual(
                                actual,
                                reference.montgomery(
                                    point, a, d, n, budget, index
                                ),
                            )
                            omitted_t = (*point[:3], None)
                            self.assertEqual(
                                owner.montgomery(
                                    omitted_t, a, d, n, budget, index
                                ),
                                actual,
                            )
                        else:
                            actual = owner.cubic_image(point, row, n, budget)
                            self.assertEqual(
                                actual, cubic.image(point, row, n, budget)
                            )
                            self.assertNotEqual(actual.beta, 1)
                        count += 1
            self.assertEqual(count, 12)
            self.assertGreater(owner.last_info["calls"], 0)

    def test_images_compare_ordered_denominators_and_proper_factors(self):
        failures = set()
        with allowance() as budget, NativeModels() as owner:
            for n in (35, 77, 101, 1009):
                for point, a, d in (
                    ((0, 0, 0, None), 1, 1),
                    ((5 % n, 1, 1, None), 1, 1),
                    ((7 % n, 1, 1, None), 1, 1),
                ):
                    actual = outcome(
                        lambda: owner.montgomery(point, a, d, n, budget)
                    )
                    self.assertEqual(
                        actual,
                        outcome(
                            lambda: reference.montgomery(
                                point, a, d, n, budget
                            )
                        ),
                    )
                    failures.add(actual[0])
                for point in ((0, 4, 10), (5, 4, 10), (1, 4, 10)):
                    actual = outcome(
                        lambda: owner.cubic_image(
                            point, reference.HESSIAN[0], n, budget
                        )
                    )
                    self.assertEqual(
                        actual,
                        outcome(
                            lambda: cubic.image(
                                point, reference.HESSIAN[0], n, budget
                            )
                        ),
                    )
                    failures.add(actual[0])
            self.assertIn("nonunit", failures)

    def test_native_prefix_and_general_a_map_agree_with_independent_affine(
        self,
    ):
        with allowance() as budget, NativeModels() as owner:
            p = 1009
            for index in range(len(reference.EDWARDS)):
                point, a, d = owner.setup(p, index, "edwards", budget)
                original = owner.montgomery(point, a, d, p, budget, index)
                base, a2, a4 = oracle.montgomery_point(original, p)
                success = 0
                for scalar in (2, 3, 7, 31):
                    result = owner.multiply(
                        compile_full(chains.binary(scalar)),
                        point,
                        a,
                        d,
                        p,
                        budget,
                    )
                    self.assertIsNone(result.factor)
                    if result.exceptional:
                        continue
                    image = owner.montgomery(
                        result.point, a, d, p, budget, index
                    )
                    expected = oracle.multiply(scalar, base, p, a2, a4)
                    self.assertIsNotNone(expected)
                    self.assertEqual(
                        image.curve_b * image.affine[0] % p, expected[0]
                    )
                    self.assertEqual(
                        image.curve_b**2 * image.affine[1] % p, expected[1]
                    )
                    success += 1
                self.assertGreater(success, 2)
            point, a, d = owner.setup(p, 0, "hessian", budget)
            for scalar in (2, 3, 7):
                result = owner.multiply(
                    compile_full(chains.binary(scalar), model="hessian"),
                    point,
                    a,
                    d,
                    p,
                    budget,
                )
                self.assertIsNotNone(result.point)
                self.assertEqual(
                    outcome(
                        lambda: owner.cubic_image(
                            result.point, reference.HESSIAN[0], p, budget
                        )
                    ),
                    outcome(
                        lambda: cubic.image(
                            result.point, reference.HESSIAN[0], p, budget
                        )
                    ),
                )
            with self.assertRaisesRegex(ValueError, "Edwards map point"):
                owner.montgomery(point, a, d, p, budget)

    def test_task_cancellation_reuse_and_stale_output_refusal(self):
        with allowance() as budget, NativeModels() as owner:
            owner._ensure_loaded(1009, budget)
            for task in ("setup", "montgomery", "cubic"):
                owner.lib.ecm_curve_family_faults(owner.context, 1)
                before = budget.used
                with self.assertRaises(InterruptedError):
                    if task == "setup":
                        owner.setup(1009, 0, "edwards", budget)
                    elif task == "montgomery":
                        point, a, d = reference.setup(
                            1009, 0, "edwards", budget
                        )
                        owner.montgomery(point, a, d, 1009, budget)
                    else:
                        point, _, _ = reference.setup(
                            1009, 0, "hessian", budget
                        )
                        owner.cubic_image(
                            point, reference.HESSIAN[0], 1009, budget
                        )
                self.assertGreater(budget.used, before)
                self.assertEqual(owner.last_info["status"], 5)
                self.assertNotEqual(owner._model_get(0), 0)
                owner.lib.ecm_curve_family_faults(owner.context, 0)
                self.assertEqual(
                    owner.setup(1009, 0, "edwards", budget),
                    reference.setup(1009, 0, "edwards", budget),
                )
            with self.assertRaisesRegex(TypeError, "checkpoint canonical"):
                pickle.dumps(owner)

    def test_scale_proof_publication_stop_unavailable_stale_and_close(self):
        owner = NativeModels()
        stopped = Budget(
            seconds=5,
            cpu_seconds=5,
            rss_bytes=8 * 2**30,
            cancelled=lambda: owner.last_info is not None
            and owner.last_info["status"] == 2,
        )
        try:
            with self.assertRaises(BudgetExhaustedError):
                owner.setup(1009, 0, "edwards", stopped)
            with allowance() as restored:
                restored.restore_charges(
                    work=stopped.used,
                    wall=stopped.wall_used,
                    cpu=stopped.cpu_used,
                )
                point, a, d = owner.setup(1009, 0, "edwards", restored)
                self.assertGreater(restored.used, stopped.used)
                with patch.dict(
                    owner.packet.manifest, curve_family_models_abi=0
                ):
                    with self.assertRaisesRegex(ValueError, "ABI mismatch"):
                        owner.montgomery(point, a, d, 1009, restored)
                point, _, _ = owner.setup(1009, 0, "hessian", restored)
                bad_row = (
                    *reference.HESSIAN[0][:2],
                    4097,
                    *reference.HESSIAN[0][3:],
                )
                with self.assertRaisesRegex(
                    ValueError, "uncertified Hessian scale"
                ):
                    owner.cubic_image(point, bad_row, 1009, restored)
                owner.cubic_image(point, reference.HESSIAN[0], 1009, restored)
        finally:
            owner.close()
            stopped.close()
        owner.close()
        with allowance() as budget:
            with self.assertRaises(RuntimeError):
                owner.setup(1009, 0, "edwards", budget)
            with (
                tempfile.TemporaryDirectory() as directory,
                NativeModels() as absent,
            ):
                with patch("v2.ecm.native_packet.SOURCE", Path(directory)):
                    with self.assertRaises(RuntimeError):
                        absent.setup(1009, 0, "edwards", budget)
                self.assertEqual(absent.native_entries, 0)


if __name__ == "__main__":
    unittest.main()
