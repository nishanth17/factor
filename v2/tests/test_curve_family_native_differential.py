"""Compact proof, actual-state import, strict replay and cubic exactness."""

import itertools
import pickle
import unittest
from dataclasses import replace
from math import prod
from types import SimpleNamespace
from unittest.mock import patch

from v2.benchmarks.ecm.curve_family import oracle
from v2.ecm import core
from v2.ecm import curve_cubic_continuation as cubic
from v2.ecm import curve_differential as reference
from v2.ecm import curve_exact_chains as chains
from v2.ecm import curve_jkl as jkl
from v2.ecm.curve_families import setup_suyama11
from v2.ecm.curve_native_differential import (
    NativeDifferentialBatch,
    compile_batch,
    verify_program,
)
from v2.ecm.native_packet import SOURCE
from v2.execution.budget import Budget

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()


def allowance():
    return Budget(seconds=5, cpu_seconds=5, rss_bytes=8 * 2**30)


def plans():
    return reference.Plans(chains.ChainStore())


POWERS = (
    (2, 4),
    (3, 9),
    (5, 5),
    (7, 7),
    (11, 11),
    (13, 13),
    (17, 17),
    (19, 19),
    (23, 23),
    (29, 29),
    (31, 31),
    (37, 37),
    (41, 41),
    (43, 43),
    (47, 47),
    (53, 53),
)


class DifferentialProofTests(unittest.TestCase):
    def test_valuation_binding_and_both_independent_frontiers(self):
        with allowance() as budget:
            source = compile_batch(POWERS, plans(), budget)
            self.assertTrue(verify_program(source))
            first = source.units[0]
            for damaged in (
                replace(source, units=()),
                replace(source, units=(replace(first, power=6),)),
                replace(source, units=(replace(first, prime=4),)),
                replace(source, units=(replace(first, power=8),)),
                replace(source, units=(replace(first, fast_masks=b""),)),
            ):
                with self.assertRaises(ValueError):
                    verify_program(damaged)


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativeDifferentialTests(unittest.TestCase):
    def test_every_record_family_batch_size_and_actual_width(self):
        with allowance() as budget, NativeDifferentialBatch() as owner:
            store = plans()
            for n in (1009, 10**60 - 17, 10**80 - 11, 10**100 - 17):
                package = setup_suyama11(n, 1, budget).package
                self.assertIsNotNone(package)
                for family, count, pooled, model in itertools.product(
                    ("prac", "lucas", "cf"),
                    (1, 4, 16),
                    (False, True),
                    ("montgomery", "cubic"),
                ):
                    powers = POWERS[:count]
                    program = compile_batch(
                        powers, store, budget, family=family
                    )
                    if model == "montgomery":
                        point, alpha, beta = package.point, package.a24, 1
                        arithmetic = core
                    else:
                        # Rational (1,2) lies on y²=x(x²+x+2) at every width.
                        point, alpha, beta = (1, 1), 1, 2
                        arithmetic = cubic.CubicContext(
                            SimpleNamespace(segment_size=64),
                            alpha,
                            beta,
                            budget,
                        )
                    expected = reference.batch(
                        powers,
                        point,
                        n,
                        alpha,
                        budget,
                        store,
                        arithmetic.point_add,
                        arithmetic.point_double,
                        family=family,
                        pooled=pooled,
                    )
                    actual = owner.batch(
                        program,
                        point,
                        n,
                        alpha,
                        budget,
                        beta=beta,
                        model=model,
                        pooled=pooled,
                    )
                    self.assertEqual(
                        actual, expected, (n, family, count, pooled, model)
                    )
                    self.assertGreater(owner.last_info["calls"], 0)
            self.assertEqual(owner.native_entries, 144)
            self.assertGreater(owner.cache_hits, owner.registrations)

    def test_split_nonunits_saturation_and_infinity_replay_order(self):
        with allowance() as budget, NativeDifferentialBatch() as owner:
            store = plans()
            powers = POWERS[:2]
            program = compile_batch(powers, store, budget)
            observed_factors, observed_retries = set(), 0
            for n, point, model, pooled in itertools.product(
                (15, 35, 77, 101),
                ((5, 7), (1, 0), (0, 1), (3, 1), (1, 5)),
                ("montgomery", "cubic"),
                (False, True),
            ):
                arithmetic = (
                    core
                    if model == "montgomery"
                    else cubic.CubicContext(
                        SimpleNamespace(segment_size=64), 2, 3, budget
                    )
                )
                actual = owner.batch(
                    program,
                    point,
                    n,
                    2,
                    budget,
                    beta=1 if model == "montgomery" else 3,
                    model=model,
                    pooled=pooled,
                )
                expected = reference.batch(
                    powers,
                    point,
                    n,
                    2,
                    budget,
                    store,
                    arithmetic.point_add,
                    arithmetic.point_double,
                    pooled=pooled,
                )
                self.assertEqual(actual, expected, (n, point, model, pooled))
                if actual[1] is not None:
                    self.assertTrue(1 < actual[1] < n)
                    self.assertEqual(actual[1] * (n // actual[1]), n)
                    observed_factors.add(actual[1])
                if actual[0] is None and actual[1] is None:
                    observed_retries += 1
            self.assertTrue(observed_factors)
            self.assertGreater(observed_retries, 0)

    def test_small_affine_oracles_and_actual_hessian_cubic_import(self):
        with allowance() as budget, NativeDifferentialBatch() as owner:
            store = plans()
            p = 1009
            package = setup_suyama11(p, 1, budget).package
            affine, a2, a4 = oracle.montgomery_point(package, p)
            hessian, _, _ = jkl.setup(p, 0, "hessian", budget)
            image = cubic.image(hessian, jkl.HESSIAN[0], p, budget)
            for powers in (POWERS[:1], ((3, 3),), ((5, 5),), ((2, 2), (3, 3))):
                program = compile_batch(powers, store, budget)
                scalar = prod(power for _, power in powers)
                for model, point, alpha, beta, base, aa, bb, scale in (
                    (
                        "montgomery",
                        package.point,
                        package.a24,
                        1,
                        affine,
                        a2,
                        a4,
                        package.curve_b,
                    ),
                    ("cubic", (1, 1), 1, 2, (1, 2), 1, 2, 1),
                ):
                    result, factor, _ = owner.batch(
                        program,
                        point,
                        p,
                        alpha,
                        budget,
                        beta=beta,
                        model=model,
                    )
                    expected = oracle.multiply(scalar, base, p, aa, bb)
                    self.assertIsNone(factor)
                    if expected is not None and result is not None:
                        self.assertEqual(
                            scale * result[0] * pow(result[1], -1, p) % p,
                            expected[0],
                        )
                    else:
                        self.assertIsNone(expected)
                arithmetic = cubic.CubicContext(
                    SimpleNamespace(segment_size=64),
                    image.alpha,
                    image.beta,
                    budget,
                )
                self.assertNotEqual(image.beta, 1)
                self.assertEqual(
                    owner.batch(
                        program,
                        image.point,
                        p,
                        image.alpha,
                        budget,
                        beta=image.beta,
                        model="cubic",
                    ),
                    reference.batch(
                        powers,
                        image.point,
                        p,
                        image.alpha,
                        budget,
                        store,
                        arithmetic.point_add,
                        arithmetic.point_double,
                    ),
                )

    def test_native_rejects_false_scalar_proof_and_borrowed_destruction(self):
        with allowance() as budget, NativeDifferentialBatch() as owner:
            program = compile_batch(POWERS[:1], plans(), budget)
            owner._ensure_loaded(1009, budget)
            damaged = replace(
                program, units=(replace(program.units[0], power=8),)
            )
            with patch(
                "v2.ecm.curve_native_differential.verify_program",
                return_value=True,
            ):
                with self.assertRaisesRegex(ValueError, "scalar/frontier"):
                    owner._register(damaged, budget)
            pointer = owner._register(program, budget)
            parents, values = owner.packet._values((1009, 1, 1, 1, 2))
            try:
                self.assertEqual(
                    owner.lib.ecm_curve_family_differential_begin(
                        owner.context, pointer, *(v[0] for v in values), 1, 1
                    ),
                    0,
                )
                self.assertEqual(owner._destroy_program(pointer), -1)
                owner.lib.ecm_curve_family_abort(owner.context)
            finally:
                for value in reversed(values + parents):
                    owner.ffi.release(value)
            owner.batch(
                program, (1, 1), 1009, 1, budget, beta=2, model="cubic"
            )
            with self.assertRaisesRegex(TypeError, "checkpoint canonical"):
                pickle.dumps(owner)

    def test_cancelled_batch_is_charged_and_owner_is_reusable(self):
        with allowance() as budget:
            store = plans()
            program = compile_batch(POWERS, store, budget)
            owner = NativeDifferentialBatch(_cancel_after=3)
            try:
                before = budget.used
                with self.assertRaises(InterruptedError):
                    owner.batch(
                        program, (1, 1), 1009, 1, budget, beta=2, model="cubic"
                    )
                self.assertGreater(budget.used, before)
                self.assertEqual(owner.last_info["status"], 5)
                owner.lib.ecm_curve_family_faults(owner.context, 0)
                actual = owner.batch(
                    program, (1, 1), 1009, 1, budget, beta=2, model="cubic"
                )
                arithmetic = cubic.CubicContext(
                    SimpleNamespace(segment_size=64), 1, 2, budget
                )
                self.assertEqual(
                    actual,
                    reference.batch(
                        POWERS,
                        (1, 1),
                        1009,
                        1,
                        budget,
                        store,
                        arithmetic.point_add,
                        arithmetic.point_double,
                    ),
                )
            finally:
                owner.close()
            owner.close()
            with self.assertRaises(RuntimeError):
                owner.batch(program, (1, 1), 1009, 1, budget)


if __name__ == "__main__":
    unittest.main()
