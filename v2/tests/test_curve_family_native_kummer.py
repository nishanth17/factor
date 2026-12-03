"""Quotient/Cd exactness, independent images, root premises and lifecycle."""

import itertools
import pickle
import unittest
from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import patch

from v2.benchmarks.ecm.curve_family import oracle
from v2.ecm import curve_optimized_setup as setup
from v2.ecm import curve_quotients as reference
from v2.ecm.curve_families import PARAMETER_CAPACITY, _NonunitError
from v2.ecm.curve_native_kummer import (
    NativeKummerPoints,
    compile_kummer,
    verify_binary,
)
from v2.ecm.curve_native_scheduled import compile_scheduled
from v2.ecm.curve_optimized_plans import MAX_SCALAR_BITS, compile_plan
from v2.ecm.curve_optimized_search import OptimizedConfig
from v2.ecm.native_packet import SOURCE
from v2.execution.budget import Budget, BudgetExhaustedError

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()


def allowance(seconds=5):
    return Budget(seconds=seconds, cpu_seconds=seconds, rss_bytes=8 * 2**30)


def config(model="quotient", **options):
    return OptimizedConfig(
        stage_one_model=model,
        family="cd" if model == "cd" else "suyama11",
        auxiliary_reuse=model != "cd",
        **options,
    )


def full_source(n, family, budget):
    options = OptimizedConfig(family=family)
    curve = setup.GKL if family == "gkl4" else setup.SUYAMA
    stream = SimpleNamespace(
        curve=curve,
        parameter=lambda index: 1,
        point=lambda index, owner: setup.auxiliary_multiply(
            n, 1, curve, owner
        ),
    )
    outcome, d = setup.setup(n, 0, stream, options, budget)
    if outcome.package is None:
        raise AssertionError("arithmetic fixture does not reach the map")
    point, d = setup.edwards_point(
        outcome.package, d, budget, inverse_first=True
    )
    return outcome.package, point, d


def outcome(operation):
    try:
        return "value", operation()
    except _NonunitError as error:
        return "nonunit", (error.divisor, error.name)


class KummerProofTests(unittest.TestCase):
    def test_binary_scalar_and_action_binding_at_the_full_domain(self):
        with allowance() as budget:
            options = config()
            for scalar in (1, 2, 3, 97, 2 ** (MAX_SCALAR_BITS - 1)):
                plan = compile_plan(scalar, options, budget)
                program = compile_kummer(plan)
                self.assertTrue(verify_binary(program))
                self.assertEqual(len(program.operations), scalar.bit_length())
                with self.assertRaises(ValueError):
                    compile_kummer(replace(plan, actions=plan.actions + 1))
                with self.assertRaises(ValueError):
                    verify_binary(replace(program, scalar=scalar + 1))

    def test_even_cd_recovery_is_cheap_without_native_loading(self):
        with allowance() as budget, NativeKummerPoints() as owner:
            with patch.object(
                owner, "_ensure_loaded", side_effect=AssertionError
            ):
                self.assertEqual(
                    owner.setup_cd(202, 1, budget),
                    reference.setup_cd(202, 1, budget),
                )
            self.assertEqual(owner.native_entries, 0)


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativeKummerTests(unittest.TestCase):
    def test_cd_setup_parameters_and_quotient_full_maps_at_actual_widths(self):
        statuses = set()
        with allowance() as budget, NativeKummerPoints() as owner:
            for n, parameter, first in itertools.product(
                (
                    3,
                    5,
                    7,
                    11,
                    35,
                    101,
                    1009,
                    101 * 103,
                    10**60 - 17,
                    10**80 - 11,
                    10**100 - 17,
                ),
                (1, 2, 3, 101, PARAMETER_CAPACITY),
                (False, True),
            ):
                wanted = reference.setup_cd(
                    n, parameter, budget, inverse_first=first
                )
                self.assertEqual(
                    owner.setup_cd(n, parameter, budget, inverse_first=first),
                    wanted,
                    (n, parameter, first),
                )
                statuses.add(wanted.status)
                if wanted.factor is not None:
                    self.assertEqual(wanted.factor * (n // wanted.factor), n)
            self.assertTrue({"usable", "factor", "retry"} <= statuses)
            for n, family, first in itertools.product(
                (1009, 10**60 - 17, 10**80 - 11, 10**100 - 17),
                ("suyama11", "gkl4"),
                (False, True),
            ):
                package, point, d = full_source(n, family, budget)
                self.assertEqual(
                    outcome(
                        lambda: owner.quotient_package(
                            package, point, d, budget, inverse_first=first
                        )
                    ),
                    outcome(
                        lambda: reference.quotient_package(
                            package, point, d, budget, inverse_first=first
                        )
                    ),
                )
            self.assertGreater(owner.native_entries, 100)

    def test_all_current_ladder_flags_and_real_family_points(self):
        with allowance() as budget, NativeKummerPoints() as owner:
            count = 0
            for n, family in itertools.product(
                (1009, 10**60 - 17, 10**80 - 11, 10**100 - 17),
                ("suyama11", "gkl4", "cd"),
            ):
                if family == "cd":
                    package = owner.setup_cd(n, 1, budget).package
                    point, coefficient, model = (
                        package.point,
                        package.a24,
                        "cd",
                    )
                else:
                    original, full, d = full_source(n, family, budget)
                    package, point, coefficient = owner.quotient_package(
                        original, full, d, budget
                    )
                    model = "quotient"
                for (
                    formula,
                    normalized,
                    first_double,
                    first,
                ) in itertools.product(
                    ("standard", "squares"),
                    (False, True),
                    (False, True),
                    (False, True),
                ):
                    options = config(
                        model,
                        differential_formula=formula,
                        normalize_difference=normalized,
                        native_first_double=first_double,
                        inverse_first=first,
                    )
                    for scalar in (1, 2, 3, 7, 13, 31):
                        plan = compile_plan(scalar, options, budget)
                        wanted = reference.multiply(
                            point, plan, coefficient, n, options, budget
                        )
                        actual = owner.multiply(
                            compile_kummer(plan),
                            point,
                            coefficient,
                            n,
                            options,
                            budget,
                        )
                        self.assertEqual(
                            actual, wanted, (n, family, scalar, options)
                        )
                        count += 1
            self.assertEqual(count, 1152)
            self.assertGreater(owner.cache_hits, owner.registrations)

    def test_guard_order_normalization_failures_and_saturation(self):
        factors, retries = set(), 0
        with allowance() as budget, NativeKummerPoints() as owner:
            for (
                n,
                point,
                model,
                formula,
                normalized,
                first,
            ) in itertools.product(
                (35, 77, 101),
                ((0, 0), (0, 1), (1, 0), (5, 7), (7, 5), (3, 1)),
                ("quotient", "cd"),
                ("standard", "squares"),
                (False, True),
                (False, True),
            ):
                options = config(
                    model,
                    differential_formula=formula,
                    normalize_difference=normalized,
                    inverse_first=first,
                )
                plan = compile_plan(97, options, budget)
                actual = owner.multiply(
                    compile_kummer(plan), point, 2, n, options, budget
                )
                self.assertEqual(
                    actual,
                    reference.multiply(point, plan, 2, n, options, budget),
                    (n, point, options),
                )
                if actual.factor is not None:
                    self.assertTrue(1 < actual.factor < n)
                    self.assertEqual(actual.factor * (n // actual.factor), n)
                    factors.add(actual.factor)
                retries += actual.exceptional and actual.factor is None
            self.assertTrue(factors)
            self.assertGreater(retries, 0)

    def test_independent_affine_full_images_and_both_formula_variants(self):
        p = 1009
        with allowance() as budget, NativeKummerPoints() as owner:
            original, full, d = full_source(p, "suyama11", budget)
            package, point, coefficient = owner.quotient_package(
                original, full, d, budget
            )
            cd = owner.setup_cd(p, 1, budget).package
            for model, package, point, coefficient in (
                ("quotient", package, point, coefficient),
                ("cd", cd, cd.point, cd.a24),
            ):
                base, a2, a4 = oracle.montgomery_point(package, p)
                successes = 0
                for formula, scalar in itertools.product(
                    ("standard", "squares"), (1, 2, 3, 7, 13, 19)
                ):
                    options = config(model, differential_formula=formula)
                    result = owner.multiply(
                        compile_kummer(compile_plan(scalar, options, budget)),
                        point,
                        coefficient,
                        p,
                        options,
                        budget,
                    )
                    self.assertIsNone(result.factor)
                    if result.exceptional:
                        continue
                    expected = oracle.multiply(scalar, base, p, a2, a4)
                    self.assertIsNotNone(expected)
                    x, z = result.mapped
                    self.assertEqual(
                        (package.curve_b * x - expected[0] * z) % p, 0
                    )
                    successes += 1
                self.assertGreater(successes, 6)

    def test_supplied_root_is_verified_without_modular_root_discovery(self):
        original_step = reference.quotient_step
        with allowance() as budget, NativeKummerPoints() as owner:
            for n in (101, 10**60 - 17, 10**80 - 11, 10**100 - 17):
                root = 2
                coefficient = pow(1 - root * root, -1, n)
                options = config()
                for scalar in (3, 7, 31):
                    plan = compile_plan(scalar, options, budget)
                    program = compile_kummer(plan)

                    def step(*arguments, **unused):
                        return original_step(
                            *arguments, formula="sqrt", root=root
                        )

                    with patch.object(reference, "quotient_step", step):
                        wanted = reference.multiply(
                            (17, 3), plan, coefficient, n, options, budget
                        )
                    self.assertEqual(
                        owner.multiply(
                            program,
                            (17, 3),
                            coefficient,
                            n,
                            options,
                            budget,
                            root=root,
                        ),
                        wanted,
                    )
                    with self.assertRaisesRegex(
                        ValueError, "certified quotient root"
                    ):
                        owner.multiply(
                            program,
                            (17, 3),
                            coefficient,
                            n,
                            options,
                            budget,
                            root=3,
                        )

    def test_maximum_binary_domain_reaches_every_native_ladder_step(self):
        # Independent small fixture: order31, ord_31(2)=5. Neither 2^j P nor
        # (2^j+1)P meets infinity/order2, so all guarded ladder steps execute.
        p, a, base = 127, 63, (68, 28)
        self.assertIsNone(oracle.multiply(31, base, p, a, 1))
        scalar = 2 ** (MAX_SCALAR_BITS - 1)
        with allowance() as budget, NativeKummerPoints() as owner:
            options = config()
            program = compile_kummer(compile_plan(scalar, options, budget))
            actual = owner.multiply(program, (99, 1), 80, p, options, budget)
            self.assertFalse(actual.exceptional)
            self.assertIsNone(actual.factor)
            expected = oracle.multiply(
                pow(2, MAX_SCALAR_BITS - 1, 31), base, p, a, 1
            )
            x, z = actual.mapped
            self.assertEqual((x - expected[0] * z) % p, 0)
            self.assertEqual(owner.last_info["doubles"], MAX_SCALAR_BITS)
            self.assertEqual(owner.last_info["additions"], MAX_SCALAR_BITS - 1)

    def test_c_binary_gate_and_partial_task_cancellation_reuse(self):
        with allowance() as budget, NativeKummerPoints() as owner:
            owner._ensure_loaded(1009, budget)
            signed = compile_scheduled(
                compile_plan(
                    15,
                    OptimizedConfig(signed_width=2, sparse_digits=False),
                    budget,
                )
            )
            self.assertIn(63, signed.operations)
            with patch(
                "v2.ecm.curve_native_kummer.verify_binary", return_value=True
            ):
                with self.assertRaisesRegex(ValueError, "program refused"):
                    owner.multiply(signed, (3, 1), 2, 1009, config(), budget)
            program = compile_kummer(compile_plan(97, config(), budget))
            for task in ("ladder", "setup", "map"):
                owner.lib.ecm_curve_family_faults(owner.context, 2)
                before = budget.used
                with self.assertRaises(InterruptedError):
                    if task == "ladder":
                        owner.multiply(
                            program, (3, 1), 2, 1009, config(), budget
                        )
                    elif task == "setup":
                        owner.setup_cd(1009, 1, budget)
                    else:
                        source, full, d = full_source(1009, "suyama11", budget)
                        owner.quotient_package(source, full, d, budget)
                self.assertGreater(budget.used, before)
                owner.lib.ecm_curve_family_faults(owner.context, 0)
                self.assertEqual(
                    owner.setup_cd(1009, 1, budget),
                    reference.setup_cd(1009, 1, budget),
                )
            with self.assertRaisesRegex(TypeError, "checkpoint canonical"):
                pickle.dumps(owner)

    def test_publication_stop_keeps_charges_and_stale_capability_refuses(self):
        owner = NativeKummerPoints()
        stopped = Budget(
            seconds=5,
            cpu_seconds=5,
            rss_bytes=8 * 2**30,
            cancelled=lambda: owner.last_info is not None
            and owner.last_info["status"] == 2,
        )
        try:
            with self.assertRaises(BudgetExhaustedError):
                owner.setup_cd(1009, 1, stopped)
            self.assertGreater(stopped.used, owner.last_info["work"])
            with allowance() as restored:
                restored.restore_charges(
                    work=stopped.used,
                    wall=stopped.wall_used,
                    cpu=stopped.cpu_used,
                )
                with patch.dict(
                    owner.packet.manifest, curve_family_kummer_abi=0
                ):
                    with self.assertRaisesRegex(ValueError, "ABI mismatch"):
                        owner.setup_cd(1009, 1, restored)
                self.assertEqual(
                    owner.setup_cd(1009, 1, restored),
                    reference.setup_cd(1009, 1, restored),
                )
                self.assertGreater(restored.used, stopped.used)
        finally:
            owner.close()
            stopped.close()
        owner.close()
        with allowance() as budget:
            with self.assertRaises(RuntimeError):
                owner.setup_cd(1009, 1, budget)


if __name__ == "__main__":
    unittest.main()
