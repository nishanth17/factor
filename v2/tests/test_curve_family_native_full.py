"""Native entry, exact formula controls and full-point owner lifecycle."""

import itertools
import pickle
import unittest
from types import SimpleNamespace

from v2.benchmarks.ecm.curve_family import oracle
from v2.ecm import curve_chain_kernels as reference
from v2.ecm import curve_exact_chains as chains
from v2.ecm import curve_jkl as models
from v2.ecm import curve_optimized_setup as setup
from v2.ecm.curve_chain_data import ROWS
from v2.ecm.curve_families import _NonunitError
from v2.ecm.curve_native import NativeFullPoints
from v2.ecm.curve_native_programs import compile_full
from v2.ecm.curve_optimized_search import OptimizedConfig
from v2.ecm.native_packet import SOURCE
from v2.tests.resource_stops import InterruptBudget

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()


def hessian_image(point, p):
    """Independent short-Weierstrass image of this fixed test catalogue."""
    x, y, z = point
    if x == 0 and (y + z) % p == 0:
        return None
    mu = 129 * pow(48, -1, p) % p
    xx = z * pow(16 * x, -1, p) % p
    yy = y * pow(16 * x, -1, p) % p
    u = (12 * (mu**3 - 1) * pow(xx + yy + mu, -1, p) - 9 * mu**2) % p
    return u, 3 * (u + 9 * mu**2) * (yy - xx) % p


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativeFullPointTests(unittest.TestCase):
    def test_actual_suyama_gkl_points_enter_the_a_minus_one_core(self):
        budget = InterruptBudget(seconds=5, cpu_seconds=5)
        with NativeFullPoints() as owner:
            for n, family in itertools.product(
                (1009, 10**80 - 11), ("suyama11", "gkl4")
            ):
                config = OptimizedConfig(family=family)
                curve = setup.SUYAMA if family == "suyama11" else setup.GKL
                stream = SimpleNamespace(
                    curve=curve,
                    parameter=lambda index: 1,
                    point=lambda index, allowance: setup.auxiliary_multiply(
                        n, 1, curve, allowance
                    ),
                )
                outcome, d = setup.setup(n, 0, stream, config, budget)
                self.assertEqual(outcome.status, "usable")
                point, d = setup.edwards_point(
                    outcome.package, d, budget, inverse_first=True
                )
                for scalar, coefficient_free in itertools.product(
                    (2, 3, 31), (False, True)
                ):
                    chain = chains.double_base(scalar, budget)
                    actual = owner.multiply(
                        compile_full(chain),
                        point,
                        -1,
                        d,
                        n,
                        budget,
                        coefficient_free=coefficient_free,
                    )
                    expected = reference.multiply(
                        point,
                        chain,
                        -1,
                        d,
                        n,
                        budget,
                        coefficient_free=coefficient_free,
                    )
                    self.assertEqual(actual, expected)
            self.assertEqual(owner.native_entries, 24)

    def test_c_verifier_rejects_tampered_programs_independently(self):
        budget = InterruptBudget(seconds=3, cpu_seconds=3)
        program = compile_full(chains.binary(31))
        with NativeFullPoints() as owner:
            owner._ensure_loaded(1009, budget)
            ffi, lib = owner.ffi, owner.lib
            owners, values = owner.packet._values((31, 32))
            try:
                damaged = bytearray(program.code)
                damaged[:2] = b"\xff\xff"
                lost_t = bytearray(program.code)
                lost_t[-1] = 0
                for scalar, raw in (
                    (values[1][0], program.code),
                    (values[0][0], bytes(damaged)),
                    (values[0][0], bytes(lost_t)),
                ):
                    code = ffi.new("unsigned char[]", raw)
                    output = ffi.new("ecm_curve_family_program **")
                    try:
                        self.assertEqual(
                            lib.ecm_curve_family_program_create(
                                output,
                                scalar,
                                code,
                                len(raw),
                                program.slots,
                                program.output,
                                0,
                                1,
                                program.normalize_at,
                                ffi.NULL,
                                0,
                            ),
                            -1,
                        )
                        self.assertEqual(output[0], ffi.NULL)
                    finally:
                        ffi.release(output)
                        ffi.release(code)
            finally:
                for value in reversed(values + owners):
                    ffi.release(value)
            point, a, d = models.setup(1009, 0, "edwards", budget)
            owner.multiply(program, point, a, d, 1009, budget)
            with self.assertRaisesRegex(TypeError, "checkpoint canonical"):
                pickle.dumps(owner)

    def test_published_blocks_enter_native_and_match_full_point_control(self):
        budget = InterruptBudget(seconds=5, cpu_seconds=5)
        n = 10**80 - 11
        with NativeFullPoints() as owner:
            for model in ("edwards", "hessian"):
                point, a, d = models.setup(n, 0, model, budget)
                for scalar, actions, output in ROWS:
                    chain = chains.FullChain(scalar, actions, output)
                    actual = owner.multiply(
                        compile_full(chain, model=model),
                        point,
                        a,
                        d,
                        n,
                        budget,
                    )
                    expected = reference.multiply(
                        point, chain, a, d, n, budget, model=model
                    )
                    self.assertEqual(actual, expected)
            self.assertEqual(owner.registrations, 2 * len(set(ROWS)))
            self.assertEqual(owner.native_entries, 2 * len(ROWS))

    def test_fused_native_xz_outputs_preserve_cancelled_factors(self):
        budget = InterruptBudget(seconds=5, cpu_seconds=5)
        p = 1009
        with NativeFullPoints() as owner:
            for fast, pooled, coefficient_free in itertools.product(
                (False, True), repeat=3
            ):
                for index in range(len(models.EDWARDS)):
                    point, a, d = models.setup(p, index, "edwards", budget)
                    for scalar in (1, 2, 3, 7, 31):
                        chain = chains.double_base(scalar, budget)
                        actual = owner.multiply(
                            compile_full(chain, native_tripling=fast),
                            point,
                            a,
                            d,
                            p,
                            budget,
                            pooled=pooled,
                            coefficient_free=coefficient_free,
                            final=True,
                        )
                        expected = reference.multiply(
                            point,
                            chain,
                            a,
                            d,
                            p,
                            budget,
                            fast=fast,
                            pooled=pooled,
                            coefficient_free=coefficient_free,
                            final=True,
                        )
                        self.assertEqual(actual, expected)
                        self.assertIn(owner.last_info["status"], (4, 8))

    def test_independent_small_affine_oracles(self):
        budget = InterruptBudget(seconds=5, cpu_seconds=5)
        p = 1009
        checked = 0
        with NativeFullPoints() as owner:
            for index in range(len(models.EDWARDS)):
                point, a, d = models.setup(p, index, "edwards", budget)
                base, aa, bb = oracle.montgomery_point(
                    models.montgomery(point, a, d, p, budget), p
                )
                for scalar in (1, 2, 3, 5, 7, 13, 31):
                    result = owner.multiply(
                        compile_full(chains.double_base(scalar, budget)),
                        point,
                        a,
                        d,
                        p,
                        budget,
                    )
                    if result.exceptional:
                        continue
                    actual, _, _ = oracle.montgomery_point(
                        models.montgomery(result.point, a, d, p, budget), p
                    )
                    self.assertEqual(
                        actual, oracle.multiply(scalar, base, p, aa, bb)
                    )
                    checked += 1
            self.assertGreaterEqual(checked, 8)
            point, a, d = models.setup(p, 0, "hessian", budget)
            base = hessian_image(point, p)
            mu = 129 * pow(48, -1, p) % p
            aa = -27 * mu * (mu**3 + 8) % p
            for scalar, fast in itertools.product(
                (1, 2, 3, 7, 31), (False, True)
            ):
                result = owner.multiply(
                    compile_full(
                        chains.double_base(scalar, budget),
                        model="hessian",
                        native_tripling=fast,
                    ),
                    point,
                    a,
                    d,
                    p,
                    budget,
                )
                self.assertFalse(result.exceptional)
                self.assertEqual(
                    hessian_image(result.point, p),
                    oracle.multiply(scalar, base, p, 0, aa),
                )

    def test_nonunit_components_and_saturated_guards(self):
        budget = InterruptBudget(seconds=3, cpu_seconds=3)
        n = 1009 * 1013
        point, a, d = models.setup(n, 0, "edwards", budget)
        program = compile_full(chains.binary(3))
        scaled = tuple(value * 1009 % n for value in point)
        with NativeFullPoints() as owner:
            result = owner.multiply(program, scaled, a, d, n, budget)
            expected = reference.multiply(
                scaled, chains.binary(3), a, d, n, budget
            )
            self.assertEqual(result, expected)
            self.assertEqual(result.factor, 1009)
            identity = (0, 1, 1, 0)
            result = owner.multiply(program, identity, a, d, n, budget)
            self.assertTrue(result.exceptional)
            self.assertIsNone(result.factor)

    def test_native_entry_formula_alternatives_and_checked_tables(self):
        budget = InterruptBudget(seconds=10, cpu_seconds=10)
        with NativeFullPoints() as owner:
            for (
                model,
                fast,
                pooled,
                normalized,
                coefficient_free,
            ) in itertools.product(
                ("edwards", "hessian"),
                (False, True),
                (False, True),
                (False, True),
                (False, True),
            ):
                point, a, d = models.setup(1009, 0, model, budget)
                for scalar in (2, 3, 31, 127):
                    chain = chains.window(scalar)
                    program = compile_full(
                        chain, model=model, native_tripling=fast
                    )
                    actual = owner.multiply(
                        program,
                        point,
                        a,
                        d,
                        1009,
                        budget,
                        pooled=pooled,
                        normalized_table=normalized,
                        coefficient_free=coefficient_free,
                    )
                    expected = reference.multiply(
                        point,
                        chain,
                        a,
                        d,
                        1009,
                        budget,
                        model=model,
                        fast=fast,
                        pooled=pooled,
                        normalized_table=normalized,
                        coefficient_free=coefficient_free,
                    )
                    self.assertEqual(actual, expected)
                    self.assertGreater(owner.native_entries, 0)
                    self.assertIn(owner.last_info["status"], (2, 3, 4))
            self.assertGreater(owner.cache_hits, 0)
            self.assertGreater(owner.registrations, 0)

    def test_actual_widths_and_retained_general_a_owners(self):
        budget = InterruptBudget(seconds=10, cpu_seconds=10)
        # Preserve the original setup-factor outcomes; only the numerical
        # point fixtures below are selected to exercise full native arithmetic.
        for digits, divisor in ((60, 19), (100, 49)):
            n = 10**digits - 11
            with self.assertRaises(_NonunitError) as stopped:
                models.setup(n, 0, "edwards", budget)
            self.assertEqual(stopped.exception.divisor, divisor)
            self.assertEqual(divisor * (n // divisor), n)
        with NativeFullPoints() as owner:
            # Fixed arithmetic fixtures whose setup reaches the intended
            # native point path. These are not curve-yield samples.
            for digits, adjustment in ((60, 17), (80, 11), (100, 17)):
                n = 10**digits - adjustment
                self.assertEqual(len(str(n)), digits)
                for model in ("edwards", "hessian"):
                    point, a, d = models.setup(n, 0, model, budget)
                    for chain in (
                        chains.binary(97),
                        chains.window(127),
                        chains.double_base(173, budget),
                    ):
                        program = compile_full(chain, model=model)
                        actual = owner.multiply(
                            program,
                            point,
                            a,
                            d,
                            n,
                            budget,
                            affine_base=True,
                            normalized_table=True,
                        )
                        expected = reference.multiply(
                            point,
                            chain,
                            a,
                            d,
                            n,
                            budget,
                            model=model,
                            affine_base=True,
                            normalized_table=True,
                        )
                        self.assertEqual(actual, expected)
                        self.assertGreater(owner.last_info["calls"], 0)

    def test_cancelled_native_work_is_charged_and_owner_reusable(self):
        budget = InterruptBudget(seconds=3, cpu_seconds=3)
        point, a, d = models.setup(1009, 0, "edwards", budget)
        program = compile_full(chains.binary(127))
        owner = NativeFullPoints(_cancel_after=2)
        before = budget.used
        try:
            with self.assertRaises(InterruptedError):
                owner.multiply(program, point, a, d, 1009, budget)
            self.assertEqual(owner.last_info["position"], 2)
            self.assertEqual(owner.last_info["status"], 5)
            self.assertGreater(budget.used - before, owner.last_info["work"])
            self.assertEqual(
                owner.lib.ecm_curve_family_faults(owner.context, 0), 0
            )
            result = owner.multiply(program, point, a, d, 1009, budget)
            expected = reference.multiply(
                point, chains.binary(127), a, d, 1009, budget
            )
            self.assertEqual(result, expected)
        finally:
            owner.close()
        owner.close()
        with self.assertRaises(RuntimeError):
            owner.multiply(program, point, a, d, 1009, budget)

    def test_invalid_membership_does_not_publish_a_prior_result(self):
        budget = InterruptBudget(seconds=3, cpu_seconds=3)
        point, a, d = models.setup(1009, 0, "edwards", budget)
        program = compile_full(chains.binary(31))
        with NativeFullPoints() as owner:
            owner.multiply(program, point, a, d, 1009, budget)
            with self.assertRaises(ValueError):
                owner.multiply(program, (0, 0, 0, 0), a, d, 1009, budget)
            self.assertEqual(owner.last_info["status"], 0)
            self.assertEqual(
                owner.multiply(program, point, a, d, 1009, budget),
                reference.multiply(
                    point, chains.binary(31), a, d, 1009, budget
                ),
            )


if __name__ == "__main__":
    unittest.main()
