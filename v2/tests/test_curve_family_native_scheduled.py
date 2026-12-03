"""Exact v4 streaming programs and native scheduled-coordinate controls."""

import itertools
import unittest
from dataclasses import replace
from struct import pack

from v2.benchmarks.ecm.curve_family import oracle
from v2.ecm import curve_jkl
from v2.ecm import curve_optimized_kernels as reference
from v2.ecm import curve_optimized_plans as plans
from v2.ecm.curve_native_scheduled import (
    NativeScheduledPoints,
    compile_scheduled,
    verify,
)
from v2.ecm.curve_optimized_search import OptimizedConfig
from v2.ecm.native_packet import SOURCE
from v2.execution.budget import Budget
from v2.tests.resource_stops import InterruptBudget

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()
POINT = (4, 25, 1, 100)


def allowance():
    return InterruptBudget(seconds=5, cpu_seconds=5)


def power_plan(bits):
    """Exact sparse compiler output for a power of two, without a huge SSA."""
    operations = bytearray(pack("<HB", 1, 65))
    remaining = bits - 1
    while remaining:
        count = min(remaining, 65535)
        operations.extend(pack("<HB", count, 64))
        remaining -= count
    return plans.Plan(
        1 << (bits - 1), 1, bytes(operations), bits + 1, False, True
    )


class ScheduledProgramTests(unittest.TestCase):
    def test_current_compiler_recodings_and_exact_actions(self):
        budget = allowance()
        for width, sparse, scalar in itertools.product(
            range(2, 8), (False, True), range(1, 64)
        ):
            config = OptimizedConfig(signed_width=width, sparse_digits=sparse)
            plan = plans.compile_plan(scalar, config, budget)
            self.assertTrue(verify(compile_scheduled(plan)))
        for scalar in range(1, 128):
            for config in (
                OptimizedConfig(window="fractional"),
                OptimizedConfig(scalar_strategy="mixed23", signed_width=2),
            ):
                plan = plans.compile_plan(scalar, config, budget)
                self.assertTrue(verify(compile_scheduled(plan)))

    def test_whole_stage_domain_and_certificate_tampering(self):
        program = compile_scheduled(power_plan(plans.MAX_SCALAR_BITS))
        self.assertTrue(verify(program))
        self.assertLess(len(program.operations), 64)
        for changed in (
            replace(program, scalar=program.scalar + 1),
            replace(program, actions=program.actions + 1),
            replace(program, operations=b"\x00\x00A"),
            replace(program, maximum_digit=0),
        ):
            with self.assertRaises(ValueError):
                verify(changed)


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativeScheduledTests(unittest.TestCase):
    def test_variants_match_the_existing_v4_kernel_exactly(self):
        variants = (
            {},
            dict(seed_leading=False),
            dict(sparse_digits=False),
            dict(table_readdition=False),
            dict(normalized_table=True),
            dict(pooled_gcd=True),
            dict(window="fractional"),
            dict(signed_width=7),
            dict(coefficient_free=True),
            dict(reuse_chart_gcd=False),
            dict(inverse_first=False),
            dict(trusted_points=True, direct_handoff=True),
            dict(trusted_points=True, direct_handoff=True, pooled_gcd=True),
            dict(scalar_strategy="mixed23", signed_width=2),
            dict(scalar_strategy="mixed23", signed_width=2, tripling=False),
            dict(
                scalar_strategy="mixed23",
                signed_width=2,
                normalized_table=True,
                coefficient_free=True,
            ),
            dict(
                seed_leading=False,
                normalized_table=True,
                table_readdition=False,
                coefficient_free=True,
            ),
        )
        budget = allowance()
        with NativeScheduledPoints() as owner:
            for changes in variants:
                config = OptimizedConfig(**changes)
                for scalar, final in itertools.product(
                    (1, 2, 3, 7, 31, 127), (False, True)
                ):
                    plan = plans.compile_plan(scalar, config, budget)
                    actual = owner.multiply(
                        compile_scheduled(plan),
                        POINT,
                        2,
                        101,
                        config,
                        budget,
                        final=final,
                    )
                    expected = reference.multiply(
                        POINT, plan, 2, 101, config, budget, final=final
                    )
                    self.assertEqual(
                        actual, expected, (changes, scalar, final)
                    )
            self.assertGreater(owner.native_entries, 0)
            self.assertGreater(owner.cache_hits, 0)

    def test_independent_affine_oracle_full_and_fused(self):
        budget = allowance()
        checked = 0
        with NativeScheduledPoints() as owner:
            for mixed, direct in itertools.product((False, True), repeat=2):
                config = OptimizedConfig(
                    signed_width=2 if mixed else 4,
                    scalar_strategy="mixed23" if mixed else "binary",
                    direct_handoff=direct,
                    trusted_points=direct,
                )
                for scalar in (1, 2, 3, 7, 13, 31):
                    plan = plans.compile_plan(scalar, config, budget)
                    result = owner.multiply(
                        compile_scheduled(plan),
                        POINT,
                        2,
                        101,
                        config,
                        budget,
                        final=True,
                    )
                    if result.exceptional:
                        continue
                    expected = oracle.multiply(
                        scalar % 27, (80, 7), 101, 57, 13
                    )
                    x, z = result.mapped
                    self.assertEqual(
                        66 * x * pow(z, -1, 101) % 101, expected[0]
                    )
                    if result.point is not None:
                        package = curve_jkl.montgomery(
                            result.point, 100, 2, 101, budget
                        )
                        full, _, _ = oracle.montgomery_point(package, 101)
                        self.assertEqual(full, expected)
                    checked += 1
        self.assertGreaterEqual(checked, 16)

    def test_actual_widths_and_nonunit_guard_order(self):
        budget = allowance()
        with NativeScheduledPoints() as owner:
            for digits, change in ((60, 17), (80, 11), (100, 17)):
                n = 10**digits - change
                # The same exact rational point satisfies the equation at
                # every width when d is computed from its affine coordinates.
                x, y = 4, 25
                d = (y * y - x * x - 1) * pow(x * x * y * y, -1, n) % n
                point = (x, y, 1, x * y)
                config = OptimizedConfig(normalized_table=True)
                for scalar in (97, (1 << 1024) + 127):
                    plan = plans.compile_plan(scalar, config, budget)
                    actual = owner.multiply(
                        compile_scheduled(plan), point, d, n, config, budget
                    )
                    self.assertEqual(
                        actual,
                        reference.multiply(point, plan, d, n, config, budget),
                    )
            n = 101 * 103
            d = (25 * 25 - 4 * 4 - 1) * pow(4 * 4 * 25 * 25, -1, n) % n
            scaled = tuple(value * 101 % n for value in (4, 25, 1, 100))
            config = OptimizedConfig()
            plan = plans.compile_plan(31, config, budget)
            self.assertEqual(
                owner.multiply(
                    compile_scheduled(plan), scaled, d, n, config, budget
                ),
                reference.multiply(scaled, plan, d, n, config, budget),
            )

    def test_maximum_whole_stage_executes_every_native_doubling(self):
        budget = Budget(seconds=15, cpu_seconds=15, rss_bytes=8 * 2**30)
        config = OptimizedConfig(signed_width=2)
        program = compile_scheduled(power_plan(plans.MAX_SCALAR_BITS))
        with NativeScheduledPoints() as owner:
            result = owner.multiply(program, POINT, 2, 101, config, budget)
            self.assertFalse(result.exceptional)
            self.assertEqual(
                owner.last_info["doubles"], plans.MAX_SCALAR_BITS - 1
            )
            scalar = pow(2, plans.MAX_SCALAR_BITS - 1, 27)
            expected = oracle.multiply(scalar, (80, 7), 101, 57, 13)
            x, z = result.mapped
            self.assertEqual(66 * x * pow(z, -1, 101) % 101, expected[0])
        budget.close()

    def test_interrupted_tables_and_main_schedule_are_charged_and_reusable(
        self,
    ):
        for after in (2, 12):
            budget = allowance()
            config = OptimizedConfig()
            program = compile_scheduled(
                plans.compile_plan(127, config, budget)
            )
            owner = NativeScheduledPoints(_cancel_after=after)
            try:
                before = budget.used
                with self.assertRaises(InterruptedError):
                    owner.multiply(program, POINT, 2, 101, config, budget)
                self.assertGreater(budget.used, before)
                self.assertEqual(owner.last_info["position"], after)
                self.assertEqual(
                    owner.lib.ecm_curve_family_faults(owner.context, 0), 0
                )
                self.assertEqual(
                    owner.multiply(program, POINT, 2, 101, config, budget),
                    reference.multiply(
                        POINT,
                        plans.compile_plan(127, config, budget),
                        2,
                        101,
                        config,
                        budget,
                    ),
                )
            finally:
                owner.close()
            owner.close()


if __name__ == "__main__":
    unittest.main()
