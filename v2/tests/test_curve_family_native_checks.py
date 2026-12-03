"""Exact native search-boundary checks and disposable duplicate history."""

import pickle
import unittest
from math import gcd
from types import SimpleNamespace
from unittest.mock import patch

from v2.ecm.curve_families import _NonunitError
from v2.ecm.curve_handoff import montgomery_handoff
from v2.ecm.curve_native_checks import NativeCurveChecks
from v2.ecm.curve_optimized_kernels import check_chart
from v2.ecm.curve_optimized_search import OptimizedConfig, OptimizedSearch
from v2.ecm.curve_optimized_setup import inverse
from v2.ecm.native_packet import SOURCE
from v2.execution.budget import Budget, BudgetExhaustedError

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()
IDENTITY = "1" * 64


def allowance():
    return Budget(seconds=10, cpu_seconds=10, rss_bytes=8 * 2**30)


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativeChecksTests(unittest.TestCase):
    def test_trusted_handoff_preserves_light_guard_order_and_omitted_work(
        self,
    ):
        with allowance() as budget, NativeCurveChecks() as owner:
            for n in range(3, 36, 2):
                control = SimpleNamespace(
                    config=OptimizedConfig(trusted_points=True),
                    n=n,
                    budget=budget,
                )
                for point in (
                    (0, 0),
                    (0, 1),
                    (1, 0),
                    (2, 1),
                    (n // 3, n // 5),
                ):
                    job = dict(a24=2, value=point, v4_curve_verified=True)
                    expected = OptimizedSearch._handoff(control, job, IDENTITY)
                    self.assertEqual(
                        owner.handoff(
                            n, 2, point, IDENTITY, budget, trusted=True
                        ),
                        expected,
                    )
            before = budget.used
            owner.handoff(1009, 2, (2, 1), IDENTITY, budget, trusted=True)
            light_work = budget.used - before
            before = budget.used
            owner.handoff(1009, 2, (2, 1), IDENTITY, budget)
            self.assertEqual(budget.used - before, light_work + 2)

    def test_all_small_charts_and_named_factor_order_match_python(self):
        with allowance() as budget, NativeCurveChecks() as owner:
            for n in range(3, 26, 2):
                for x in range(n):
                    for z in range(n):
                        actual = owner.chart((x, z), n, budget)
                        expected = check_chart((x, z), n, budget)
                        self.assertEqual(actual, expected, (n, x, z))
                        if actual[1]:
                            self.assertEqual(actual[1] * (n // actual[1]), n)
            self.assertEqual(owner.chart((5, 3), 15, budget), (None, 5))
            self.assertEqual(owner.chart((0, 1), 15, budget), ((0, 1), None))
            self.assertEqual(owner.chart((1, 0), 15, budget), (None, None))

    def test_handoff_matches_order_saturation_low_order_and_singularity(self):
        with allowance() as budget, NativeCurveChecks() as owner:
            for n in range(3, 50, 2):
                points = ((0, 0), (0, 1), (1, 0), (2, 1), (n // 3, n // 5))
                for a24 in range(n):
                    for point in points:
                        try:
                            expected = montgomery_handoff(
                                n, a24, point, IDENTITY, budget
                            )
                        except ValueError:
                            with self.assertRaisesRegex(
                                ValueError, "singular Montgomery handoff"
                            ):
                                owner.handoff(n, a24, point, IDENTITY, budget)
                        else:
                            self.assertEqual(
                                owner.handoff(n, a24, point, IDENTITY, budget),
                                expected,
                                (n, a24, point),
                            )
            result = owner.handoff(15, 2, (5, 3), IDENTITY, budget)
            self.assertEqual(result.factor, 3)

    def test_actual_width_projective_maps_and_inverse_nonunits(self):
        with allowance() as budget, NativeCurveChecks() as owner:
            for n in (10**60 - 17, 10**80 - 11, 10**100 - 17):
                for y, z in ((1, 2), (n - 1, 2), (2, 2), (2, 0)):
                    point = (1, y, z, None)
                    expected = check_chart(
                        ((z + y) % n, (z - y) % n), n, budget
                    )
                    self.assertEqual(
                        owner.chart(point, n, budget, edwards=True), expected
                    )
            for n in range(3, 36, 2):
                for value in range(n):
                    if gcd(value, n) == 1:
                        self.assertEqual(
                            owner.inverse(value, n, budget),
                            inverse(value, n, budget),
                        )
                    else:
                        with self.assertRaises(_NonunitError) as native:
                            owner.inverse(value, n, budget)
                        with self.assertRaises(_NonunitError) as python:
                            inverse(value, n, budget)
                        self.assertEqual(
                            (native.exception.divisor, native.exception.name),
                            (python.exception.divisor, python.exception.name),
                        )

    def test_retained_duplicate_equivalence_history_capacity_and_full_modulus(
        self,
    ):
        with allowance() as budget, NativeCurveChecks() as owner:
            seen = {}
            self.assertFalse(
                owner.duplicate(10007, 0, (2, 1), budget, seen=seen)
            )
            self.assertTrue(
                owner.duplicate(10007, 0, (6, 3), budget, seen=seen)
            )
            self.assertFalse(
                owner.duplicate(10007, 1, (2, 1), budget, seen=seen)
            )
            self.assertEqual(seen, {0: [(2, 1)], 1: [(2, 1)]})
            for a24 in range(2, 1024):
                self.assertFalse(owner.duplicate(10007, a24, (2, 1), budget))
            self.assertTrue(owner.duplicate(10007, 0, (4, 2), budget))
            with self.assertRaisesRegex(ValueError, "history refused"):
                owner.duplicate(10007, 1024, (2, 1), budget)
            with self.assertRaisesRegex(ValueError, "history refused"):
                owner.duplicate(10009, 0, (2, 1), budget)

        # A new owner rehydrates only canonical state, retaining earlier costs.
        with allowance() as budget, NativeCurveChecks() as owner:
            for a24, points in seen.items():
                for point in points:
                    self.assertFalse(
                        owner.duplicate(10007, a24, point, budget)
                    )
            self.assertTrue(owner.duplicate(10007, 0, (6, 3), budget))

    def test_cancellation_commits_charges_and_history_before_stoppable_output(
        self,
    ):
        owner = NativeCurveChecks()
        budget = Budget(
            seconds=5,
            cpu_seconds=5,
            rss_bytes=8 * 2**30,
            cancelled=lambda: owner.native_entries > 0,
        )
        seen = {}
        try:
            with self.assertRaises(BudgetExhaustedError):
                owner.duplicate(10007, 3, (2, 1), budget, seen=seen)
            self.assertEqual(seen, {3: [(2, 1)]})
            self.assertGreater(budget.used, 0)
            with allowance() as restored:
                restored.restore_charges(
                    work=budget.used,
                    wall=budget.wall_used,
                    cpu=budget.cpu_used,
                )
                self.assertTrue(owner.duplicate(10007, 3, (6, 3), restored))
                with patch.dict(
                    owner.packet.manifest, curve_family_checks_abi=0
                ):
                    with self.assertRaisesRegex(ValueError, "ABI mismatch"):
                        owner.chart((2, 1), 10007, restored)
            with self.assertRaisesRegex(TypeError, "checkpoint canonical"):
                pickle.dumps(owner)
        finally:
            owner.close()
            budget.close()
        owner.close()
        with allowance() as budget:
            with self.assertRaises(RuntimeError):
                owner.chart((2, 1), 10007, budget)


if __name__ == "__main__":
    unittest.main()
