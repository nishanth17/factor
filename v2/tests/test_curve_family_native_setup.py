"""Native auxiliary arithmetic, exact stream reuse and transactional state."""

import itertools
import unittest
from unittest.mock import patch

from v2.benchmarks.ecm.curve_family import oracle
from v2.ecm import curve_optimized_setup as reference
from v2.ecm.curve_families import PARAMETER_CAPACITY, _NonunitError
from v2.ecm.curve_native_setup import NativeAuxiliaryStream
from v2.ecm.curve_optimized_search import OptimizedConfig
from v2.ecm.native_packet import SOURCE
from v2.execution.budget import Budget, BudgetExhaustedError

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()


def allowance():
    # Repeated fresh owners charge library loading diagnostically. These
    # arithmetic/state comparisons have root time limits, not a recorder cap.
    return Budget(seconds=5, cpu_seconds=5, rss_bytes=8 * 2**30)


def outcome(stream, index, budget):
    try:
        return "point", stream.point(index, budget)
    except _NonunitError as error:
        return "nonunit", (int(error.divisor), error.name)


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativeAuxiliaryTests(unittest.TestCase):
    def test_parameter_hash_control_keeps_the_same_native_stream(self):
        budget = allowance()
        config = OptimizedConfig(reuse_parameter_map=False)
        expected = reference.AuxiliaryStream(101, 7, reference.SUYAMA, config)
        with NativeAuxiliaryStream(101, 7, config) as actual:
            for index in (0, 1, 2, PARAMETER_CAPACITY - 1):
                self.assertEqual(
                    actual.parameter(index), expected.parameter(index)
                )
                wanted = outcome(expected, index, budget)
                if wanted[0] == "point":
                    wanted = "point", tuple(v % 101 for v in wanted[1])
                self.assertEqual(outcome(actual, index, budget), wanted)
        budget.close()

    def test_publication_stop_keeps_incurred_work_and_committed_private_state(
        self,
    ):
        config = OptimizedConfig()
        owner = NativeAuxiliaryStream(101, 7, config)
        budget = Budget(
            seconds=5,
            cpu_seconds=5,
            rss_bytes=8 * 2**30,
            cancelled=lambda: owner.last_info is not None
            and owner.last_info["status"] == 2,
        )
        restored = None
        try:
            with self.assertRaises(BudgetExhaustedError):
                owner.point(0, budget)
            self.assertEqual(owner.statistics()["index"], 0)
            self.assertGreater(budget.used, owner.last_info["work"])
            restored = allowance()
            restored.restore_charges(
                work=budget.used, wall=budget.wall_used, cpu=budget.cpu_used
            )
            expected = reference.AuxiliaryStream(
                101, 7, reference.SUYAMA, config
            )
            expected.point(0, restored)
            self.assertEqual(
                owner.point(1, restored),
                tuple(v % 101 for v in expected.point(1, restored)),
            )
            self.assertGreater(restored.used, budget.used)
        finally:
            owner.close()
            budget.close()
            if restored is not None:
                restored.close()

    def test_all_auxiliary_flags_match_current_streams_and_failures(self):
        budget = allowance()
        for (
            family,
            reuse,
            lazy,
            cached,
            normalized,
            first,
        ) in itertools.product(
            ("suyama11", "gkl4"),
            (False, True),
            (False, True),
            (False, True),
            (False, True),
            (False, True),
        ):
            if normalized and not reuse:
                continue
            config = OptimizedConfig(
                family=family,
                auxiliary_reuse=reuse,
                lazy_auxiliary=lazy,
                cache_auxiliary_terms=cached,
                normalize_auxiliary=normalized,
                inverse_first=first,
            )
            curve = reference.SUYAMA if family == "suyama11" else reference.GKL
            for n in (101, 101 * 103):
                expected = reference.AuxiliaryStream(n, 7, curve, config)
                with NativeAuxiliaryStream(n, 7, config) as actual:
                    for index in (0, 1, 2, 5, 6):
                        wanted = outcome(expected, index, budget)
                        observed = outcome(actual, index, budget)
                        if wanted[0] == "point":
                            wanted = "point", tuple(v % n for v in wanted[1])
                        self.assertEqual(
                            observed, wanted, (family, n, index, config)
                        )
                        if reuse:
                            self.assertEqual(actual.index, expected.index)
                        self.assertEqual(
                            actual.statistics()["steps"],
                            sum(
                                (1 << i)
                                for i, entry in enumerate(expected.steps)
                                if entry is not None
                            ),
                        )
                    self.assertEqual(actual.native_entries, 5)

    def test_actual_widths_and_python_setup_boundary(self):
        budget = allowance()
        for digits, change in ((60, 17), (80, 11), (100, 17)):
            n = 10**digits - change
            for family in ("suyama11", "gkl4"):
                config = OptimizedConfig(family=family)
                curve = (
                    reference.SUYAMA if family == "suyama11" else reference.GKL
                )
                expected = reference.AuxiliaryStream(n, 11, curve, config)
                with NativeAuxiliaryStream(n, 11, config) as actual:
                    for index in (0, 1, 2, 7):
                        wanted = reference.setup(
                            n, index, expected, config, budget
                        )
                        observed = reference.setup(
                            n, index, actual, config, budget
                        )
                        self.assertEqual(observed, wanted)
                    self.assertGreater(actual.native_entries, 0)

    def test_independent_affine_auxiliary_oracles(self):
        budget = allowance()
        p = 101
        for family in ("suyama11", "gkl4"):
            config = OptimizedConfig(family=family, auxiliary_reuse=False)
            curve = reference.SUYAMA if family == "suyama11" else reference.GKL
            size = oracle.group_order(p, 0, curve.a, curve.b)
            generator = tuple(value % p for value in curve.generator)
            with NativeAuxiliaryStream(p, 3, config) as stream:
                for index in (0, 1, 2, 9):
                    x, y, z = stream.point(index, budget)
                    expected = oracle.multiply(
                        stream.parameter(index) % size,
                        generator,
                        p,
                        0,
                        curve.a,
                    )
                    if not z:
                        self.assertIsNone(expected)
                    else:
                        actual = x * pow(z, -2, p) % p, y * pow(z, -3, p) % p
                        self.assertEqual(actual, expected)

    def test_full_33_bit_endpoint_and_wrap_step(self):
        budget = allowance()
        config = OptimizedConfig()
        expected = reference.AuxiliaryStream(101, 7, reference.SUYAMA, config)
        with NativeAuxiliaryStream(101, 7, config) as actual:
            with (
                patch.object(expected, "offset", PARAMETER_CAPACITY - 1),
                patch.object(expected, "step", 1),
                patch.object(
                    actual._parameters, "offset", PARAMETER_CAPACITY - 1
                ),
                patch.object(actual._parameters, "step", 1),
            ):
                for index in (0, 1, 2):
                    wanted = outcome(expected, index, budget)
                    if wanted[0] == "point":
                        wanted = "point", tuple(v % 101 for v in wanted[1])
                    self.assertEqual(outcome(actual, index, budget), wanted)
                self.assertEqual(actual.parameter(0), PARAMETER_CAPACITY)

    def test_cancelled_update_preserves_current_and_charges_work(self):
        budget = allowance()
        config = OptimizedConfig()
        owner = NativeAuxiliaryStream(101, 7, config)
        try:
            owner.point(0, budget)
            before = owner.statistics()
            self.assertEqual(
                owner.lib.ecm_curve_family_faults(owner.context, 4), 0
            )
            charged = budget.used
            with self.assertRaises(InterruptedError):
                owner.point(1, budget)
            after = owner.statistics()
            self.assertEqual(after["index"], before["index"])
            self.assertEqual(after["parameter"], before["parameter"])
            self.assertGreater(budget.used, charged)
            self.assertEqual(
                owner.lib.ecm_curve_family_faults(owner.context, 0), 0
            )
            expected = reference.AuxiliaryStream(
                101, 7, reference.SUYAMA, config
            )
            expected.point(0, budget)
            self.assertEqual(
                owner.point(1, budget),
                tuple(v % 101 for v in expected.point(1, budget)),
            )
        finally:
            owner.close()
        owner.close()
        with self.assertRaises(RuntimeError):
            owner.point(0, budget)

    def test_lazy_and_eager_preparation_and_invalid_parameter_binding(self):
        budget = allowance()
        for lazy, expected in ((True, 1), (False, 3)):
            config = OptimizedConfig(lazy_auxiliary=lazy)
            with NativeAuxiliaryStream(1009, 7, config) as stream:
                stream.point(0, budget)
                self.assertEqual(stream.statistics()["multiplies"], expected)
                self.assertEqual(
                    stream.lib.ecm_curve_family_aux_begin(
                        stream.context, 0, 0
                    ),
                    -1,
                )
                self.assertEqual(
                    stream.lib.ecm_curve_family_aux_begin(
                        stream.context,
                        0,
                        stream.parameter(0) % PARAMETER_CAPACITY + 1,
                    ),
                    -1,
                )


if __name__ == "__main__":
    unittest.main()
