"""Exact construction/maps, transactional readiness and charged stops."""

import itertools
import pickle
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from v2.ecm import curve_optimized_setup as reference
from v2.ecm.curve_families import (
    PARAMETER_CAPACITY,
    _NonunitError,
    setup_suyama11,
)
from v2.ecm.curve_native_setup import NativeCurveSetup
from v2.ecm.curve_optimized_search import OptimizedConfig
from v2.ecm.native_packet import SOURCE
from v2.execution.budget import Budget, BudgetExhaustedError

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()


def allowance():
    return Budget(seconds=10, cpu_seconds=10, rss_bytes=8 * 2**30)


def stream(n, config, seed=7):
    curve = reference.GKL if config.family == "gkl4" else reference.SUYAMA
    return reference.AuxiliaryStream(n, seed, curve, config)


def fixed_parameter(owner, parameter=1):
    # Match a legitimate affine32 stream rather than bypassing native binding.
    owner._parameters.offset = parameter - 1
    owner._parameters.step = 1


def mapped(call):
    try:
        return "point", call()
    except _NonunitError as error:
        return "nonunit", (error.divisor, error.name)


class CheapConstructionTests(unittest.TestCase):
    def test_retained_setup_identity_cannot_be_relabelled(self):
        config = OptimizedConfig()
        with NativeCurveSetup(1009, 7, config) as owner:
            for name, value in (
                ("n", 1013),
                ("seed", 8),
                ("config", OptimizedConfig(family="gkl4")),
                ("curve", reference.GKL),
            ):
                with self.assertRaises(AttributeError):
                    setattr(owner, name, value)
            self.assertEqual(owner.n, 1009)
            self.assertEqual(owner.seed, 7)
            self.assertIs(owner.config, config)

    def test_even_bad_prime_never_loads_optional_native_code(self):
        with allowance() as budget:
            for family in ("suyama11", "gkl4"):
                config = OptimizedConfig(family=family)
                with NativeCurveSetup(202, 7, config) as owner:
                    with patch.object(
                        owner, "_ensure_loaded", side_effect=AssertionError
                    ):
                        self.assertEqual(
                            owner.setup(0, budget),
                            reference.setup(
                                202, 0, stream(202, config), config, budget
                            ),
                        )
                        self.assertEqual(owner.native_entries, 0)
                        with self.assertRaises(ValueError):
                            owner.setup(PARAMETER_CAPACITY, budget)


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativeConstructionTests(unittest.TestCase):
    def test_all_setup_flags_at_small_and_actual_decimal_widths(self):
        statuses = set()
        # Fixed arithmetic fixtures cover each ported alternative at every
        # requested width. These are not representative curve-yield samples.
        for n in (1009, 101 * 103, 10**60 - 17, 10**80 - 11, 10**100 - 17):
            with allowance() as budget:
                for values in itertools.product((False, True), repeat=8):
                    (
                        family,
                        reuse,
                        lazy,
                        cached,
                        normalized,
                        first,
                        fused,
                        hashed,
                    ) = values
                    if normalized and not reuse:
                        continue
                    config = OptimizedConfig(
                        family="gkl4" if family else "suyama11",
                        auxiliary_reuse=reuse,
                        lazy_auxiliary=lazy,
                        cache_auxiliary_terms=cached,
                        normalize_auxiliary=normalized,
                        inverse_first=first,
                        fused_setup=fused,
                        reuse_parameter_map=hashed,
                    )
                    expected = stream(n, config)
                    with NativeCurveSetup(n, 7, config) as actual:
                        for index in (0, 1, 5):
                            wanted = reference.setup(
                                n, index, expected, config, budget
                            )
                            observed = actual.setup(index, budget)
                            self.assertEqual(
                                observed, wanted, (n, index, config)
                            )
                            statuses.add(wanted[0].status)
                            if wanted[0].package is not None:
                                self.assertEqual(
                                    mapped(
                                        lambda: actual.edwards_point(budget)
                                    ),
                                    mapped(
                                        lambda: reference.edwards_point(
                                            wanted[0].package,
                                            wanted[1],
                                            budget,
                                            inverse_first=first,
                                        )
                                    ),
                                    (n, index, config),
                                )
                        self.assertEqual(
                            actual.setup_statistics()["entries"], 3
                        )
                        self.assertGreater(actual.last_info["calls"], 0)
        self.assertTrue({"usable", "factor"} <= statuses)

    def test_bad_primes_nonunits_and_saturation_match_ordered_python(self):
        reasons = set()
        statuses = set()
        with allowance() as budget:
            for n, family, fused, first in itertools.product(
                (3, 5, 7, 11, 13, 17, 43, 47, 53, 59, 101, 121, 143, 303),
                ("suyama11", "gkl4"),
                (False, True),
                (False, True),
            ):
                config = OptimizedConfig(
                    family=family, fused_setup=fused, inverse_first=first
                )
                expected = stream(n, config)
                with NativeCurveSetup(n, 7, config) as actual:
                    fixed_parameter(actual)
                    expected.offset, expected.step = 0, 1
                    for index in (0, 1, 2):
                        wanted = reference.setup(
                            n, index, expected, config, budget
                        )
                        self.assertEqual(actual.setup(index, budget), wanted)
                        reasons.add(wanted[0].reason)
                        statuses.add(wanted[0].status)
                        self.assertEqual(
                            actual.setup_statistics()["ready"],
                            int(wanted[0].status == "usable"),
                        )
                        if wanted[0].package is not None:
                            self.assertEqual(
                                mapped(lambda: actual.edwards_point(budget)),
                                mapped(
                                    lambda: reference.edwards_point(
                                        wanted[0].package,
                                        wanted[1],
                                        budget,
                                        inverse_first=first,
                                    )
                                ),
                            )
                        elif wanted[0].factor is not None:
                            factor = wanted[0].factor
                            self.assertTrue(1 < factor < n)
                            self.assertEqual(factor * (n // factor), n)
        self.assertIn("auxiliary bad reduction", reasons)
        self.assertIn("Suyama denominator", reasons)
        self.assertIn("batch denominator", reasons)
        self.assertTrue({"usable", "factor", "retry"} <= statuses)

    def test_setup_parameter_endpoint_and_wrapped_auxiliary_advance(self):
        with allowance() as budget:
            for family, n in itertools.product(
                ("suyama11", "gkl4"), (1009, 10**100 - 17)
            ):
                config = OptimizedConfig(family=family)
                expected = stream(n, config)
                expected.offset, expected.step = PARAMETER_CAPACITY - 1, 1
                with NativeCurveSetup(n, 7, config) as actual:
                    fixed_parameter(actual, PARAMETER_CAPACITY)
                    for index in (0, 1, 2):
                        self.assertEqual(
                            actual.setup(index, budget),
                            reference.setup(
                                n, index, expected, config, budget
                            ),
                        )
                    self.assertEqual(actual.parameter(0), PARAMETER_CAPACITY)

    def test_independent_suyama_constructor_and_gkl_rational_fixture(self):
        with allowance() as budget:
            for family in ("suyama11", "gkl4"):
                config = OptimizedConfig(family=family)
                with NativeCurveSetup(1009, 7, config) as owner:
                    fixed_parameter(owner)
                    outcome, d = owner.setup(0, budget)
                    self.assertEqual(outcome.status, "usable")
                    point, mapped_d = owner.edwards_point(budget)
                    self.assertEqual(mapped_d, d)
                    if family == "suyama11":
                        expected = setup_suyama11(1009, 1, budget).package
                        for field in ("affine", "a24", "curve_b", "sigma"):
                            self.assertEqual(
                                getattr(outcome.package, field),
                                getattr(expected, field),
                            )
                    else:
                        x, y, z, t = point
                        self.assertEqual(
                            d, -pow(15 * pow(8, -1, 1009), 4, 1009) % 1009
                        )
                        self.assertEqual(
                            x * pow(z, -1, 1009) % 1009,
                            28 * pow(195, -1, 1009) % 1009,
                        )
                        self.assertEqual(
                            y * pow(z, -1, 1009) % 1009,
                            3152 * pow(3495, -1, 1009) % 1009,
                        )
                        self.assertEqual((x * y - z * t) % 1009, 0)
                    self.assertEqual(owner.setup_statistics()["maps"], 1)

    def test_construction_and_map_cancellation_preserve_separate_state(self):
        with (
            allowance() as budget,
            NativeCurveSetup(1009, 7, OptimizedConfig()) as owner,
        ):
            fixed_parameter(owner)
            owner._ensure_loaded(1009, budget)
            self.assertEqual(
                owner.lib.ecm_curve_family_setup_faults(owner.context, 4), 0
            )
            before = budget.used
            with self.assertRaises(InterruptedError):
                owner.setup(0, budget)
            self.assertEqual(owner.index, 0)
            self.assertEqual(owner.setup_statistics()["ready"], 0)
            self.assertGreater(budget.used, before)
            with self.assertRaises(ValueError):
                owner.edwards_point(budget)
            owner.lib.ecm_curve_family_setup_faults(owner.context, 0)
            outcome, d = owner.setup(0, budget)
            wanted = reference.edwards_point(
                outcome.package, d, budget, inverse_first=True
            )
            for phase in (7, 8):
                owner.lib.ecm_curve_family_setup_faults(owner.context, phase)
                before = budget.used
                with self.assertRaises(InterruptedError):
                    owner.edwards_point(budget)
                self.assertEqual(owner.setup_statistics()["ready"], 1)
                self.assertEqual(owner.setup_statistics()["point_ready"], 0)
                self.assertGreaterEqual(budget.used, before)
                owner.lib.ecm_curve_family_setup_faults(owner.context, 0)
                self.assertEqual(owner.edwards_point(budget), wanted)

    def test_publication_stop_charged_restore_and_resident_mapping(self):
        owner = NativeCurveSetup(1009, 7, OptimizedConfig())
        fixed_parameter(owner)
        stopped = Budget(
            seconds=5,
            cpu_seconds=5,
            rss_bytes=8 * 2**30,
            cancelled=lambda: owner.last_info is not None
            and owner.last_info["status"] == 2,
        )
        try:
            with self.assertRaises(BudgetExhaustedError):
                owner.setup(0, stopped)
            self.assertEqual(owner.setup_statistics()["ready"], 1)
            self.assertEqual(owner.index, 0)
            self.assertGreaterEqual(stopped.used, owner.last_info["work"])
            with allowance() as restored:
                restored.restore_charges(
                    work=stopped.used,
                    wall=stopped.wall_used,
                    cpu=stopped.cpu_used,
                )
                expected = setup_suyama11(1009, 1, restored).package
                self.assertEqual(
                    owner.edwards_point(restored),
                    reference.edwards_point(
                        expected, None, restored, inverse_first=True
                    ),
                )
                self.assertGreater(restored.used, stopped.used)
        finally:
            owner.close()
            stopped.close()

    def test_unavailable_stale_partial_init_close_and_checkpoint_refusal(self):
        with allowance() as budget:
            owner = NativeCurveSetup(1009, 7, OptimizedConfig())
            with tempfile.TemporaryDirectory() as directory:
                with patch("v2.ecm.native_packet.SOURCE", Path(directory)):
                    with self.assertRaises(RuntimeError):
                        owner.setup(0, budget)
            self.assertEqual(owner.native_entries, 0)
            owner.close()
            owner.close()
            with self.assertRaises(RuntimeError):
                owner.setup(0, budget)
            with self.assertRaises(RuntimeError):
                owner.edwards_point(budget)
            with NativeCurveSetup(1009, 7, OptimizedConfig()) as actual:
                fixed_parameter(actual)
                actual._ensure_loaded(1009, budget)
                with patch.dict(
                    actual.packet.manifest, curve_family_construction_abi=0
                ):
                    with self.assertRaisesRegex(ValueError, "ABI mismatch"):
                        actual.setup(0, budget)
                self.assertEqual(actual.setup(0, budget)[0].status, "usable")
                with self.assertRaisesRegex(TypeError, "checkpoint canonical"):
                    pickle.dumps(actual)


if __name__ == "__main__":
    unittest.main()
