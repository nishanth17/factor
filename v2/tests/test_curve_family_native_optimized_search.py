"""Whole v4 native packages, flags, recovery/fallback and durable attempts."""

import json
import pickle
import unittest
from contextlib import ExitStack
from dataclasses import fields, replace
from math import prod
from unittest.mock import patch

from v2.ecm import core, curve_quotients
from v2.ecm import curve_optimized_kernels as kernels
from v2.ecm import curve_optimized_setup as construction
from v2.ecm.curve_families import _NonunitError
from v2.ecm.curve_native_optimized_search import NativeOptimizedSearch
from v2.ecm.curve_optimized_kernels import KernelResult
from v2.ecm.curve_optimized_search import OptimizedConfig, OptimizedSearch
from v2.ecm.native_packet import SOURCE
from v2.execution.budget import Budget
from v2.execution.portfolio_config import close_execution_context

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()
RECIPES = (
    ("suyama11", "edwards"),
    ("gkl4", "edwards"),
    ("suyama11", "quotient"),
    ("gkl4", "quotient"),
    ("cd", "cd"),
)


def allowance(**options):
    return Budget(seconds=20, cpu_seconds=20, rss_bytes=8 * 2**30, **options)


def configuration(family="suyama11", model="edwards", **options):
    return OptimizedConfig(
        family=family,
        stage_one_model=model,
        auxiliary_reuse=family != "cd",
        b1=31,
        b2=71,
        attempts=2,
        stop_on_factor=False,
        **options,
    )


def outcomes(result):
    keys = (
        "index",
        "parameter",
        "status",
        "phase",
        "usable",
        "duplicate",
        "stage_one_complete",
        "factor",
        "formula_model",
        "formula_chunks",
        "edwards_fallbacks",
        "edwards_fallback_reason",
        "setup_reason",
    )
    return [{key: row.get(key) for key in keys} for row in result["records"]]


def control(n, seed, config, budget):
    search = OptimizedSearch(n, seed, config, budget)
    try:
        return search.run()
    finally:
        close_execution_context(search.context)


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativeOptimizedSearchTests(unittest.TestCase):
    def test_unavailable_or_stale_admission_keeps_a_zero_draw_checkpoint(self):
        with (
            allowance() as budget,
            NativeOptimizedSearch(
                2**127 - 1, 2, configuration(), budget
            ) as owner,
        ):
            with patch.object(
                owner.native_checks.packet, "available", return_value=False
            ):
                with self.assertRaises(RuntimeError):
                    owner.run()
            self.assertEqual(owner.next_attempt, 0)
            self.assertFalse(owner.records)
            self.assertEqual(
                json.loads(json.dumps(owner.checkpoint()))["next_attempt"], 0
            )
            self.assertGreater(budget.used, 0)
            owner.native_checks._ensure_loaded(owner.n, budget)
            with patch.dict(
                owner.native_checks.packet.manifest,
                curve_family_schedule_abi=0,
            ):
                with self.assertRaisesRegex(ValueError, "capability refused"):
                    owner.run()
            self.assertEqual(owner.next_attempt, 0)
            self.assertFalse(owner.records)
            self.assertEqual(owner.run(max_attempts=1)["attempts"], 1)

    def test_all_packages_complete_calls_at_small_and_actual_widths(self):
        with allowance() as budget:
            for n in (1009 * 1013, 10**60 - 17, 10**80 - 11, 10**100 - 17):
                for family, model in RECIPES:
                    config = configuration(family, model)
                    expected = control(n, 3, config, budget)
                    with NativeOptimizedSearch(n, 3, config, budget) as owner:
                        actual = owner.run()
                        self.assertEqual(
                            outcomes(actual),
                            outcomes(expected),
                            (n, family, model),
                        )
                        self.assertEqual(prod(actual["parts"]), n)
                        self.assertGreater(actual["native_entries"], 0)
                        self.assertEqual(
                            actual["arithmetic_backend"], "native-gmp"
                        )

    def test_setup_formula_recoding_and_kummer_controls_match_python(self):
        n = 2**127 - 1
        with allowance() as budget:
            for family in ("suyama11", "gkl4"):
                baseline = configuration(family)
                for field in fields(baseline):
                    name, value = field.name, getattr(baseline, field.name)
                    if type(value) is not bool or name in (
                        "stop_on_factor",
                        "native_first_double",
                        "normalize_difference",
                    ):
                        continue
                    changes = {name: not value}
                    if name == "direct_handoff":
                        changes["trusted_points"] = True
                    config = replace(baseline, **changes)
                    expected = control(n, 2, config, budget)
                    with NativeOptimizedSearch(n, 2, config, budget) as owner:
                        self.assertEqual(
                            outcomes(owner.run()),
                            outcomes(expected),
                            (family, changes),
                        )
                        if not config.reuse_chunk_plans:
                            self.assertFalse(owner._compiled)
                            self.assertFalse(owner.native_scheduled._programs)
                for changes in (
                    dict(signed_width=2),
                    dict(signed_width=7),
                    dict(window="fractional"),
                    dict(scalar_strategy="mixed23", signed_width=2),
                    dict(chunk_size=0),
                    dict(chunk_size=32),
                    dict(chunk_size=1024),
                    dict(stage="stage_one"),
                ):
                    config = replace(baseline, **changes)
                    expected = control(n, 2, config, budget)
                    with NativeOptimizedSearch(n, 2, config, budget) as owner:
                        self.assertEqual(
                            outcomes(owner.run()),
                            outcomes(expected),
                            (family, changes),
                        )
            for family, model in RECIPES[2:]:
                for changes in (
                    dict(differential_formula="squares"),
                    dict(normalize_difference=True),
                    dict(inverse_first=False),
                    dict(native_first_double=False),
                    dict(reuse_chunk_plans=False),
                ):
                    config = replace(configuration(family, model), **changes)
                    expected = control(n, 2, config, budget)
                    with NativeOptimizedSearch(n, 2, config, budget) as owner:
                        self.assertEqual(
                            outcomes(owner.run()),
                            outcomes(expected),
                            (family, changes),
                        )

    def test_every_chunk_state_cursor_and_scale_match(self):
        with allowance() as budget:
            for family, model in RECIPES:
                config = replace(configuration(family, model), b1=127, b2=257)
                python = OptimizedSearch(2**127 - 1, 9, config, budget)
                try:
                    with NativeOptimizedSearch(
                        2**127 - 1, 9, config, budget
                    ) as native:
                        python._prepare()
                        native._prepare()
                        expected, parameter, status, factor = python._setup(0)
                        actual, nparameter, nstatus, nfactor = native._setup(0)
                        self.assertEqual(
                            (nparameter, nstatus, nfactor),
                            (parameter, status, factor),
                        )
                        self.assertEqual(status, "usable")
                        while (
                            expected["phase"] == "stage_one"
                            and not expected["done"]
                        ):
                            python._advance(expected)
                            native._advance(actual)
                            for key in (
                                "cursor",
                                "powers",
                                "v4_chunk",
                                "phase",
                                "done",
                                "factor",
                                "edwards_fallbacks",
                            ):
                                self.assertEqual(
                                    actual[key],
                                    expected[key],
                                    (family, model, key),
                                )
                            x, z = actual["value"]
                            u, w = expected["value"]
                            self.assertEqual((x * w - u * z) % native.n, 0)
                            if (
                                "edwards_point" in actual
                                and not actual["done"]
                            ):
                                p, q = (
                                    actual["edwards_point"],
                                    expected["edwards_point"],
                                )
                                if len(p) == 4:
                                    self.assertEqual(
                                        (p[0] * q[2] - q[0] * p[2]) % native.n,
                                        0,
                                    )
                                    self.assertEqual(
                                        (p[1] * q[2] - q[1] * p[2]) % native.n,
                                        0,
                                    )
                                else:
                                    self.assertEqual(
                                        (p[0] * q[1] - q[0] * p[1]) % native.n,
                                        0,
                                    )
                finally:
                    close_execution_context(python.context)

    def test_saved_chunk_recovery_and_initial_chart_fallback_stay_native(self):
        with allowance() as budget:
            n = 2**127 - 1
            config = replace(configuration(), b1=127, b2=257)
            python = OptimizedSearch(n, 2, config, budget)
            try:
                with NativeOptimizedSearch(n, 2, config, budget) as native:
                    with (
                        patch.object(
                            python.point_kernels,
                            "multiply",
                            return_value=KernelResult(exceptional=True),
                        ),
                        patch.object(
                            native.point_kernels,
                            "multiply",
                            return_value=KernelResult(exceptional=True),
                        ),
                    ):
                        expected = python.run()
                        actual = native.run()
                    self.assertEqual(outcomes(actual), outcomes(expected))
                    self.assertGreater(native.native_replay.native_entries, 0)
                    self.assertGreater(
                        native.native_prepared.native_entries, 0
                    )
            finally:
                close_execution_context(python.context)
            python = OptimizedSearch(n, 2, config, budget)
            try:
                with NativeOptimizedSearch(n, 2, config, budget) as native:
                    with (
                        patch.object(
                            python.setup_api,
                            "edwards_point",
                            side_effect=_NonunitError(
                                n, "Edwards initial chart"
                            ),
                        ),
                        patch.object(
                            native.setup_api,
                            "edwards_point",
                            side_effect=_NonunitError(
                                n, "Edwards initial chart"
                            ),
                        ),
                    ):
                        expected = python.run()
                        actual = native.run()
                    self.assertEqual(outcomes(actual), outcomes(expected))
                    self.assertGreater(
                        native.native_prepared.native_entries, 0
                    )
            finally:
                close_execution_context(python.context)

    def test_no_python_numerics_can_execute_and_resume_keeps_charges(self):
        forbidden = (
            (construction, "setup"),
            (construction, "edwards_point"),
            (construction, "inverse"),
            (kernels, "multiply"),
            (curve_quotients, "setup_cd"),
            (curve_quotients, "quotient_package"),
            (curve_quotients, "multiply"),
            (core, "scalar_multiply"),
            (core, "point_add"),
            (core, "point_double"),
        )
        with allowance() as budget, ExitStack() as patches:
            for module, name in forbidden:
                patches.enter_context(
                    patch.object(
                        module,
                        name,
                        side_effect=AssertionError("Python numerical path"),
                    )
                )
            for family, model in RECIPES:
                with NativeOptimizedSearch(
                    2**127 - 1, 2, configuration(family, model), budget
                ) as owner:
                    result = owner.run()
                    self.assertGreater(result["native_entries"], 0)
                    self.assertNotIn(
                        "interrupted", [r["status"] for r in result["records"]]
                    )
        config = replace(configuration("gkl4"), attempts=3)
        with (
            allowance() as budget,
            NativeOptimizedSearch(2**127 - 1, 7, config, budget) as owner,
        ):
            first = owner.run(max_attempts=1)
            snapshot = json.loads(json.dumps(owner.checkpoint()))
            with self.assertRaisesRegex(TypeError, "checkpoint canonical"):
                pickle.dumps(owner)
        restored = NativeOptimizedSearch.from_checkpoint(snapshot)
        try:
            self.assertFalse(restored._compiled)
            actual = restored.run()
            self.assertGreater(actual["work"], first["work"])
            with allowance() as budget:
                self.assertEqual(
                    outcomes(actual),
                    outcomes(control(2**127 - 1, 7, config, budget)),
                )
            with self.assertRaises(ValueError):
                OptimizedSearch.from_checkpoint(snapshot)
        finally:
            restored.close()
            restored.budget.close()
        restored.close()
        with self.assertRaises(RuntimeError):
            restored.run()
        owner = None
        with allowance(
            cancelled=lambda: owner is not None
            and owner.native_scheduled.native_entries > 0
        ) as budget:
            owner = NativeOptimizedSearch(2**127 - 1, 7, config, budget)
            stopped = owner.run()
            self.assertEqual(stopped["records"][-1]["status"], "interrupted")
            snapshot = json.loads(json.dumps(owner.checkpoint()))
            owner.close()
        restored = NativeOptimizedSearch.from_checkpoint(snapshot)
        try:
            actual = restored.run()
            self.assertEqual(actual["records"][0]["status"], "interrupted")
            self.assertEqual(actual["attempts"], 3)
        finally:
            restored.close()
            restored.budget.close()


if __name__ == "__main__":
    unittest.main()
