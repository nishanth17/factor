"""Curve state provenance, independent scalar checks and refusal."""

import json
import unittest
from dataclasses import replace
from math import lcm
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from v2.ecm import core
from v2.ecm.curve_chain_search import ChainConfig
from v2.ecm.curve_families import _NonunitError
from v2.ecm.curve_native_optimized_search import NativeOptimizedSearch
from v2.ecm.curve_native_search import NativeChainSearch
from v2.ecm.curve_optimized_kernels import KernelResult
from v2.ecm.curve_optimized_search import OptimizedConfig
from v2.ecm.curve_state import load_export, make_continuation
from v2.ecm.curve_state_capture import (
    ChainStateProducer,
    OptimizedStateProducer,
)
from v2.ecm.curve_state_coverage import digest
from v2.ecm.native_packet import SOURCE
from v2.ecm.polynomial_continuation import Geometry
from v2.ecm.reference_native.build import WIDE_BUILD
from v2.execution.budget import Budget

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()
WIDTH_INPUTS = tuple(
    row["n"]
    for row in json.loads(
        (
            Path(__file__).parents[1]
            / "benchmarks/inputs/corpora/b4a_remaining_native_pilot_v1.json"
        ).read_text()
    )["fixtures"]
    if row["population"] == "failed"
)


def allowance(**options):
    return Budget(seconds=30, cpu_seconds=30, rss_bytes=8 * 2**30, **options)


def numerical(records):
    fields = (
        "index",
        "parameter",
        "status",
        "phase",
        "factor",
        "usable",
        "stage_one_complete",
    )
    return [{k: row.get(k) for k in fields} for row in records]


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class F2StateExportTests(unittest.TestCase):
    def test_supported_families_and_widths_match_independent_scalar_action(
        self,
    ):
        recipes = (
            (
                ChainStateProducer,
                ChainConfig(family="suyama11", strategy="precomputed"),
            ),
            (
                ChainStateProducer,
                ChainConfig(family="suyama11", strategy="mixed"),
            ),
            (
                ChainStateProducer,
                ChainConfig(family="gkl4", strategy="precomputed"),
            ),
            (ChainStateProducer, ChainConfig(family="gkl4", strategy="mixed")),
            (
                ChainStateProducer,
                ChainConfig(family="jkl_edwards", strategy="precomputed"),
            ),
            (
                ChainStateProducer,
                ChainConfig(family="jkl_edwards", strategy="mixed"),
            ),
            (OptimizedStateProducer, OptimizedConfig()),
            (OptimizedStateProducer, OptimizedConfig(family="gkl4")),
            (
                OptimizedStateProducer,
                OptimizedConfig(stage_one_model="quotient"),
            ),
            (
                OptimizedStateProducer,
                OptimizedConfig(family="gkl4", stage_one_model="quotient"),
            ),
            (
                OptimizedStateProducer,
                OptimizedConfig(
                    family="cd", stage_one_model="cd", auxiliary_reuse=False
                ),
            ),
        )
        with allowance() as budget:
            for n in WIDTH_INPUTS:
                for producer, recipe in recipes:
                    config = replace(
                        recipe, stage="stage_one", b1=31, b2=127, attempts=1
                    )
                    with producer(n, 2, config, budget) as owner:
                        result = owner.run()
                        state = owner.export_state(0)
                        data = state.to_dict(budget)
                        load_export(data, state.identity, budget)
                        self.assertEqual(
                            result["records"][0]["status"],
                            "no_factor",
                            (n, config),
                        )
                        self.assertEqual(data["status"], "ready")
                        self.assertEqual(data["continuation_entries"], 0)
                        self.assertTrue(data["programs"])
                        self.assertTrue(data["coverage"]["complete"])
                        scalar = lcm(
                            *(k for _, k in data["coverage"]["plan"]["powers"])
                        )
                        original = data["original"]
                        expected = core.scalar_multiply(
                            scalar, *original["mapped"], n, original["a24"]
                        )
                        x, z = data["completed"]["point"]
                        u, w = expected
                        self.assertEqual((x * w - u * z) % n, 0, config)

    def test_existing_search_identity_rng_outcomes_and_checkpoint_stay_equal(
        self,
    ):
        for producer, original, recipe in (
            (
                ChainStateProducer,
                NativeChainSearch,
                ChainConfig(strategy="mixed"),
            ),
            (OptimizedStateProducer, NativeOptimizedSearch, OptimizedConfig()),
        ):
            config = replace(
                recipe,
                stage="stage_one",
                b1=257,
                b2=263,
                attempts=2,
                stop_on_factor=False,
            )
            with (
                allowance() as budget,
                original(10**80 - 11, 7, config, budget) as control,
            ):
                expected = control.run()
                identity = control.identity
                old_snapshot = control.checkpoint()
            with (
                allowance() as budget,
                producer(10**80 - 11, 7, config, budget) as owner,
            ):
                actual = owner.run()
                self.assertEqual(owner.identity, identity)
                self.assertEqual(
                    numerical(actual["records"]),
                    numerical(expected["records"]),
                )
                state = owner.export_state(1).to_dict(budget)
                self.assertEqual(len(state["records_before"]), 1)
                self.assertGreater(
                    state["charges"]["end"]["work"],
                    state["charges"]["before"]["work"],
                )
            # The old class still accepts its old schema and has no producer
            # constructor or polynomial dependency in its saved semantics.
            resumed = original.from_checkpoint(old_snapshot)
            try:
                self.assertEqual(resumed.next_attempt, 2)
            finally:
                resumed.close()
                resumed.budget.close()

    def test_v4_recovery_and_initial_chart_switch_keep_exact_coverage(self):
        n = 2**127 - 1
        config = OptimizedConfig(stage="stage_one", b1=127, b2=257, attempts=1)
        for initial_chart in (False, True):
            with (
                allowance() as budget,
                OptimizedStateProducer(n, 2, config, budget) as owner,
            ):
                target = (
                    owner.setup_api if initial_chart else owner.point_kernels
                )
                method = "edwards_point" if initial_chart else "multiply"
                options = (
                    {"side_effect": _NonunitError(n, "Edwards initial chart")}
                    if initial_chart
                    else {"return_value": KernelResult(exceptional=True)}
                )
                with patch.object(target, method, **options):
                    owner.run()
                state = owner.export_state(0)
                data = state.to_dict(budget)
                load_export(data, state.identity, budget)
                self.assertEqual(data["status"], "ready")
                self.assertGreater(owner.native_prepared.native_entries, 0)
                if not initial_chart:
                    self.assertGreater(owner.native_replay.native_entries, 0)
                    self.assertTrue(
                        any(e["recovery"] for e in data["coverage"]["events"])
                    )
                self.assertTrue(data["coverage"]["complete"])
                self.assertEqual(data["continuation_entries"], 0)
                scalar = lcm(
                    *(power for _, power in data["coverage"]["plan"]["powers"])
                )
                original = data["original"]
                expected = core.scalar_multiply(
                    scalar, *original["mapped"], n, original["a24"]
                )
                x, z = data["completed"]["point"]
                u, w = expected
                self.assertEqual((x * w - u * z) % n, 0)

    def test_corruption_source_backend_coverage_original_and_build_refuse(
        self,
    ):
        with (
            allowance() as budget,
            ChainStateProducer(
                10**80 - 11,
                2,
                ChainConfig(stage="stage_one", b1=31, b2=127, attempts=1),
                budget,
            ) as owner,
        ):
            owner.run()
            state = owner.export_state(0)
            pristine = state.to_dict(budget)
            for field in (
                "n",
                "original",
                "completed",
                "coverage",
                "producer",
            ):
                damaged = json.loads(state.document)
                damaged[field] = None
                before = budget.used
                with self.assertRaises(ValueError):
                    load_export(damaged, state.identity, budget)
                self.assertGreater(budget.used, before)
            for mutation in (
                lambda d: d["producer"].update(backend="python-int"),
                lambda d: d["producer"].update(source="wrong"),
                lambda d: d["producer"].update(build={}),
                lambda d: d["coverage"].update(end=[0, 0, 0]),
                lambda d: d["original"]["full"].__setitem__(0, 0),
                lambda d: d["completed"].update(
                    a24=(d["completed"]["a24"] + 1) % d["n"]
                ),
                lambda d: d["charges"]["setup"].update(work=-1),
                lambda d: d["charges"]["setup"].update(wall=float("inf")),
                lambda d: d.update(producer=[]),
            ):
                damaged = json.loads(state.document)
                mutation(damaged)
                with self.assertRaises((ValueError, ArithmeticError)):
                    load_export(damaged, digest(damaged), budget)
            with patch("v2.ecm.curve_state.build_identity", return_value={}):
                with self.assertRaisesRegex(
                    ValueError, "source/backend/build"
                ):
                    load_export(pristine, state.identity, budget)

    def test_terminal_factors_exhaustion_and_unsupported_model_width(self):
        with allowance() as budget:
            # The original width fixture exposes a genuine stage-one factor.
            # Keep it as terminal evidence rather than demanding a ready point.
            with ChainStateProducer(
                10**60 - 17,
                2,
                ChainConfig(
                    stage="stage_one",
                    strategy="precomputed",
                    b1=31,
                    b2=127,
                    attempts=1,
                ),
                budget,
            ) as owner:
                owner.run()
                terminal = owner.export_state(0)
                data = terminal.to_dict(budget)
                self.assertIsNotNone(data["factor"])
                self.assertEqual(owner.n % data["factor"], 0)
                self.assertIsNone(data["completed"])
                load_export(data, terminal.identity, budget)
            with ChainStateProducer(
                15, 2, ChainConfig(stage="stage_one", attempts=1), budget
            ) as owner:
                owner.run()
                state = owner.export_state(0)
                data = state.to_dict(budget)
                load_export(data, state.identity, budget)
                self.assertIn(data["factor"], (3, 5))
                self.assertIsNone(data["completed"])
                with self.assertRaisesRegex(ValueError, "terminal"):
                    state.continuation_input(budget)
            for seed, status in ((5, "low_order"), (6, "saturated")):
                with ChainStateProducer(
                    1009,
                    seed,
                    ChainConfig(stage="stage_one", b1=6, b2=30, attempts=1),
                    budget,
                ) as owner:
                    owner.run()
                    state = owner.export_state(0)
                    data = state.to_dict(budget)
                    load_export(data, state.identity, budget)
                    self.assertEqual(data["status"], status)
                    self.assertIsNone(data["completed"])
                    self.assertIsNone(data["factor"])
                    with self.assertRaisesRegex(ValueError, "terminal"):
                        state.continuation_input(budget)
            with ChainStateProducer(
                10**80 - 11,
                2,
                ChainConfig(
                    family="jkl_hessian",
                    stage="stage_one",
                    b1=31,
                    b2=127,
                    attempts=2,
                    stop_on_factor=False,
                ),
                budget,
            ) as owner:
                owner.run()
                first = owner.export_state(0)
                self.assertEqual(
                    first.to_dict(budget)["completed"]["model"], "cubic-xz"
                )
                with self.assertRaisesRegex(ValueError, "general-beta"):
                    first.continuation_input(budget)
                self.assertEqual(
                    owner.export_state(1).to_dict(budget)["status"],
                    "family_exhausted",
                )
            before = budget.used
            with self.assertRaisesRegex(ValueError, "512-bit"):
                ChainStateProducer(
                    2**521 - 1, 2, ChainConfig(stage="stage_one"), budget
                )
            self.assertGreater(budget.used, before)

    def test_unit_equivalent_input_and_direct_installed_consumer(self):
        with (
            allowance() as budget,
            ChainStateProducer(
                10**80 - 11,
                2,
                ChainConfig(stage="stage_one", b1=31, b2=127, attempts=1),
                budget,
            ) as owner,
        ):
            owner.run()
            state = owner.export_state(0)
            point = state.to_dict(budget)["completed"]["point"]
            equivalent = tuple(7 * x % owner.n for x in point)
            arguments = state.continuation_input(budget, point=equivalent)
            self.assertEqual(arguments["point"], equivalent)
            self.assertTrue(
                arguments["source_id"].startswith("f2-stage-one-export-v1/")
            )
            geometry = SimpleNamespace(b1=31, b2=127)
            with patch("v2.ecm.curve_state.import_module") as imported:
                imported.return_value.NativeContinuation = lambda **kw: kw
                continuation = make_continuation(state, geometry, budget)
                self.assertEqual(continuation["point"], tuple(point))
                imported.assert_called_once_with(
                    ".native_polynomial", "v2.ecm"
                )
            with self.assertRaises(ValueError):
                state.continuation_input(budget, point=(1, 0))
            with self.assertRaises(ValueError):
                make_continuation(
                    state, SimpleNamespace(b1=31, b2=131), budget
                )

    @unittest.skipUnless(
        (WIDE_BUILD / "manifest.json").is_file(), "optional POLYNOMIAL build"
    )
    def test_actual_export_reaches_the_in_tree_polynomial_continuations(self):
        n = WIDTH_INPUTS[0]
        config = OptimizedConfig(
            family="suyama11",
            b1=2000,
            b2=81000,
            stage="stage_one",
            attempts=1,
        )
        geometry = Geometry(2000, 81000, 210, 24)
        with allowance() as budget:
            with OptimizedStateProducer(n, 2, config, budget) as producer:
                producer.run()
                state = producer.export_state(0)

            with make_continuation(state, geometry, budget) as native:
                actual = native.run()
            expected = make_continuation(
                state, geometry, budget, backend="P"
            ).run()
            self.assertEqual(actual["status"], expected["status"])
            self.assertEqual(actual["factor"], expected["factor"])
            self.assertEqual(
                actual["checkpoint"]["h"], expected["checkpoint"]["h"]
            )
            self.assertGreater(actual["counts"]["work"], 0)

    def test_pointer_free_charged_producer_resume_and_refusal(self):
        config = ChainConfig(
            stage="stage_one", b1=31, b2=127, attempts=2, stop_on_factor=False
        )
        with (
            allowance() as budget,
            ChainStateProducer(10**80 - 11, 2, config, budget) as owner,
        ):
            owner.run(max_attempts=1)
            snapshot = json.loads(json.dumps(owner.checkpoint()))
            first = owner.export_state(0).identity
            used = budget.used
        with allowance() as budget:
            with ChainStateProducer.from_checkpoint(
                snapshot, expected_identity=snapshot["identity"], budget=budget
            ) as resumed:
                self.assertEqual(resumed.export_state(0).identity, first)
                resumed.run()
                self.assertEqual(resumed.next_attempt, 2)
                self.assertGreater(budget.used, used)
            damaged = json.loads(json.dumps(snapshot))
            damaged["data"]["states"][0]["data"]["producer"]["backend"] = (
                "wrong"
            )
            before = budget.used
            with self.assertRaises(ValueError):
                ChainStateProducer.from_checkpoint(
                    damaged,
                    expected_identity=snapshot["identity"],
                    budget=budget,
                )
            self.assertGreater(budget.used, before)

    def test_interrupted_native_attempt_has_no_export_and_is_skipped_on_resume(
        self,
    ):
        owner = None

        def cancelled():
            return bool(
                owner
                and owner.native_models.last_info
                and owner.native_models.last_info.get("sequence_position", 0)
                >= 1
            )

        config = ChainConfig(
            stage="stage_one", b1=257, b2=263, attempts=2, stop_on_factor=False
        )
        with allowance(cancelled=cancelled) as budget:
            with ChainStateProducer(10**80 - 11, 2, config, budget) as owner:
                result = owner.run()
                self.assertEqual(result["records"][0]["status"], "interrupted")
                snapshot = owner.checkpoint()
                self.assertIsNone(snapshot["data"]["states"][0])
        with allowance() as budget:
            with ChainStateProducer.from_checkpoint(
                snapshot, expected_identity=snapshot["identity"], budget=budget
            ) as resumed:
                resumed.run()
                self.assertEqual(resumed.next_attempt, 2)
                self.assertEqual(resumed.records[0]["status"], "interrupted")
                self.assertEqual(
                    resumed.export_state(1).to_dict(budget)["index"], 1
                )


class CoverageRefusalTests(unittest.TestCase):
    def test_complete_boolean_alone_is_not_a_certificate(self):
        with allowance() as budget:
            with self.assertRaises((ValueError, KeyError)):
                load_export(
                    {"stage_one_complete": True, "point": [1, 1]},
                    "0" * 64,
                    budget,
                )
