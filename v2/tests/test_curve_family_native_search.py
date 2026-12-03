"""Complete native exact-chain attempts, model switches and charged resume."""

import json
import pickle
import unittest
from contextlib import ExitStack
from dataclasses import replace
from math import prod
from pathlib import Path
from unittest.mock import patch

from v2.ecm import core
from v2.ecm import curve_chain_kernels as kernels
from v2.ecm import curve_cubic_continuation as cubic
from v2.ecm import curve_differential as differential
from v2.ecm import curve_jkl as jkl
from v2.ecm import curve_optimized_setup as construction
from v2.ecm.curve_chain_search import ChainConfig, ChainSearch
from v2.ecm.curve_native import source_identity
from v2.ecm.curve_native_search import NativeChainSearch
from v2.ecm.native_packet import SOURCE
from v2.execution.budget import Budget
from v2.execution.portfolio_config import close_execution_context

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()
FAMILIES = ("suyama11", "gkl4", "jkl_edwards", "jkl_hessian")


def allowance(**options):
    return Budget(seconds=15, cpu_seconds=15, rss_bytes=8 * 2**30, **options)


def outcomes(result):
    fields = (
        "index",
        "parameter",
        "status",
        "phase",
        "usable",
        "duplicate",
        "stage_one_complete",
        "factor",
        "edwards_fallbacks",
    )
    return [
        {key: record.get(key) for key in fields}
        for record in result["records"]
    ]


def python_result(n, seed, config, budget):
    search = ChainSearch(n, seed, config, budget)
    try:
        return search.run()
    finally:
        close_execution_context(search.context)


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativeSearchTests(unittest.TestCase):
    def test_unavailable_or_stale_admission_keeps_a_zero_draw_checkpoint(self):
        with (
            allowance() as budget,
            NativeChainSearch(
                2**127 - 1, 2, ChainConfig(b1=7, b2=11), budget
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
                owner.native_checks.packet.manifest, curve_family_models_abi=0
            ):
                with self.assertRaisesRegex(ValueError, "capability refused"):
                    owner.run()
            self.assertEqual(owner.next_attempt, 0)
            self.assertFalse(owner.records)
            self.assertEqual(owner.run(max_attempts=1)["attempts"], 1)

    def test_complete_families_strategies_and_finite_catalogues_match_python(
        self,
    ):
        with allowance() as budget:
            for family in FAMILIES:
                for strategy in (
                    "binary",
                    "window",
                    "double_base",
                    "precomputed",
                    "mixed",
                    "prac",
                ):
                    bound = 257 if strategy in ("mixed", "precomputed") else 17
                    config = ChainConfig(
                        family=family,
                        strategy=strategy,
                        b1=bound,
                        b2=bound + 30,
                        attempts=3,
                        stop_on_factor=False,
                    )
                    expected = python_result(1009 * 1013, 7, config, budget)
                    with NativeChainSearch(
                        1009 * 1013, 7, config, budget
                    ) as search:
                        actual = search.run()
                        self.assertEqual(
                            outcomes(actual),
                            outcomes(expected),
                            (family, strategy),
                        )
                        self.assertEqual(prod(actual["parts"]), 1009 * 1013)
                        self.assertEqual(
                            actual["arithmetic_backend"], "native-gmp"
                        )
                        self.assertGreater(actual["native_entries"], 0)
                        self.assertTrue(
                            all(
                                r["execution_backend"] == "native-gmp"
                                for r in actual["records"]
                            )
                        )

    def test_actual_widths_full_and_mixed_models_and_formula_controls(self):
        with allowance() as budget:
            for n in (10**60 - 17, 10**80 - 11, 10**100 - 17):
                for family in FAMILIES:
                    for strategy in ("window", "mixed"):
                        config = ChainConfig(
                            family=family,
                            strategy=strategy,
                            b1=31,
                            b2=127,
                            attempts=1,
                            stop_on_factor=False,
                        )
                        expected = python_result(n, 2, config, budget)
                        with NativeChainSearch(n, 2, config, budget) as search:
                            actual = search.run()
                            self.assertEqual(
                                outcomes(actual),
                                outcomes(expected),
                                (n, family, strategy),
                            )
                            self.assertEqual(prod(actual["parts"]), n)
            for family in FAMILIES:
                for options in (
                    dict(
                        fast_formulas=False,
                        pooled_gcd=False,
                        coordinate_scheduling=False,
                        fused_handoff=False,
                    ),
                    dict(
                        affine_base=True,
                        normalized_table=True,
                        cached_addends=False,
                    ),
                    dict(
                        reuse_chains=False,
                        differential_family="lucas",
                        batch_size=1,
                    ),
                    dict(differential_family="cf", batch_size=4),
                ):
                    config = ChainConfig(
                        family=family,
                        strategy="mixed",
                        b1=127,
                        b2=157,
                        attempts=1,
                        stop_on_factor=False,
                        **options,
                    )
                    expected = python_result(10007 * 10009, 3, config, budget)
                    with NativeChainSearch(
                        10007 * 10009, 3, config, budget
                    ) as search:
                        self.assertEqual(
                            outcomes(search.run()),
                            outcomes(expected),
                            (family, options),
                        )

    def test_native_search_cannot_execute_python_numerical_paths(self):
        forbidden = (
            (construction, "setup"),
            (construction, "edwards_point"),
            (construction, "inverse"),
            (jkl, "setup"),
            (jkl, "montgomery"),
            (jkl, "hessian_replay"),
            (cubic, "image"),
            (kernels, "multiply"),
            (differential, "batch"),
            (core, "scalar_multiply"),
            (core, "point_add"),
            (core, "point_double"),
            (cubic.CubicContext, "point_add"),
            (cubic.CubicContext, "point_double"),
            (cubic.CubicContext, "multiply"),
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
            for family in FAMILIES:
                for strategy in ("binary", "mixed"):
                    config = ChainConfig(
                        family=family,
                        strategy=strategy,
                        b1=31,
                        b2=127,
                        attempts=2,
                        stop_on_factor=False,
                    )
                    with NativeChainSearch(
                        10**80 - 11, 7, config, budget
                    ) as search:
                        actual = search.run()
                        self.assertNotIn(
                            "interrupted",
                            [r["status"] for r in actual["records"]],
                        )
                        self.assertGreater(search.native_entries, 0)
                        self.assertGreater(
                            search.native_models.registrations, 0
                        )

    def test_stage_one_states_and_residual_indices_match_at_each_boundary(
        self,
    ):
        with allowance() as budget:
            for family in FAMILIES:
                for strategy in ("window", "precomputed", "mixed", "prac"):
                    config = ChainConfig(
                        family=family,
                        strategy=strategy,
                        b1=257,
                        b2=263,
                        attempts=1,
                        stop_on_factor=False,
                    )
                    n = 10**80 - 11
                    python = ChainSearch(n, 9, config, budget)
                    try:
                        with NativeChainSearch(n, 9, config, budget) as native:
                            python._prepare()
                            native._prepare()
                            expected, parameter, status, factor = (
                                python._setup(0)
                            )
                            actual, nparameter, nstatus, nfactor = (
                                native._setup(0)
                            )
                            self.assertEqual(
                                (nparameter, nstatus, nfactor),
                                (parameter, status, factor),
                            )
                            if status != "usable":
                                continue
                            while (
                                expected["phase"] == "stage_one"
                                and not expected["done"]
                            ):
                                native._advance(actual)
                                python._advance(expected)
                                # A retained native call can finish several
                                # logical scalars. Advance the independent
                                # scalar oracle to that exact coverage only.
                                while (
                                    not expected["done"]
                                    and expected["phase"] == "stage_one"
                                    and (
                                        expected["prefix_index"]
                                        < actual["prefix_index"]
                                        or expected["power_index"]
                                        < actual["power_index"]
                                    )
                                ):
                                    python._advance(expected)
                                for key in (
                                    "prefix_index",
                                    "power_index",
                                    "montgomery_only",
                                    "done",
                                    "factor",
                                    "phase",
                                ):
                                    self.assertEqual(
                                        actual[key],
                                        expected[key],
                                        (family, strategy, key),
                                    )
                                if actual["done"]:
                                    break
                                if actual.get("montgomery_only"):
                                    x, z = actual["value"]
                                    u, w = expected["value"]
                                    self.assertEqual((x * w - u * z) % n, 0)
                                else:
                                    x, y, z = actual["full_point"][:3]
                                    u, v, w = expected["full_point"][:3]
                                    self.assertEqual((x * w - u * z) % n, 0)
                                    self.assertEqual((y * w - v * z) % n, 0)
                    finally:
                        close_execution_context(python.context)

    def test_pointer_free_source_bound_checkpoint_resume_and_censored_attempt(
        self,
    ):
        config = ChainConfig(
            family="gkl4",
            strategy="mixed",
            b1=127,
            b2=257,
            attempts=4,
            stop_on_factor=False,
        )
        n = 10**60 - 17
        with (
            allowance() as budget,
            NativeChainSearch(n, 7, config, budget) as search,
        ):
            first = search.run(max_attempts=1)
            snapshot = json.loads(json.dumps(search.checkpoint()))
            self.assertEqual(snapshot["next_attempt"], 1)
            with self.assertRaisesRegex(TypeError, "checkpoint canonical"):
                pickle.dumps(search)
        restored = NativeChainSearch.from_checkpoint(snapshot)
        try:
            self.assertFalse(restored._compiled)
            result = restored.run()
            self.assertEqual(result["attempts"], 4)
            self.assertGreater(result["work"], first["work"])
            with allowance() as budget:
                expected = python_result(n, 7, config, budget)
            self.assertEqual(outcomes(result), outcomes(expected))
            with self.assertRaises(ValueError):
                ChainSearch.from_checkpoint(snapshot)
            damaged = dict(snapshot, identity="0" * 64)
            with self.assertRaisesRegex(ValueError, "identity"):
                NativeChainSearch.from_checkpoint(damaged)
        finally:
            restored.close()
            restored.budget.close()
        restored.close()
        with self.assertRaises(RuntimeError):
            restored.run()

        owner = None
        with allowance(
            cancelled=lambda: owner is not None
            and owner.native_models.native_entries > 0
        ) as budget:
            owner = NativeChainSearch(n, 7, config, budget)
            try:
                stopped = owner.run()
                censored = stopped["attempts"] - 1
                self.assertGreaterEqual(censored, 0)
                self.assertEqual(
                    stopped["records"][censored]["status"], "interrupted"
                )
                self.assertEqual(
                    outcomes(stopped)[:censored], outcomes(expected)[:censored]
                )
                snapshot = json.loads(json.dumps(owner.checkpoint()))
                self.assertTrue(snapshot["seen"])
                self.assertGreater(snapshot["budget"]["used"], 0)
            finally:
                owner.close()
        restored = NativeChainSearch.from_checkpoint(snapshot)
        try:
            result = restored.run()
            self.assertEqual(
                result["records"][censored]["status"], "interrupted"
            )
            self.assertEqual(result["attempts"], 4)
            self.assertEqual(
                outcomes(result)[censored + 1 :],
                outcomes(expected)[censored + 1 :],
            )
        finally:
            restored.close()
            restored.budget.close()

    def test_unsupported_backend_and_cubic_pairing_refuse(self):
        with allowance() as budget:
            config = ChainConfig(b1=17, b2=43)
            with self.assertRaises(ValueError):
                NativeChainSearch(
                    1009, 0, replace(config, backend="gmpy2"), budget
                )
            with self.assertRaisesRegex(ValueError, "uncertified"):
                replace(config, family="jkl_hessian", pair_distance=4)

    def test_snapshot_identity_binds_scalar_catalogue_and_native_source(self):
        with allowance() as budget:
            config = ChainConfig(b1=7, b2=11)
            with NativeChainSearch(1009, 0, config, budget) as owner:
                snapshot = owner.checkpoint()
            baseline = source_identity()
            read_bytes = Path.read_bytes

            def changed_catalogue(path):
                data = read_bytes(path)
                return (
                    data + b"\n"
                    if path.name == "curve_chain_data.py"
                    else data
                )

            try:
                with patch.object(Path, "read_bytes", changed_catalogue):
                    source_identity.cache_clear()
                    self.assertNotEqual(source_identity(), baseline)
                    with self.assertRaisesRegex(ValueError, "identity"):
                        NativeChainSearch.from_checkpoint(snapshot)
            finally:
                source_identity.cache_clear()
            self.assertEqual(source_identity(), baseline)


if __name__ == "__main__":
    unittest.main()
