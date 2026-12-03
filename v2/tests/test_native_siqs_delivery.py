"""Shipping selection, exact result conversion and unchanged default routes."""

import json
import subprocess
import sys
import unittest
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from v2.execution.budget import Budget, BudgetExhaustedError
from v2.qs.native_siqs import NativeSIQSResult
from v2.qs.native_siqs.recipes import (
    build_descriptor,
    build_options,
    select_recipe,
    validate_manifest,
)

FIXTURES = (
    (
        184588327429134665274371130716524279307810464092225802093243,
        60,
        "short",
        4287,
        69,
        1,
        300,
        0,
    ),
    (
        3769859261608038995436223980485720541822813250615483112470266436399997,
        70,
        "numeric",
        9007,
        73,
        1,
        300,
        162,
    ),
    (
        int(
            "521797001504156993266828076902523215349085476"
            "76967183606465688133194424427499101"
        ),
        80,
        "larger",
        19871,
        80,
        2,
        300,
        176,
    ),
    (
        int(
            "295126039218999126112303116838260462385902378"
            "522473820523384764385512212559047426101892383"
        ),
        90,
        "larger",
        35247,
        89,
        3,
        325,
        174,
    ),
)


def manifest(group, *, scalar=False, packed_atoms=False):
    return dict(
        build_options(group, scalar=scalar, packed_atoms=packed_atoms),
        abi=1,
        neon=not scalar,
        abi_binding={"file": "_factor_siqs_abi.abi"},
        selected_recipe=build_descriptor(
            group, scalar=scalar, packed_atoms=packed_atoms
        ),
        source={"siqs/setup.c": "checked-source"},
        compiler="test compiler",
        library_sha256="checked-image",
    )


class NativeDeliverySelectionTests(unittest.TestCase):
    def test_frozen_numerical_recipes(self):
        for n, digits, group, size, threshold, blocks, lp, dlp in FIXTURES:
            with self.subTest(digits=digits):
                selected = select_recipe(n)
                self.assertEqual(
                    (selected.digits, selected.group), (digits, group)
                )
                config = selected.config
                self.assertEqual(
                    (
                        config.factor_base_size,
                        config.threshold,
                        config.blocks,
                        config.large_prime_multiplier,
                        config.dlp_exponent100,
                    ),
                    (size, threshold, blocks, lp, dlp),
                )
                self.assertEqual(
                    (config.threads, config.seed, config.max_polynomials),
                    (10, 104729, 8_000_000),
                )
                self.assertEqual(config.dlp_denominator, 1)

    def test_packaged_eligibility_and_explicit_worker_override(self):
        for n in (True, 0, -3, 10**59 + 8, 10**60 + 7, 10**89 - 1):
            with self.subTest(n=n), self.assertRaises(ValueError):
                select_recipe(n)
        row = select_recipe(FIXTURES[0][0], threads=3, seed=19)
        self.assertEqual((row.config.threads, row.config.seed), (3, 19))

    def test_selected_manifest_and_scalar_identity(self):
        for group in ("short", "numeric", "larger"):
            for scalar in (False, True):
                data = manifest(group, scalar=scalar)
                validate_manifest(data, group)
                self.assertTrue(data["generated_word_ecm"])
                self.assertNotIn("word_ecm", data)
                self.assertNotIn("generated_full_word", data)
                self.assertNotIn("compact_atom_storage", data)
                self.assertNotIn("packed_atoms", data)
                data.pop("selected_recipe")
                with self.assertRaisesRegex(ValueError, "not the packaged"):
                    validate_manifest(data, group)
        data = manifest("short")
        data["matrix_lanczos"] = True
        with self.assertRaisesRegex(ValueError, "not the packaged"):
            validate_manifest(data, "short")

    def test_packed_atom_build_requires_larger_and_matching_manifest(self):
        data = manifest("larger", packed_atoms=True)
        validate_manifest(data, "larger")
        self.assertIs(data["selected_recipe"]["options"]["packed_atoms"], True)
        data.pop("packed_atoms")
        with self.assertRaisesRegex(ValueError, "not the packaged"):
            validate_manifest(data, "larger")

        data = manifest("numeric", packed_atoms=True)
        validate_manifest(data, "numeric")
        self.assertNotIn("packed_atoms", data)
        data["packed_atoms"] = True
        with self.assertRaisesRegex(ValueError, "invalid native SIQS packed"):
            validate_manifest(data, "numeric")

    def test_existing_default_import_does_not_load_native(self):
        code = (
            "from v2 import factor; import sys; "
            "assert 'v2.qs.native_siqs' not in sys.modules"
        )
        subprocess.run(
            [sys.executable, "-B", "-c", code], check=True, timeout=5
        )

    def test_cli_rejects_checkpoint_and_unrelated_native_options(self):
        for flags, message in (
            (
                ("--method", "native-siqs", "--resume", "/missing"),
                "does not support checkpoint/resume",
            ),
            (("--native-siqs-threads", "2"), "require --method native-siqs"),
            (
                (
                    "--method",
                    "native-siqs",
                    "--native-siqs-build-root",
                    "/missing",
                ),
                "selected native SIQS build is missing",
            ),
        ):
            with self.subTest(flags=flags):
                result = subprocess.run(
                    [
                        sys.executable,
                        "-B",
                        "-m",
                        "v2.factor",
                        str(FIXTURES[0][0]),
                        *flags,
                    ],
                    capture_output=True,
                    text=True,
                    timeout=5,
                )
                self.assertEqual(result.returncode, 2)
                self.assertIn(message, result.stderr)
                self.assertNotIn("Traceback", result.stderr)


class NativeDeliveryResultTests(unittest.TestCase):
    def test_prime_labels_unresolved_children_and_negative_reconstruction(
        self,
    ):
        from v2.qs.native_siqs.execution import _factorization

        cofactor = 10**59 + 7
        native = NativeSIQSResult(
            "factored", (3, cofactor), ("proven-prime", "unresolved"), {}
        )
        for sign in (-1, 1):
            result = _factorization(sign * 3 * cofactor, native)
            self.assertEqual(result.reconstruct(), sign * 3 * cofactor)
            self.assertEqual(result.remaining, (cofactor,))
            self.assertFalse(result.complete)
            self.assertEqual(result.factors[0].certainty.value, "proven_prime")
        result = _factorization(
            49,
            NativeSIQSResult("factored", (7, 7), ("probable-prime",) * 2, {}),
        )
        self.assertEqual(result.factors[0].exponent, 2)
        self.assertTrue(result.complete)
        self.assertFalse(result.proven)
        with self.assertRaises(ValueError):
            _factorization(49, replace(native, factors=(1, 49)))

    def test_public_api_uses_selected_owner_and_closes_on_resource_stop(self):
        from v2.factor import factorize_native_siqs

        number = 3 * (10**59 + 7)
        events = []
        stop = [False]
        data = manifest("short")

        class Owner:
            def __init__(self, n, config, *, build_directory):
                self.manifest = data
                events.append(("setup", n, config, build_directory))

            def __enter__(self):
                return self

            def __exit__(self, *exception):
                events.append(("close",))

            def run(self, *, budget):
                if stop[0]:
                    raise BudgetExhaustedError("injected stop")
                return NativeSIQSResult(
                    "factored",
                    (3, number // 3),
                    ("proven-prime", "unresolved"),
                    {"polynomials": 1},
                )

            def snapshot(self):
                return {"status": 4}

        with TemporaryDirectory() as folder:
            path = Path(folder) / "short"
            path.mkdir()
            (path / "manifest.json").write_text(json.dumps(data))
            with patch("v2.qs.native_siqs.execution.NativeSIQS", Owner):
                budget = Budget(seconds=5, rss_bytes=None)
                run = factorize_native_siqs(
                    number, build_root=folder, budget=budget
                )
                self.assertEqual(run.result.reconstruct(), number)
                self.assertEqual(
                    (run.recipe, run.backend), ("60", "native-siqs-neon")
                )
                self.assertEqual(run.build["library_sha256"], "checked-image")
                self.assertEqual(events[-1], ("close",))
                stop[0] = True
                run = factorize_native_siqs(
                    number,
                    build_root=folder,
                    budget=Budget(seconds=5, rss_bytes=None),
                )
                self.assertEqual(run.status, "cancelled")
                self.assertEqual(run.result.remaining, (number,))
                self.assertIsNotNone(run.resource_stop)
                self.assertEqual(events[-1], ("close",))
                count = len(events)
                with self.assertRaises(BudgetExhaustedError):
                    factorize_native_siqs(
                        number,
                        build_root=folder,
                        budget=Budget(seconds=0, rss_bytes=None),
                    )
                self.assertEqual(len(events), count)
