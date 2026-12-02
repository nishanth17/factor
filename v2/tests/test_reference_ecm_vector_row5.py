"""Verify the optional five-limb polynomial image and its saved identity."""

import unittest
from unittest.mock import patch

from v2.ecm.reference_native.build import build_directory, source_hashes
from v2.ecm.reference_native.executor import ReferenceECMExecutor
from v2.ecm.reference_native.owner import NativeECM
from v2.execution.budget import Budget
from v2.portfolio import PortfolioConfig

# The ordered Suyama start supplies a previously verified 80-digit
# stage-two hit. This width exercises the five-limb PRAC dispatch.
N = int(
    "262569841271159372879238387071978903797"
    "13667951575597850491833516829020736266963"
)
SIGMA = 2525073948655663641
FACTOR = 48983675828498853361
B1, B2 = 80_000, 13_000_000
STANDARD = build_directory(polynomial=True, arm64_prac=True)
VECTOR = build_directory(polynomial=True, arm64_prac=True, vector_row5=True)


def packed(values):
    width = (N.bit_length() + 7) // 8
    return b"".join(value.to_bytes(width, "big") for value in values)


class FiveLimbImageScopeTests(unittest.TestCase):
    def test_vector_image_extends_only_its_own_hashes(self):
        regular = source_hashes(polynomial=True, arm64_prac=True)
        tuned = source_hashes(
            polynomial=True, arm64_prac=True, vector_row5=True
        )
        self.assertEqual(
            tuned.keys() - regular.keys(),
            {"point_arm64_vector5.c", "prac_vector_row5.S"},
        )
        self.assertEqual({key: tuned[key] for key in regular}, regular)
        self.assertEqual(VECTOR, STANDARD / "vector-row5")

    def test_vector_image_requires_arm64_polynomial_prac(self):
        with self.assertRaisesRegex(ValueError, "ARM64 polynomial PRAC"):
            build_directory(vector_row5=True, arm64_prac=True)
        with self.assertRaisesRegex(ValueError, "ARM64 polynomial PRAC"):
            ReferenceECMExecutor(vector_row5=True, stage_one="prac-arm64")
        with Budget(seconds=5) as budget:
            with self.assertRaisesRegex(ValueError, "ARM64 polynomial PRAC"):
                NativeECM(B1, B2, budget, vector_row5=True)


@unittest.skipUnless(
    all((path / "manifest.json").is_file() for path in (STANDARD, VECTOR)),
    "native five-limb polynomial builds",
)
class NativeFiveLimbPolynomialTests(unittest.TestCase):
    def open_owner(self, budget, *, vector, workers=1, **options):
        return NativeECM(
            B1,
            B2,
            budget,
            stage_one="prac-arm64",
            polynomial=(6930, 720),
            polynomial_codec="rns",
            polynomial_extension="dickson-3",
            vector_row5=vector,
            workers=workers,
            **options,
        )

    def test_scalar_vector_image_recovers_exact_stage_two_factor(self):
        results = []
        for vector in (False, True):
            with (
                Budget(seconds=5) as budget,
                self.open_owner(budget, vector=vector) as owner,
            ):
                result = owner.run(N, (SIGMA,), budget)
                results.append((result, budget.used, owner.polynomial_work))
        self.assertEqual(results[0], results[1])
        result = results[1][0]
        self.assertEqual((result.factor, result.factor_stage), (FACTOR, 2))
        self.assertEqual(FACTOR * result.cofactor, N)

    def test_team_vector_checkpoint_binds_build_and_paid_prefix(self):
        skip = b"\x00\x03" + packed((0, 0, 0, 0))
        records = skip * 2 + b"\x02\x01" + packed((0, 0, 0, SIGMA))
        with Budget(seconds=5) as first:
            publish = first.publication

            def stop_after_wave():
                publish()
                first.cancelled = lambda: True

            with (
                self.open_owner(first, vector=True, workers=2) as owner,
                patch.object(first, "publication", stop_after_wave),
            ):
                stopped = owner.run_charts(N, records, first)
                self.assertEqual(stopped.completed, 2)
                self.assertEqual(stopped.reason, "cancelled")
                self.assertEqual(first.used, 2)
                self.assertEqual(
                    stopped.checkpoint["payload"]["identity"]["build"],
                    owner.build,
                )

        with (
            Budget(seconds=5) as ordinary,
            self.open_owner(ordinary, vector=False, workers=2) as owner,
            self.assertRaisesRegex(ValueError, "checkpoint identity"),
        ):
            owner.run_charts(
                N, records, ordinary, checkpoint=stopped.checkpoint
            )

        with (
            Budget(seconds=5) as resumed,
            self.open_owner(resumed, vector=True, workers=2) as owner,
        ):
            actual = owner.run_charts(
                N, records, resumed, checkpoint=stopped.checkpoint
            )
            paid = resumed.used
        with (
            Budget(seconds=5) as fresh,
            self.open_owner(fresh, vector=True, workers=2) as owner,
        ):
            self.assertEqual(owner.run_charts(N, records, fresh), actual)
            self.assertEqual(fresh.used, paid)
        self.assertEqual((actual.factor, actual.factor_stage), (FACTOR, 2))
        self.assertEqual(actual.completed, 3)

    def test_portfolio_vector_flag_only_selects_polynomial_tiers(self):
        common = dict(
            stage_one="prac-arm64",
            polynomial_tiers=((B1, B2, 6930, 720, "rns"),),
            polynomial_extension="dickson-3",
        )
        ordinary = ReferenceECMExecutor(seed=17, **common)
        vector = ReferenceECMExecutor(seed=17, vector_row5=True, **common)
        self.assertNotEqual(ordinary.identity, vector.identity)
        config = PortfolioConfig(
            ecm_kernel="python", ecm_tiers=((200, 7700, 2), (B1, B2, 1))
        )
        results = []
        for executor in (ordinary, vector):
            with Budget(seconds=5) as budget:
                result = executor.run(N, config=config, budget=budget)
                results.append((result, budget.used))
        (control, original_paid), (candidate, candidate_paid) = results
        self.assertEqual(candidate.divisor, control.divisor)
        self.assertEqual(candidate.reason, control.reason)
        self.assertEqual(candidate_paid, original_paid)
        control_stats = control.stats["ecm_execution"]
        stats = candidate.stats["ecm_execution"]
        self.assertEqual(control_stats["build"], stats["build"])
        self.assertIsNotNone(stats["polynomial_build"])
        self.assertNotEqual(
            control_stats["polynomial_build"], stats["polynomial_build"]
        )
        first, second = stats["tier_decisions"]
        self.assertNotIn("vector_row5", first)
        self.assertIs(second["vector_row5"], True)

    @unittest.skipUnless(
        all(
            (path / "edwards-source" / "manifest.json").is_file()
            for path in (STANDARD, VECTOR)
        ),
        "native Edwards source images",
    )
    def test_vector_image_composes_with_native_edwards_setup(self):
        # (2, 3) lies on the Edwards curve with a=1 and d=1/3.
        records = packed((pow(3, -1, N), 1, 2, 3, 1))
        results = []
        for vector in (False, True):
            with (
                Budget(seconds=5) as budget,
                self.open_owner(
                    budget, vector=vector, workers=2, edwards_source=True
                ) as owner,
            ):
                result = owner.run_edwards(N, records, budget)
                results.append((result, budget.used, owner.polynomial_work))
        self.assertEqual(results[0], results[1])
        self.assertEqual(results[1][0].completed, 1)
        self.assertGreater(results[1][2], 0)
