"""Check exact six-limb arithmetic and the opt-in image boundary."""

import unittest
from unittest.mock import patch

from v2.ecm.reference_native.build import build_directory, source_hashes
from v2.ecm.reference_native.executor import ReferenceECMExecutor
from v2.ecm.reference_native.owner import NativeECM
from v2.execution.budget import Budget
from v2.portfolio import PortfolioConfig

# Lift a checked Suyama witness to a six-limb composite. The original
# 20-digit divisor retains the same curve and stage-two collision.
FACTOR = 48983675828498853361
OTHER = 10**79 + 49
N = FACTOR * OTHER
SIGMA = 2525073948655663641
B1, B2 = 80_000, 13_000_000
STANDARD = build_directory(polynomial=True, arm64_prac=True)
SIX = STANDARD / "vector-row6"
BOTH = STANDARD / "vector-row5" / "vector-row6"


class SixLimbImageScopeTests(unittest.TestCase):
    def test_six_limb_image_selects_only_its_own_sources(self):
        common = dict(polynomial=True, arm64_prac=True)
        regular = source_hashes(**common)
        six = source_hashes(**common, vector_row6=True)
        both = source_hashes(**common, vector_row5=True, vector_row6=True)
        self.assertEqual(
            six.keys() - regular.keys(),
            {"point_arm64_vector6.c", "prac_vector_row6.S"},
        )
        self.assertEqual(both.keys() - six.keys(), {"prac_vector_row5.S"})
        self.assertEqual({name: both[name] for name in six}, six)
        self.assertEqual({name: six[name] for name in regular}, regular)
        self.assertEqual(build_directory(**common, vector_row6=True), SIX)
        self.assertEqual(
            build_directory(**common, vector_row5=True, vector_row6=True),
            BOTH,
        )

    def test_six_limb_image_requires_arm64_polynomial_prac(self):
        with self.assertRaisesRegex(ValueError, "ARM64 polynomial PRAC"):
            build_directory(vector_row6=True, arm64_prac=True)
        with self.assertRaisesRegex(ValueError, "ARM64 polynomial PRAC"):
            ReferenceECMExecutor(vector_row6=True, stage_one="prac-arm64")
        with Budget(seconds=5) as budget:
            with self.assertRaisesRegex(ValueError, "ARM64 polynomial PRAC"):
                NativeECM(B1, B2, budget, vector_row6=True)


@unittest.skipUnless(
    all((path / "manifest.json").is_file() for path in (STANDARD, SIX, BOTH)),
    "native six-limb and combined polynomial builds",
)
class NativeSixLimbPolynomialTests(unittest.TestCase):
    def open_owner(self, budget, **options):
        return NativeECM(
            B1,
            B2,
            budget,
            stage_one="prac-arm64",
            polynomial=(6930, 720),
            polynomial_codec="rns",
            polynomial_extension="dickson-3",
            **options,
        )

    def test_scalar_recovers_exact_six_limb_factor(self):
        self.assertEqual((N.bit_length() + 63) // 64, 6)
        results = []
        builds = set()
        for options in (
            {},
            {"vector_row6": True},
            {"vector_row5": True, "vector_row6": True},
        ):
            with (
                Budget(seconds=5) as budget,
                self.open_owner(budget, **options) as owner,
            ):
                result = owner.run(N, (SIGMA,), budget)
                results.append((result, budget.used, owner.polynomial_work))
                builds.add(owner.build)
        self.assertEqual(len(builds), 3)
        self.assertEqual(results[0], results[1])
        self.assertEqual(results[1], results[2])
        self.assertEqual(
            (result.factor, result.cofactor, result.factor_stage),
            (FACTOR, OTHER, 2),
        )

    def test_six_limb_team_resume_binds_the_image_and_paid_prefix(self):
        size = (N.bit_length() + 7) // 8
        skip = b"\x00\x03" + bytes(4 * size)
        point = b"\x02\x01" + bytes(3 * size) + SIGMA.to_bytes(size, "big")
        charts = skip * 2 + point
        with Budget(seconds=5) as first:
            publication = first.publication

            def stop():
                publication()
                first.cancelled = lambda: True

            with (
                self.open_owner(first, vector_row6=True, workers=2) as owner,
                patch.object(first, "publication", stop),
            ):
                saved = owner.run_charts(N, charts, first)
                self.assertEqual(
                    (saved.reason, saved.completed), ("cancelled", 2)
                )
                self.assertEqual(first.used, 2)
                self.assertEqual(
                    saved.checkpoint["payload"]["identity"]["build"],
                    owner.build,
                )
        with (
            Budget(seconds=5) as wrong,
            self.open_owner(
                wrong, vector_row6=True, vector_row5=True, workers=2
            ) as owner,
            self.assertRaisesRegex(ValueError, "checkpoint identity"),
        ):
            owner.run_charts(N, charts, wrong, checkpoint=saved.checkpoint)

        with (
            Budget(seconds=5) as resumed,
            self.open_owner(resumed, vector_row6=True, workers=2) as owner,
        ):
            actual = owner.run_charts(
                N, charts, resumed, checkpoint=saved.checkpoint
            )
            paid = resumed.used
        with (
            Budget(seconds=5) as fresh,
            self.open_owner(fresh, vector_row6=True, workers=2) as owner,
        ):
            self.assertEqual(owner.run_charts(N, charts, fresh), actual)
            self.assertEqual(fresh.used, paid)
        self.assertEqual((actual.factor, actual.completed), (FACTOR, 3))

    def test_executor_selects_six_limb_only_for_configured_tiers(self):
        common = dict(
            stage_one="prac-arm64",
            polynomial_tiers=((B1, B2, 6930, 720, "rns"),),
            polynomial_extension="dickson-3",
        )
        paired = PortfolioConfig(
            ecm_kernel="python", ecm_tiers=((200, 7700, 2), (B1, B2, 1))
        )
        control = ReferenceECMExecutor(seed=17, **common)
        six = ReferenceECMExecutor(seed=17, vector_row6=True, **common)
        self.assertNotEqual(control.identity, six.identity)
        receipts = []
        for executor in (control, six):
            with Budget(seconds=5) as budget:
                reply = executor.run(N, config=paired, budget=budget)
                receipts.append(reply.stats["ecm_execution"])
        ordinary, selected = receipts
        self.assertEqual(ordinary["build"], selected["build"])
        self.assertNotEqual(
            ordinary["polynomial_build"], selected["polynomial_build"]
        )
        shallow, wide = selected["tier_decisions"]
        self.assertNotIn("vector_row6", shallow)
        self.assertIs(wide["vector_row6"], True)
