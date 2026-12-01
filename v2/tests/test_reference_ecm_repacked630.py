"""Check the optional wheel-630 continuation and its build identity."""

import json
from hashlib import sha256
from io import StringIO
from unittest import TestCase, skipUnless

from v2.ecm.reference_native.build import build_directory, source_hashes
from v2.ecm.reference_native.executor import ReferenceECMExecutor
from v2.ecm.reference_native.owner import REPACKED630_PRAC_PROGRAM, NativeECM
from v2.ecm.reference_native.repacked630 import write_header
from v2.execution.budget import Budget
from v2.portfolio import PortfolioConfig

FUSED = dict(
    arm64_prac=True,
    canonical_four_limb=True,
    vector_row4=True,
    packed_paired4=True,
    fused_wheel210=True,
)
REPACKED = dict(FUSED, fused_wheel210=False, repacked_wheel630=True)
MANIFEST = build_directory(**REPACKED) / "manifest.json"
MODULUS = (
    3370311069021064008982009950388503190556365110451846687214745797794815587
)
SIGMA = 5042616709196567751
FACTOR = 2048722228017684979


class RepackedWheelBuildTests(TestCase):
    def test_optional_image_keeps_all_original_source_hashes(self):
        original = source_hashes(**FUSED)
        repacked = source_hashes(**REPACKED)
        self.assertEqual({name: repacked[name] for name in original}, original)
        self.assertNotEqual(build_directory(**FUSED), MANIFEST.parent)
        with self.assertRaisesRegex(ValueError, "its own packed paired image"):
            build_directory(**FUSED, repacked_wheel630=True)


@skipUnless(MANIFEST.is_file(), "native prepared wheel-630 image")
class RepackedWheelNativeTests(TestCase):
    def test_repacked_image_has_reproducible_tables(self):
        output = StringIO()
        write_header(output)
        digest = sha256(output.getvalue().encode()).hexdigest()
        manifest = json.loads(MANIFEST.read_text())
        self.assertEqual(manifest["repacked_table_sha256"], digest)

    def test_repacked_extension_recovers_witness_on_both_width_paths(self):
        for b2 in (554_000, 618_000):
            with (
                Budget(seconds=6, cpu_seconds=10) as budget,
                NativeECM(
                    10_000,
                    b2,
                    budget,
                    workers=2,
                    paired_wheel=630,
                    stage_one=REPACKED630_PRAC_PROGRAM,
                ) as owner,
            ):
                cases = (
                    MODULUS,
                    FACTOR * ((1 << 127) - 1),
                    FACTOR * ((1 << 521) - 1),
                    MODULUS,
                )
                for n in cases:
                    with self.subTest(b2=b2, width=n.bit_length()):
                        result = owner.run(n, (SIGMA,), budget)
                        self.assertIsNone(result.checkpoint)
                        self.assertEqual(result.completed, 1)
                        expected = (
                            (None, None) if b2 == 554_000 else (FACTOR, 2)
                        )
                        self.assertEqual(
                            (result.factor, result.factor_stage), expected
                        )
                        self.assertEqual(
                            (result.factor or 1) * result.cofactor, n
                        )

    def test_repacked_cancellation_and_resume(self):
        with (
            Budget(seconds=5, cpu_seconds=8) as initial,
            NativeECM(
                10_000,
                618_000,
                initial,
                paired_wheel=630,
                stage_one=REPACKED630_PRAC_PROGRAM,
            ) as owner,
        ):
            initial.cancelled = lambda: initial.used > 0
            stopped = owner.run(MODULUS, (SIGMA,), initial)
            self.assertEqual(stopped.reason, "cancelled")
            self.assertGreater(initial.used, 0)
            identity = stopped.checkpoint["payload"]["identity"]
            self.assertEqual(identity["stage_one"], REPACKED630_PRAC_PROGRAM)

            with Budget(seconds=5, cpu_seconds=8) as resumed:
                found = owner.run(
                    MODULUS, (SIGMA,), resumed, checkpoint=stopped.checkpoint
                )
        self.assertIsNone(found.checkpoint)
        self.assertEqual((found.factor, found.factor_stage), (FACTOR, 2))

    def test_repacked_prefix_keeps_its_checked_image_across_tiers(self):
        config = PortfolioConfig(
            ecm_kernel="python",
            ecm_tiers=((200, 7700, 2), (2000, 81000, 2), (10000, 554000, 2)),
        )
        executor = ReferenceECMExecutor(
            seed=17,
            stage_one=REPACKED630_PRAC_PROGRAM,
            paired_tiers=((10000, 554000, 630),),
            paired_stage_two_bounds=((10000, 554000, 618000),),
            reuse_checked_image=True,
        )
        with Budget(seconds=5, cpu_seconds=8) as budget:
            result = executor.run((1 << 127) - 1, config=config, budget=budget)
        self.assertEqual(result.reason, "curves_exhausted")
        self.assertIsNone(result.divisor)
        info = result.stats["ecm_execution"]
        self.assertEqual(info["stage_one"], REPACKED630_PRAC_PROGRAM)
        self.assertEqual(
            [tier["completed"] for tier in info["tier_decisions"]], [2, 2, 2]
        )
        final = info["tier_decisions"][-1]
        self.assertEqual(
            (final["assignment_b2"], final["b2"]), (554000, 618000)
        )
