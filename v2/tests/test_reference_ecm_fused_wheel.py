"""Check wheel-210 fusion across modulus and resume boundaries."""

from unittest import TestCase, skipUnless

from v2.ecm.reference_native.build import build_directory, source_hashes
from v2.ecm.reference_native.owner import (
    PACKED4_PRAC_PROGRAM,
    WHEEL210_PRAC_PROGRAM,
    NativeECM,
)
from v2.execution.budget import Budget

PACKED = dict(
    arm64_prac=True,
    canonical_four_limb=True,
    vector_row4=True,
    packed_paired4=True,
)
FUSED = dict(PACKED, fused_wheel210=True)
MODULUS = int(
    "8285037757043396889363141246226250943887"
    "4734493736613244810932216479030147"
)
SIGMA = 7113436103734727060
FACTOR = 25782359297


class FusedWheelBuildTests(TestCase):
    def test_fused_wheel_has_its_own_checked_image(self):
        original = source_hashes(**PACKED)
        fused = source_hashes(**FUSED)

        self.assertEqual(
            set(fused) - set(original), {"curve_arm64_fused210.c"}
        )
        self.assertEqual({key: fused[key] for key in original}, original)
        self.assertNotEqual(
            build_directory(**PACKED), build_directory(**FUSED)
        )
        with self.assertRaisesRegex(ValueError, "ordinary packed paired"):
            build_directory(**FUSED, short_point_radix=True)


@skipUnless(
    all(
        (build_directory(**options) / "manifest.json").is_file()
        for options in (PACKED, FUSED)
    ),
    "packed and fused wheel-210 images",
)
class NativeFusedWheelTests(TestCase):
    def test_retained_team_preserves_factors_and_work_on_rebind(self):
        cases = (
            (MODULUS, SIGMA),
            ((1 << 127) - 1, 902),
            ((1 << 252) + 137, 9183),
            (MODULUS, SIGMA),
        )
        outcomes = {}
        for program in (PACKED4_PRAC_PROGRAM, WHEEL210_PRAC_PROGRAM):
            with (
                Budget(seconds=5, cpu_seconds=8) as budget,
                NativeECM(
                    2000, 81000, budget, workers=8, stage_one=program
                ) as owner,
            ):
                results = []
                for n, sigma in cases:
                    before = budget.used
                    view = owner.run(n, (sigma,), budget)
                    self.assertIsNone(view.checkpoint)
                    self.assertEqual(view.completed, 1)
                    results.append(
                        (view.factor, view.factor_stage, budget.used - before)
                    )
                outcomes[program] = results

        self.assertEqual(
            outcomes[PACKED4_PRAC_PROGRAM], outcomes[WHEEL210_PRAC_PROGRAM]
        )
        result = outcomes[WHEEL210_PRAC_PROGRAM]
        self.assertEqual(result[0][:2], (FACTOR, 2))
        self.assertEqual(result[0], result[-1])

    def test_cancelled_fused_curve_binds_its_own_image(self):
        with Budget(seconds=5, cpu_seconds=8) as initial:
            initial.cancelled = lambda: initial.used > 0
            with NativeECM(
                2000, 81000, initial, stage_one=WHEEL210_PRAC_PROGRAM
            ) as owner:
                stopped = owner.run(MODULUS, (SIGMA,), initial)
                self.assertEqual(stopped.reason, "cancelled")
                self.assertGreater(initial.used, 0)
                identity = stopped.checkpoint["payload"]["identity"]
                self.assertEqual(identity["stage_one"], WHEEL210_PRAC_PROGRAM)

                with Budget(seconds=5, cpu_seconds=8) as resumed:
                    found = owner.run(
                        MODULUS,
                        (SIGMA,),
                        resumed,
                        checkpoint=stopped.checkpoint,
                    )

        self.assertIsNone(found.checkpoint)
        self.assertEqual((found.factor, found.factor_stage), (FACTOR, 2))
