"""Check the packaged short radix across repeated modulus binds."""

from unittest import TestCase, skipUnless

from v2.ecm.reference_native.build import build_directory, source_hashes
from v2.ecm.reference_native.owner import SHORT4_PRAC_PROGRAM, NativeECM
from v2.execution.budget import Budget

OPTIONS = dict(
    arm64_prac=True,
    canonical_four_limb=True,
    vector_row4=True,
    packed_paired4=True,
)
WIDE = int(
    "2418793687396375579986005154075206476158278435343274007862354251603024773"
)
FIRST, SECOND = 118524092878514933, 2826881292414161
SHORT = WIDE // FIRST
WINNING_SIGMA, INDEPENDENT_SIGMA = 2420429234795753682, 8273310469965062140


class ShortRadixBuildTests(TestCase):
    def test_short_radix_adds_only_its_own_sources_to_the_checked_image(self):
        incumbent = source_hashes(**OPTIONS)
        short = source_hashes(**OPTIONS, short_point_radix=True)
        self.assertEqual(
            set(short) - set(incumbent),
            {"curve_arm64_short4.c", "residue_arm64_short4.c", "short4.h"},
        )
        self.assertEqual({key: short[key] for key in incumbent}, incumbent)
        self.assertNotEqual(
            build_directory(**OPTIONS),
            build_directory(**OPTIONS, short_point_radix=True),
        )
        with self.assertRaisesRegex(ValueError, "packed paired image"):
            build_directory(short_point_radix=True)


@skipUnless(
    (
        build_directory(**OPTIONS, short_point_radix=True) / "manifest.json"
    ).is_file(),
    "short point radix image",
)
class NativeShortRadixTests(TestCase):
    def test_retained_owner_recomputes_the_radix_for_every_modulus(self):
        # One lane finds each known divisor. Rebinding back to the wide
        # modulus has to restore the packed GCD cadence as well as R^2.
        with (
            Budget(seconds=5, cpu_seconds=8) as budget,
            NativeECM(
                10000,
                600000,
                budget,
                workers=8,
                paired_wheel=630,
                stage_one=SHORT4_PRAC_PROGRAM,
            ) as owner,
        ):

            def search(n, sigma):
                before = budget.used
                result = owner.run(n, (sigma,), budget)
                self.assertIsNone(result.checkpoint)
                self.assertEqual(result.completed, 1)
                return result.factor, result.factor_stage, budget.used - before

            initial = search(WIDE, WINNING_SIGMA)
            self.assertEqual(initial[:2], (FIRST, 2))
            self.assertEqual(
                search(SHORT, INDEPENDENT_SIGMA), (SECOND, 2, 1490)
            )
            self.assertEqual(search(SHORT, WINNING_SIGMA), (None, None, 40816))
            self.assertEqual(search(WIDE, WINNING_SIGMA), initial)

    def test_cancelled_short_curve_retains_paid_work_and_image_identity(self):
        with Budget(seconds=5, cpu_seconds=8) as initial:
            initial.cancelled = lambda: initial.used > 0
            with NativeECM(
                10000,
                600000,
                initial,
                workers=8,
                paired_wheel=630,
                stage_one=SHORT4_PRAC_PROGRAM,
            ) as owner:
                stopped = owner.run(SHORT, (WINNING_SIGMA,), initial)
                self.assertEqual(stopped.reason, "cancelled")
                self.assertEqual(stopped.completed, 0)
                self.assertGreater(initial.used, 0)
                identity = stopped.checkpoint["payload"]["identity"]
                self.assertEqual(identity["stage_one"], SHORT4_PRAC_PROGRAM)

                with Budget(seconds=5, cpu_seconds=8) as resumed:
                    result = owner.run(
                        SHORT,
                        (WINNING_SIGMA,),
                        resumed,
                        checkpoint=stopped.checkpoint,
                    )
                self.assertIsNone(result.checkpoint)
                self.assertEqual(result.reason, "curves_exhausted")
                self.assertEqual(result.completed, 1)
