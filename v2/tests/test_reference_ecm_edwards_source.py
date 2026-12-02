"""Check ordered Edwards setup, native guard recovery and resume."""

import unittest
from unittest.mock import patch

from v2.ecm.reference_native.build import BUILD, build_directory, source_hashes
from v2.ecm.reference_native.owner import NativeECM
from v2.execution.budget import Budget

N = 137 * 1009
PAIRED = BUILD / "edwards-source" / "manifest.json"
POLYNOMIAL = (
    build_directory(polynomial=True, arm64_prac=True)
    / "edwards-source"
    / "manifest.json"
)


def packed(n, values):
    width = (n.bit_length() + 7) // 8
    return b"".join(value.to_bytes(width, "big") for value in values)


def chart(n):
    # (2, 3) is on x² + y² = 1 + (1/3)x²y².
    return pow(3, -1, n), 1, 2, 3, 1


def mapped(n, values):
    d, a, _, y, z = values
    x = (z + y) * pow(z - y, -1, n) % n
    a24 = a * pow(a - d, -1, n) % n
    return b"\x00\x01" + packed(n, (x, 1, a24, 0))


class EdwardsSourceImageTests(unittest.TestCase):
    def test_optional_image_adds_only_its_own_source_hashes(self):
        base = source_hashes(polynomial=True, arm64_prac=True)
        candidate = source_hashes(
            polynomial=True, arm64_prac=True, edwards_source=True
        )
        self.assertEqual(
            candidate.keys() - base.keys(),
            {"edwards_source.c", "edwards_source.h"},
        )
        self.assertEqual({name: candidate[name] for name in base}, base)


@unittest.skipUnless(PAIRED.is_file(), "native Edwards source image")
class EdwardsSourcePairedTests(unittest.TestCase):
    def test_projective_mapping_agrees_with_affine_montgomery(self):
        records = packed(N, chart(N))
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            NativeECM(11, 47, budget, workers=2, edwards_source=True) as team,
            NativeECM(11, 47, budget, edwards_source=True) as scalar,
        ):
            expected = team.run_charts(N, mapped(N, chart(N)), budget)
            self.assertEqual(team.run_edwards(N, records, budget), expected)
            self.assertEqual(scalar.run_edwards(N, records, budget), expected)
            self.assertEqual(expected.completed, 1)

    def test_guard_order_preserves_a_factor_after_saturation(self):
        saturated = packed(N, (0, 1, 1, 1, 1))
        # Saturation at a must not hide the proper divisor of d.
        late_factor = packed(N, (137, 0, 1, 1, 1))
        two_factors = packed(N, (137, 1009, 1, 1, 1))
        for workers in (1, 2):
            with (
                self.subTest(workers=workers),
                Budget(seconds=5, cpu_seconds=5) as budget,
                NativeECM(
                    11, 47, budget, workers=workers, edwards_source=True
                ) as owner,
            ):
                result = owner.run_edwards(
                    N, saturated + late_factor + two_factors, budget
                )
                self.assertEqual(
                    (result.factor, result.factor_stage), (137, 0)
                )
                self.assertEqual((result.completed, result.saturated), (2, 1))
                self.assertEqual(budget.used, 2)
                self.assertEqual(
                    owner.run_edwards(N, two_factors, budget).factor, 1009
                )

    def test_bad_record_can_abandon_and_rebind(self):
        valid = packed(N, (137, 1, 1, 1, 1))
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            NativeECM(11, 47, budget, workers=2, edwards_source=True) as owner,
        ):
            with self.assertRaisesRegex(TypeError, "immutable Edwards"):
                owner.run_edwards(N, bytearray(valid), budget)
            with self.assertRaisesRegex(ValueError, "complete Edwards"):
                owner.run_edwards(N, valid[:-1], budget)
            with self.assertRaisesRegex(ArithmeticError, "step failed"):
                owner.run_edwards(N, packed(N, (N, 1, 1, 1, 1)), budget)
            self.assertEqual(owner.run_edwards(N, valid, budget).factor, 137)

    def test_resume_binds_records_and_preserves_the_paid_prefix(self):
        saturated = packed(N, (0, 1, 1, 1, 1))
        records = saturated * 2 + packed(N, (137, 0, 1, 1, 1))
        options = dict(workers=2, edwards_source=True)
        with (
            Budget(seconds=5, cpu_seconds=5) as first,
            NativeECM(11, 47, first, **options) as owner,
        ):
            publish = first.publication

            def stop_after_wave():
                publish()
                first.cancelled = lambda: True

            with patch.object(first, "publication", stop_after_wave):
                stopped = owner.run_edwards(N, records, first)
            self.assertEqual(
                (stopped.completed, stopped.reason), (2, "cancelled")
            )
            self.assertEqual(stopped.saturated, 2)
            self.assertEqual(first.used, 2)
            identity = stopped.checkpoint["payload"]["identity"]
            self.assertEqual(identity["edwards_source_version"], 1)

        with (
            Budget(seconds=5, cpu_seconds=5) as resumed,
            NativeECM(11, 47, resumed, **options) as owner,
        ):
            with self.assertRaisesRegex(ValueError, "checkpoint identity"):
                owner.run_edwards(
                    N, saturated * 3, resumed, checkpoint=stopped.checkpoint
                )
            result = owner.run_edwards(
                N, records, resumed, checkpoint=stopped.checkpoint
            )
            self.assertEqual((result.factor, result.factor_stage), (137, 0))
            self.assertEqual((result.completed, result.saturated), (3, 2))
            self.assertEqual(resumed.used, 3)


@unittest.skipUnless(POLYNOMIAL.is_file(), "ARM64 polynomial Edwards image")
class EdwardsSourcePolynomialTests(unittest.TestCase):
    def test_prac_and_cubic_continuation_replay_the_affine_result(self):
        n = 10_007 * 1_000_003
        values = chart(n)
        records = packed(n, values) * 4
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            NativeECM(
                250,
                7700,
                budget,
                workers=4,
                stage_one="prac-arm64",
                polynomial=(210, 24),
                polynomial_codec="rns",
                polynomial_extension="dickson-3",
                edwards_source=True,
            ) as owner,
        ):
            expected = owner.run_charts(n, mapped(n, values) * 4, budget)
            work = owner.polynomial_work
            result = owner.run_edwards(n, records, budget)
            self.assertGreater(work, 0)
            self.assertEqual(owner.polynomial_work, work)
        self.assertEqual(result, expected)
        self.assertEqual((result.factor, result.factor_stage), (1_000_003, 2))
