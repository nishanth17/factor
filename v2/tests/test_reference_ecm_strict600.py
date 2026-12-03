"""Verify the prepared strict 600K plan and native build boundaries."""

import json
from hashlib import sha256
from io import StringIO
from unittest import TestCase, skipUnless

from v2.ecm.reference_native.build import build_directory, source_hashes
from v2.ecm.reference_native.executor import ReferenceECMExecutor
from v2.ecm.reference_native.owner import (
    REPACKED630_PRAC_PROGRAM,
    STRICT600_PRAC_PROGRAM,
    NativeECM,
)
from v2.ecm.reference_native.repacked630_strict600 import write_header
from v2.execution.budget import Budget
from v2.portfolio import PortfolioConfig
from v2.tests.test_reference_ecm_repacked630 import (
    FACTOR,
    MODULUS,
    REPACKED,
    SIGMA,
)
from v2.tests.test_reference_ecm_repacked630 import (
    MANIFEST as ORIGINAL,
)

STRICT = dict(REPACKED, strict_repacked600=True)
MANIFEST = build_directory(**STRICT) / "manifest.json"


class Strict600BuildTests(TestCase):
    def test_strict600_uses_a_separate_source_inventory(self):
        original = source_hashes(**REPACKED)
        strict = source_hashes(**STRICT)
        self.assertNotEqual(MANIFEST.parent, ORIGINAL.parent)
        self.assertEqual(set(original) - set(strict), {"plan_repacked630.c"})
        self.assertEqual(
            set(strict) - set(original),
            {"plan_repacked630_strict600.c", "repacked630_strict600.py"},
        )
        self.assertTrue(
            all(
                strict[k] == original[k]
                for k in strict.keys() & original.keys()
            )
        )
        with self.assertRaisesRegex(ValueError, "requires the repacked"):
            build_directory(**dict(STRICT, repacked_wheel630=False))


@skipUnless(MANIFEST.is_file(), "native prepared strict 600K image")
class Strict600NativeTests(TestCase):
    def test_strict600_reproduces_its_generated_table(self):
        header = StringIO()
        write_header(header)
        manifest = json.loads(MANIFEST.read_text())
        self.assertTrue(manifest["strict_repacked600"])
        self.assertEqual(
            manifest["strict600_table_sha256"],
            sha256(header.getvalue().encode()).hexdigest(),
        )

    def test_strict600_recovers_the_595379_order_on_both_paths(self):
        with (
            Budget(seconds=5, cpu_seconds=8) as budget,
            NativeECM(
                10_000,
                600_000,
                budget,
                paired_wheel=630,
                stage_one=STRICT600_PRAC_PROGRAM,
            ) as owner,
        ):
            for n in (MODULUS, FACTOR * ((1 << 521) - 1), MODULUS):
                with self.subTest(width=n.bit_length()):
                    result = owner.run(n, (SIGMA,), budget)
                    self.assertIsNone(result.checkpoint)
                    self.assertEqual(result.completed, 1)
                    self.assertEqual(
                        (result.factor, result.factor_stage), (FACTOR, 2)
                    )
                    self.assertEqual(result.factor * result.cofactor, n)

    def test_strict600_keeps_the_assignment_bound_and_charges_prepared_work(
        self,
    ):
        config = PortfolioConfig(
            ecm_kernel="python",
            ecm_tiers=(
                (200, 7_700, 2),
                (2_000, 81_000, 2),
                (10_000, 554_000, 2),
            ),
        )
        executor = ReferenceECMExecutor(
            seed=17,
            stage_one=STRICT600_PRAC_PROGRAM,
            paired_tiers=((10_000, 554_000, 630),),
            paired_stage_two_bounds=((10_000, 554_000, 600_000),),
            reuse_checked_image=True,
        )
        with Budget(seconds=5, cpu_seconds=8) as budget:
            result = executor.run((1 << 127) - 1, config=config, budget=budget)
        self.assertEqual(result.reason, "curves_exhausted")
        self.assertIsNone(result.divisor)
        info = result.stats["ecm_execution"]
        self.assertEqual(info["stage_one"], STRICT600_PRAC_PROGRAM)
        tiers = info["tier_decisions"]
        self.assertEqual([tier["completed"] for tier in tiers], [2, 2, 2])
        self.assertEqual(
            (tiers[-1]["assignment_b2"], tiers[-1]["b2"]), (554_000, 600_000)
        )
        with (
            Budget(seconds=5, cpu_seconds=8) as budget,
            NativeECM(
                10_000,
                600_000,
                budget,
                paired_wheel=630,
                stage_one=STRICT600_PRAC_PROGRAM,
            ) as owner,
        ):
            # The portable term loop charges its own setup actions.
            cases = (
                ((1 << 127) - 1, 34_111),
                ((1 << 224) - (1 << 96) + 1, 33_920),
            )
            for n, work in cases:
                with self.subTest(width=n.bit_length()):
                    before = budget.used
                    miss = owner.run(n, (SIGMA,), budget)
                    self.assertEqual(miss.reason, "curves_exhausted")
                    self.assertEqual(budget.used - before, work)

    def test_strict600_resume_binds_the_selected_image(self):
        with (
            Budget(seconds=5, cpu_seconds=8) as initial,
            NativeECM(
                10_000,
                600_000,
                initial,
                paired_wheel=630,
                stage_one=STRICT600_PRAC_PROGRAM,
            ) as owner,
        ):
            initial.cancelled = lambda: initial.used > 0
            stopped = owner.run(MODULUS, (SIGMA,), initial)
        self.assertEqual(stopped.reason, "cancelled")
        self.assertGreater(initial.used, 0)
        self.assertEqual(
            stopped.checkpoint["payload"]["identity"]["stage_one"],
            STRICT600_PRAC_PROGRAM,
        )
        if ORIGINAL.is_file():
            with (
                Budget(seconds=5, cpu_seconds=8) as different,
                NativeECM(
                    10_000,
                    600_000,
                    different,
                    paired_wheel=630,
                    stage_one=REPACKED630_PRAC_PROGRAM,
                ) as original,
                self.assertRaises(ValueError),
            ):
                original.run(
                    MODULUS, (SIGMA,), different, checkpoint=stopped.checkpoint
                )
        with (
            Budget(seconds=5, cpu_seconds=8) as resumed,
            NativeECM(
                10_000,
                600_000,
                resumed,
                paired_wheel=630,
                stage_one=STRICT600_PRAC_PROGRAM,
            ) as owner,
        ):
            found = owner.run(
                MODULUS, (SIGMA,), resumed, checkpoint=stopped.checkpoint
            )
        self.assertIsNone(found.checkpoint)
        self.assertEqual((found.factor, found.factor_stage), (FACTOR, 2))
