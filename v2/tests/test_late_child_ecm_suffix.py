"""Check paid-phase and in-suffix resume for the paired24 allocation."""

import unittest
from unittest.mock import patch

from v2.ecm.reference_native import late_child_suffix, late_child_tail
from v2.ecm.reference_native.build import build_directory
from v2.ecm.reference_native.owner import PACKED4_PRAC_PROGRAM, NativeECM
from v2.ecm.workers import WorkerRun
from v2.execution.allocation import (
    LATE_CHILD_REFERENCE_ECM_PACKED_PAIRED24,
    ECMAllocation,
)
from v2.execution.budget import Budget, BudgetExhaustedError
from v2.portfolio import PortfolioConfig, factorize_bounded

# A confirmed second-wave split with a prime cofactor after resume.
ROOT = int(
    "6209752572509681791940311655296479361028"
    "1715721467583625638441591156294961254360"
)
CHILD = int(
    "171299871145080214896949274771209820332327586627582948097321738668506963"
)
FACTOR = 101822143947629843569373
SEED = 5104991251714110985
LINEAGE = f"{ROOT}/{CHILD}/1"
CONFIG = PortfolioConfig(
    allocation=ECMAllocation(
        mode=LATE_CHILD_REFERENCE_ECM_PACKED_PAIRED24,
        pretest_work=0,
        pretest_seconds=0,
    )
)


class LateECMSuffixTests(unittest.TestCase):
    def test_stop_before_suffix_open_binds_the_paid_phases(self):
        cubic = WorkerRun(
            None,
            "curves_exhausted",
            None,
            {
                "ecm_execution": {
                    "build": {"library_sha256": "a" * 64},
                    "extension": {
                        "build": {"library_sha256": "b" * 64},
                        "saturated": 1,
                    },
                }
            },
        )
        with (
            Budget(seconds=5) as budget,
            patch.object(late_child_tail, "run", return_value=cubic),
            patch.object(
                late_child_suffix,
                "NativeECM",
                side_effect=BudgetExhaustedError("cancelled"),
            ),
        ):
            stopped = late_child_suffix.run(
                CHILD,
                config=CONFIG,
                budget=budget,
                seed=SEED,
                lineage=LINEAGE,
                checkpoint=None,
            )
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(
            stopped.checkpoint["version"], late_child_suffix.VERSION
        )
        saved = stopped.checkpoint["payload"]
        self.assertIsNone(saved["search"])
        self.assertEqual(saved["cubic_build"], "b" * 64)
        self.assertEqual(saved["cubic_saturated"], 1)

        with (
            Budget(seconds=5) as budget,
            patch.object(late_child_tail, "run") as prior,
            patch.object(late_child_suffix, "NativeECM") as build,
            self.assertRaisesRegex(ValueError, "paired suffix checkpoint"),
        ):
            late_child_suffix.run(
                CHILD,
                config=CONFIG,
                budget=budget,
                seed=SEED,
                lineage=LINEAGE + "/changed",
                checkpoint=stopped.checkpoint,
            )
        prior.assert_not_called()
        build.assert_not_called()

    @unittest.skipUnless(
        all(
            (
                build_directory(arm64_prac=True, **options) / "manifest.json"
            ).is_file()
            for options in (
                dict(
                    canonical_four_limb=True,
                    vector_row4=True,
                    packed_paired4=True,
                ),
                dict(
                    polynomial=True,
                    short_32k_products=True,
                    cubic_cursor_32k=True,
                ),
            )
        ),
        "packed paired and compact cubic cursor ECM images",
    )
    def test_complete_factor_resume_keeps_the_paid_first_paired_wave(self):
        def stop_after_first_wave(b1, b2, budget, **options):
            owner = NativeECM(b1, b2, budget, **options)
            base = getattr(budget, "budget", budget)
            boundary = base.used + 400_000
            base.cancelled = lambda: base.used >= boundary
            return owner

        with (
            Budget(seconds=9, cpu_seconds=12) as budget,
            patch.object(
                late_child_suffix, "NativeECM", stop_after_first_wave
            ),
        ):
            stopped = factorize_bounded(
                ROOT, config=CONFIG, seed=SEED, budget=budget
            )
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(stopped.result.reconstruct(), ROOT)
        current = stopped.checkpoint["payload"]["state"]["current"]
        self.assertEqual(current["n"], CHILD)
        saved = current["worker_checkpoint"]["payload"]
        native = saved["search"]["payload"]
        self.assertEqual(native["completed"], 8)
        self.assertEqual(native["identity"]["stage_one"], PACKED4_PRAC_PROGRAM)
        self.assertEqual(native["identity"]["b2"], 600_000)

        with (
            Budget(seconds=9, cpu_seconds=12) as budget,
            patch.object(
                late_child_tail, "run", wraps=late_child_tail.run
            ) as prior,
        ):
            resumed = factorize_bounded(
                ROOT, checkpoint=stopped.checkpoint, budget=budget
            )
        self.assertTrue(
            all(call.args[0] != CHILD for call in prior.call_args_list)
        )
        self.assertTrue(resumed.result.complete)
        self.assertEqual(resumed.result.reconstruct(), ROOT)
        self.assertIn(FACTOR, {f.value for f in resumed.result.factors})
        job = [r for r in resumed.ecm_execution["jobs"] if r["n"] == CHILD][-1]
        self.assertEqual(job["extension"]["progress"], "saved")
        self.assertEqual(job["extension"]["incurred_actions"], 0)
        self.assertTrue(
            all(t["progress"] == "saved" for t in job["tier_decisions"])
        )
        suffix = job["paired_suffix"]
        self.assertEqual((suffix["offset"], suffix["completed"]), (16, 12))
        self.assertEqual(suffix["factor_stage"], 2)
        self.assertEqual(
            suffix["build"]["library_sha256"], saved["prefix_build"]
        )
        self.assertFalse(
            any(
                row["stage"] == "siqs" and row["n"] == CHILD
                for row in resumed.events
            )
        )
