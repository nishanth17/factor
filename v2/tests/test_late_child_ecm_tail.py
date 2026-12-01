"""Check the explicit late ECM policy at the tail's resume boundaries."""

import unittest
from unittest.mock import patch

from v2.ecm.reference_native import late_child_tail
from v2.ecm.reference_native.build import build_directory
from v2.ecm.reference_native.owner import (
    CANONICAL_PRAC_PROGRAM,
    CURSOR_32K_CODEC,
    PACKED4_PRAC_PROGRAM,
    SHORT_32K_CODEC,
    STRICT600_PRAC_PROGRAM,
    VECTOR4_PRAC_PROGRAM,
    NativeECM,
    SearchResult,
)
from v2.ecm.workers import WorkerRun
from v2.execution.allocation import (
    LATE_CHILD_REFERENCE_ECM_CANONICAL,
    LATE_CHILD_REFERENCE_ECM_CURSOR_32K,
    LATE_CHILD_REFERENCE_ECM_PACKED_600K_32K,
    LATE_CHILD_REFERENCE_ECM_PACKED_PAIRED24,
    LATE_CHILD_REFERENCE_ECM_PREPARED_600K_32K,
    LATE_CHILD_REFERENCE_ECM_PREPARED_WINNING,
    LATE_CHILD_REFERENCE_ECM_SHORT_32K,
    LATE_CHILD_REFERENCE_ECM_SUYAMA_32K,
    LATE_CHILD_REFERENCE_ECM_TAIL,
    LATE_CHILD_REFERENCE_ECM_VECTOR_32K,
    ECMAllocation,
)
from v2.execution.budget import Budget, BudgetExhaustedError
from v2.portfolio import PortfolioConfig, factorize_bounded

CHILD = int(
    "2719460308510469880236583080549946016481"
    "21228925828661538966770073525548681"
)
ROOT = 2**5 * 3**2 * 653 * CHILD
FACTOR = 12177314165064763271841989
SEED = 10118797823596343935
LINEAGE = f"{ROOT}/{CHILD}/1"
CONFIG = PortfolioConfig(
    allocation=ECMAllocation(
        mode=LATE_CHILD_REFERENCE_ECM_TAIL, pretest_work=0, pretest_seconds=0
    )
)


class LateECMTailTests(unittest.TestCase):
    def test_prefix_hit_bypasses_tail_preparation(self):
        expected = WorkerRun(FACTOR, "factor", None, {"ecm_execution": {}})
        with (
            Budget(seconds=5) as budget,
            patch.object(
                late_child_tail.late_child, "run", return_value=expected
            ),
            patch.object(late_child_tail, "NativeECM") as build,
        ):
            result = late_child_tail.run(
                CHILD,
                config=CONFIG,
                budget=budget,
                seed=SEED,
                lineage=LINEAGE,
                checkpoint=None,
            )
        self.assertEqual(result.divisor, FACTOR)
        self.assertNotIn("extension", result.stats["ecm_execution"])
        build.assert_not_called()

    def test_budget_stop_before_open_saves_the_exhausted_prefix(self):
        compiled = {"library_sha256": "0" * 64}
        expected = WorkerRun(
            None,
            "curves_exhausted",
            None,
            {"ecm_execution": {"build": compiled}},
        )
        with (
            Budget(seconds=5) as budget,
            patch.object(
                late_child_tail.late_child, "run", return_value=expected
            ),
            patch.object(
                late_child_tail,
                "NativeECM",
                side_effect=BudgetExhaustedError("cancelled"),
            ),
        ):
            stopped = late_child_tail.run(
                CHILD,
                config=CONFIG,
                budget=budget,
                seed=SEED,
                lineage=LINEAGE,
                checkpoint=None,
            )
        self.assertEqual(stopped.reason, "cancelled")
        self.assertIsNone(stopped.checkpoint["payload"]["search"])

        with (
            Budget(seconds=5) as budget,
            patch.object(late_child_tail.late_child, "run") as prefix,
            patch.object(late_child_tail, "NativeECM") as build,
        ):
            with self.assertRaisesRegex(ValueError, "tail checkpoint"):
                late_child_tail.run(
                    CHILD,
                    config=CONFIG,
                    budget=budget,
                    seed=SEED + 1,
                    lineage=LINEAGE,
                    checkpoint=stopped.checkpoint,
                )
            build.assert_not_called()
            owner = build.return_value.__enter__.return_value
            owner.run.return_value = SearchResult(
                None, CHILD, 16, 0, None, "curves_exhausted"
            )
            owner.entries = owner.discarded_actions = owner.peak_workers = 0
            resumed = late_child_tail.run(
                CHILD,
                config=CONFIG,
                budget=budget,
                seed=SEED,
                lineage=LINEAGE,
                checkpoint=stopped.checkpoint,
            )
            prefix.assert_not_called()
        self.assertEqual(resumed.reason, "curves_exhausted")
        self.assertEqual(resumed.stats["ecm_execution"]["build"], compiled)
        self.assertIsNone(resumed.checkpoint)


@unittest.skipUnless(
    all(
        (
            build_directory(arm64_prac=True, polynomial=wide) / "manifest.json"
        ).is_file()
        for wide in (False, True)
    ),
    "ordinary ARM64 reference ECM images",
)
class NativeLateECMTailTests(unittest.TestCase):
    def test_portfolio_resumes_the_real_late_stage_two_factor(self):
        def interrupt_tail(b1, b2, budget, **options):
            started = budget.used
            budget.cancelled = lambda: budget.used > started + 8_000
            return NativeECM(b1, b2, budget, **options)

        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch.object(late_child_tail, "NativeECM", interrupt_tail),
        ):
            stopped = factorize_bounded(
                ROOT, config=CONFIG, budget=budget, seed=SEED
            )
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(stopped.result.reconstruct(), ROOT)
        current = stopped.checkpoint["payload"]["state"]["current"]
        self.assertEqual(current["n"], CHILD)
        checkpoint = current["worker_checkpoint"]
        self.assertEqual(checkpoint["version"], late_child_tail.VERSION)
        search = checkpoint["payload"]["search"]
        self.assertEqual(
            search["payload"]["identity"]["polynomial_codec"],
            late_child_tail.CODEC,
        )

        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch.object(late_child_tail.late_child, "run") as prefix,
        ):
            resumed = factorize_bounded(
                ROOT, budget=budget, checkpoint=stopped.checkpoint
            )
            prefix.assert_not_called()
        self.assertTrue(resumed.result.complete)
        self.assertEqual(resumed.result.reconstruct(), ROOT)
        self.assertIn(FACTOR, {f.value for f in resumed.result.factors})
        final = [
            job for job in resumed.ecm_execution["jobs"] if job["n"] == CHILD
        ][-1]
        self.assertTrue(
            all(
                tier["progress"] == "saved" for tier in final["tier_decisions"]
            )
        )
        self.assertEqual(final["extension"]["factor_stage"], 2)
        self.assertEqual(final["extension"]["completed"], 10)


class ReducedLateECMTailTests(unittest.TestCase):
    config = PortfolioConfig(
        allocation=ECMAllocation(
            mode=LATE_CHILD_REFERENCE_ECM_SUYAMA_32K,
            pretest_work=0,
            pretest_seconds=0,
        )
    )
    canonical_config = PortfolioConfig(
        allocation=ECMAllocation(
            mode=LATE_CHILD_REFERENCE_ECM_CANONICAL,
            pretest_work=0,
            pretest_seconds=0,
        )
    )

    short_32k_config = PortfolioConfig(
        allocation=ECMAllocation(
            mode=LATE_CHILD_REFERENCE_ECM_SHORT_32K,
            pretest_work=0,
            pretest_seconds=0,
        )
    )

    cursor_32k_config = PortfolioConfig(
        allocation=ECMAllocation(
            mode=LATE_CHILD_REFERENCE_ECM_CURSOR_32K,
            pretest_work=0,
            pretest_seconds=0,
        )
    )

    vector_32k_config = PortfolioConfig(
        allocation=ECMAllocation(
            mode=LATE_CHILD_REFERENCE_ECM_VECTOR_32K,
            pretest_work=0,
            pretest_seconds=0,
        )
    )

    packed_600k_config = PortfolioConfig(
        allocation=ECMAllocation(
            mode=LATE_CHILD_REFERENCE_ECM_PACKED_600K_32K,
            pretest_work=0,
            pretest_seconds=0,
        )
    )

    prepared_600k_config = PortfolioConfig(
        allocation=ECMAllocation(
            mode=LATE_CHILD_REFERENCE_ECM_PREPARED_600K_32K,
            pretest_work=0,
            pretest_seconds=0,
        )
    )

    prepared_winning_config = PortfolioConfig(
        allocation=ECMAllocation(
            mode=LATE_CHILD_REFERENCE_ECM_PREPARED_WINNING,
            pretest_work=0,
            pretest_seconds=0,
        )
    )

    paired24_config = PortfolioConfig(
        allocation=ECMAllocation(
            mode=LATE_CHILD_REFERENCE_ECM_PACKED_PAIRED24,
            pretest_work=0,
            pretest_seconds=0,
        )
    )

    def test_vector_image_requires_canonical_paired_arm64(self):
        for options in (
            {},
            {"canonical_four_limb": True},
            {
                "arm64_prac": True,
                "canonical_four_limb": True,
                "polynomial": True,
            },
            {
                "arm64_prac": True,
                "canonical_four_limb": True,
                "padded_point_radix": True,
            },
        ):
            with (
                self.subTest(options=options),
                self.assertRaisesRegex(ValueError, "canonical"),
            ):
                build_directory(vector_row4=True, **options)

    def test_packed_term_image_requires_vector_rows(self):
        with self.assertRaisesRegex(ValueError, "vector rows"):
            build_directory(
                arm64_prac=True, canonical_four_limb=True, packed_paired4=True
            )

    def test_incompatible_tail_versions_are_rejected_before_prefix_or_open(
        self,
    ):
        for config, version in (
            (self.config, late_child_tail.VERSION),
            (CONFIG, late_child_tail.SUYAMA_32K_VERSION),
            (self.config, late_child_tail.CANONICAL_VERSION),
            (self.canonical_config, late_child_tail.SUYAMA_32K_VERSION),
            (self.canonical_config, late_child_tail.SHORT_32K_VERSION),
            (self.short_32k_config, late_child_tail.CANONICAL_VERSION),
            (self.short_32k_config, late_child_tail.CURSOR_32K_VERSION),
            (self.cursor_32k_config, late_child_tail.SHORT_32K_VERSION),
            (self.cursor_32k_config, late_child_tail.VECTOR_32K_VERSION),
            (self.vector_32k_config, late_child_tail.CURSOR_32K_VERSION),
            (self.vector_32k_config, late_child_tail.PACKED_600K_32K_VERSION),
            (self.packed_600k_config, late_child_tail.VECTOR_32K_VERSION),
            (self.packed_600k_config, late_child_tail.PAIRED24_CUBIC_VERSION),
            (
                self.packed_600k_config,
                late_child_tail.PREPARED_600K_32K_VERSION,
            ),
            (
                self.prepared_600k_config,
                late_child_tail.PACKED_600K_32K_VERSION,
            ),
            (
                self.prepared_600k_config,
                late_child_tail.PREPARED_WINNING_CUBIC_VERSION,
            ),
            (
                self.prepared_winning_config,
                late_child_tail.PREPARED_600K_32K_VERSION,
            ),
            (self.paired24_config, late_child_tail.PACKED_600K_32K_VERSION),
        ):
            with (
                self.subTest(version=version),
                Budget(seconds=2) as budget,
                patch.object(late_child_tail.late_child, "run") as prefix,
                patch.object(late_child_tail, "NativeECM") as build,
                self.assertRaisesRegex(ValueError, "tail checkpoint version"),
            ):
                late_child_tail.run(
                    CHILD,
                    config=config,
                    budget=budget,
                    seed=SEED,
                    lineage=LINEAGE,
                    checkpoint={"version": version},
                )
            prefix.assert_not_called()
            build.assert_not_called()

    @unittest.skipUnless(
        all(
            (
                build_directory(arm64_prac=True, polynomial=wide)
                / "manifest.json"
            ).is_file()
            for wide in (False, True)
        ),
        "ordinary ARM64 reference ECM images",
    )
    def test_32k_portfolio_resumes_through_the_second_suyama_wave(self):
        self._check_tail_resume(
            self.config, late_child_tail.SUYAMA_32K_VERSION, "prac-arm64"
        )

    @unittest.skipUnless(
        all(
            (
                build_directory(arm64_prac=True, **options) / "manifest.json"
            ).is_file()
            for options in (
                {"canonical_four_limb": True},
                {"polynomial": True},
            )
        ),
        "canonical paired and ordinary ARM64 polynomial ECM images",
    )
    def test_canonical_portfolio_resumes_through_the_same_suyama_wave(self):
        self._check_tail_resume(
            self.canonical_config,
            late_child_tail.CANONICAL_VERSION,
            CANONICAL_PRAC_PROGRAM,
        )

    @unittest.skipUnless(
        all(
            (
                build_directory(arm64_prac=True, **options) / "manifest.json"
            ).is_file()
            for options in (
                {"canonical_four_limb": True},
                {"polynomial": True, "short_32k_products": True},
            )
        ),
        "canonical paired and short 32K polynomial ECM images",
    )
    def test_short_32k_portfolio_resumes_with_its_own_codec(self):
        self._check_tail_resume(
            self.short_32k_config,
            late_child_tail.SHORT_32K_VERSION,
            CANONICAL_PRAC_PROGRAM,
            codec=SHORT_32K_CODEC,
        )

    @unittest.skipUnless(
        all(
            (
                build_directory(arm64_prac=True, **options) / "manifest.json"
            ).is_file()
            for options in (
                {"canonical_four_limb": True},
                {
                    "polynomial": True,
                    "short_32k_products": True,
                    "cubic_cursor_32k": True,
                },
            )
        ),
        "canonical paired and compact cubic cursor ECM images",
    )
    def test_cursor_32k_portfolio_resumes_with_its_own_codec(self):
        self._check_tail_resume(
            self.cursor_32k_config,
            late_child_tail.CURSOR_32K_VERSION,
            CANONICAL_PRAC_PROGRAM,
            codec=CURSOR_32K_CODEC,
        )

    @unittest.skipUnless(
        all(
            (
                build_directory(arm64_prac=True, **options) / "manifest.json"
            ).is_file()
            for options in (
                {"canonical_four_limb": True, "vector_row4": True},
                {
                    "polynomial": True,
                    "short_32k_products": True,
                    "cubic_cursor_32k": True,
                },
            )
        ),
        "vector paired and compact cubic cursor ECM images",
    )
    def test_vector_32k_portfolio_records_its_own_build_and_resumes(self):
        self._check_tail_resume(
            self.vector_32k_config,
            late_child_tail.VECTOR_32K_VERSION,
            VECTOR4_PRAC_PROGRAM,
            codec=CURSOR_32K_CODEC,
            paired_wheel=630,
        )

    @unittest.skipUnless(
        all(
            (
                build_directory(arm64_prac=True, **options) / "manifest.json"
            ).is_file()
            for options in (
                {
                    "canonical_four_limb": True,
                    "vector_row4": True,
                    "packed_paired4": True,
                },
                {
                    "polynomial": True,
                    "short_32k_products": True,
                    "cubic_cursor_32k": True,
                },
            )
        ),
        "packed paired and compact cubic cursor ECM images",
    )
    def test_packed_portfolio_records_both_bounds_and_resumes(self):
        for config, version in (
            (self.packed_600k_config, late_child_tail.PACKED_600K_32K_VERSION),
            (self.paired24_config, late_child_tail.PAIRED24_CUBIC_VERSION),
        ):
            with self.subTest(mode=config.allocation.mode):
                self._check_tail_resume(
                    config,
                    version,
                    PACKED4_PRAC_PROGRAM,
                    codec=CURSOR_32K_CODEC,
                    paired_wheel=630,
                    paired_bounds=(554_000, 600_000),
                )

    @unittest.skipUnless(
        all(
            (
                build_directory(arm64_prac=True, **options) / "manifest.json"
            ).is_file()
            for options in (
                {
                    "canonical_four_limb": True,
                    "vector_row4": True,
                    "packed_paired4": True,
                    "repacked_wheel630": True,
                    "strict_repacked600": True,
                },
                {
                    "polynomial": True,
                    "short_32k_products": True,
                    "cubic_cursor_32k": True,
                },
            )
        ),
        "prepared strict 600K and compact cubic cursor ECM images",
    )
    def test_prepared_portfolio_records_both_bounds_and_resumes(self):
        for config, version in (
            (
                self.prepared_600k_config,
                late_child_tail.PREPARED_600K_32K_VERSION,
            ),
            (
                self.prepared_winning_config,
                late_child_tail.PREPARED_WINNING_CUBIC_VERSION,
            ),
        ):
            with self.subTest(mode=config.allocation.mode):
                self._check_tail_resume(
                    config,
                    version,
                    STRICT600_PRAC_PROGRAM,
                    codec=CURSOR_32K_CODEC,
                    paired_wheel=630,
                    paired_bounds=(554_000, 600_000),
                )

    @unittest.skipUnless(
        all(
            (
                build_directory(
                    arm64_prac=True,
                    canonical_four_limb=True,
                    vector_row4=vector,
                )
                / "manifest.json"
            ).is_file()
            for vector in (False, True)
        ),
        "canonical and vector paired ARM64 reference ECM images",
    )
    def test_vector_paired_checkpoint_binds_the_image_and_wheel(self):
        sigmas = (6, 7, 8)
        bounds = (10_000, 554_000)
        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            NativeECM(
                *bounds,
                budget,
                stage_one=CANONICAL_PRAC_PROGRAM,
                paired_wheel=630,
            ) as control,
            Budget(seconds=5, cpu_seconds=5) as stop_budget,
            NativeECM(
                *bounds,
                stop_budget,
                stage_one=VECTOR4_PRAC_PROGRAM,
                paired_wheel=630,
            ) as vector,
        ):
            budget_before = stop_budget.used
            stop_budget.cancelled = lambda: stop_budget.used > budget_before
            stopped = vector.run(CHILD, sigmas, stop_budget)
            self.assertEqual(stopped.reason, "cancelled")
            identity = stopped.checkpoint["payload"]["identity"]
            self.assertEqual(identity["build"], vector.build)
            self.assertEqual(identity["stage_one"], VECTOR4_PRAC_PROGRAM)
            self.assertEqual(identity["paired_wheel"], 630)
            with self.assertRaisesRegex(ValueError, "identity changed"):
                control.run(
                    CHILD, sigmas, budget, checkpoint=stopped.checkpoint
                )
            expected = control.run(CHILD, sigmas, budget)
            self.assertIsNone(expected.checkpoint)
            with Budget(seconds=5, cpu_seconds=5) as continued:
                result = vector.run(
                    CHILD, sigmas, continued, checkpoint=stopped.checkpoint
                )
            self.assertEqual(expected, result)

    def _check_tail_resume(
        self,
        config,
        version,
        prefix_program,
        *,
        codec=late_child_tail.CODEC,
        paired_wheel=None,
        paired_bounds=None,
    ):
        root = int(
            "5250229737616921562761489941477947763634"
            "8913956590394148572145098006639840989203"
        )
        child = int(
            "1448855670076752478521099877139089429"
            "265226205362479524041442333086688357"
        )
        seed = 12582928443771820470

        def interrupt_tail(b1, b2, budget, **options):
            self.assertEqual((b1, b2), (32_000, 3_000_000))
            boundary = budget.used + 12_000
            budget.cancelled = lambda: budget.used > boundary
            return NativeECM(b1, b2, budget, **options)

        with (
            Budget(seconds=8, cpu_seconds=8) as budget,
            patch.object(late_child_tail, "NativeECM", interrupt_tail),
        ):
            stopped = factorize_bounded(
                root, config=config, budget=budget, seed=seed
            )
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(stopped.result.reconstruct(), root)
        payload = stopped.checkpoint["payload"]
        current = payload["state"]["current"]
        self.assertEqual(current["n"], child)
        self.assertEqual(
            payload["config"]["allocation"]["mode"],
            config.allocation.mode,
        )
        saved = current["worker_checkpoint"]
        self.assertEqual(saved["version"], version)
        stopped_job = [
            row for row in stopped.ecm_execution["jobs"] if row["n"] == child
        ][-1]
        self.assertEqual(stopped_job["stage_one"], prefix_program)
        if paired_bounds is not None:
            last = stopped_job["tier_decisions"][-1]
            self.assertEqual(
                (last["assignment_b2"], last["b2"]), paired_bounds
            )
        if paired_wheel is not None:
            self.assertEqual(
                stopped_job["tier_decisions"][-1]["paired_wheel"], paired_wheel
            )
            self.assertEqual(
                saved["payload"]["prefix_build"],
                stopped_job["build"]["library_sha256"],
            )
        identity = saved["payload"]["search"]["payload"]["identity"]
        self.assertEqual((identity["b1"], identity["b2"]), (32_000, 3_000_000))
        self.assertEqual(identity["curves"], 16)
        self.assertEqual(identity["polynomial_codec"], codec)
        self.assertEqual(
            identity["build"],
            stopped_job["extension"]["build"]["library_sha256"],
        )

        with (
            Budget(seconds=8, cpu_seconds=8) as budget,
            patch.object(late_child_tail.late_child, "run") as prefix,
        ):
            resumed = factorize_bounded(
                root, budget=budget, checkpoint=stopped.checkpoint
            )
        prefix.assert_not_called()
        self.assertTrue(resumed.result.complete)
        self.assertEqual(resumed.result.reconstruct(), root)
        self.assertIn(
            459276504951002205683, {f.value for f in resumed.result.factors}
        )
        job = [
            row for row in resumed.ecm_execution["jobs"] if row["n"] == child
        ][-1]
        self.assertEqual(job["reason"], config.allocation.mode)
        self.assertEqual(job["stage_one"], prefix_program)
        if paired_bounds is not None:
            last = job["tier_decisions"][-1]
            self.assertEqual(
                (last["assignment_b2"], last["b2"]), paired_bounds
            )
        if paired_wheel is not None:
            self.assertEqual(
                job["tier_decisions"][-1]["paired_wheel"], paired_wheel
            )
        self.assertTrue(
            all(tier["progress"] == "saved" for tier in job["tier_decisions"])
        )
        self.assertEqual(job["extension"]["polynomial"], [4620, 480, codec])
        self.assertEqual(job["extension"]["factor_stage"], 2)
        self.assertEqual(job["extension"]["completed"], 16)

    @unittest.skipUnless(
        (
            build_directory(
                arm64_prac=True, padded_point_radix=True, padded_zero_word=True
            )
            / "manifest.json"
        ).is_file(),
        "padded zero-word ARM64 reference ECM image",
    )
    def test_32k_allocation_bypasses_extra_ecm_on_padded_child(self):
        root = int(
            "1823481148943794353431810668152360657145"
            "8791310860868481656041105951953035621924"
        )
        child = int(
            "1159975285587655441114383376687252326428"
            "6762920394954504870255156457985391617"
        )
        for config in (
            self.config,
            self.canonical_config,
            self.vector_32k_config,
            self.packed_600k_config,
            self.paired24_config,
        ):
            with (
                self.subTest(mode=config.allocation.mode),
                Budget(seconds=8, cpu_seconds=8) as budget,
                patch.object(late_child_tail, "run") as tail,
            ):
                result = factorize_bounded(
                    root,
                    config=config,
                    budget=budget,
                    seed=5750890526597481972,
                )
                tail.assert_not_called()
                self.assertTrue(result.result.complete)
                self.assertEqual(result.result.reconstruct(), root)
                job = [
                    row
                    for row in result.ecm_execution["jobs"]
                    if row["n"] == child
                ][-1]
                self.assertEqual(job["reason"], config.allocation.mode)
                self.assertEqual(
                    job["stage_one"], "prac-arm64-padded-zero-word"
                )
                self.assertEqual(
                    job["tier_decisions"][-1]["paired_wheel"], 630
                )
                self.assertNotIn("extension", job)
                self.assertNotIn("paired_suffix", job)
