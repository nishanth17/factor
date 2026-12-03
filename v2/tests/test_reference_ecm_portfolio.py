"""Preserve the normal portfolio and checkpoint contracts with explicit ECM."""

import unittest
from dataclasses import replace
from hashlib import sha256
from types import SimpleNamespace
from unittest.mock import Mock, patch

from v2.ecm.reference_native import sized_child
from v2.ecm.reference_native.build import BUILD, WIDE_BUILD, build_directory
from v2.ecm.reference_native.executor import ReferenceECMExecutor
from v2.ecm.reference_native.owner import WIDE_CODECS, NativeECM
from v2.ecm.workers import WorkerRun
from v2.execution.allocation import (
    ROOT_WITH_SIZED_CHILD_PRETEST,
    ECMAllocation,
    HandoffRequiredError,
    PretestBudget,
)
from v2.execution.budget import Budget
from v2.portfolio import PortfolioConfig, factorize_bounded

CONFIG = PortfolioConfig(
    trial_bound=2,
    pm1_attempts=0,
    rho_attempts=0,
    siqs=None,
    ecm_tiers=((11, 47, 8), (29, 181, 8)),
    ecm_kernel="python",
)
COMPOSITE = 137 * 1_000_003


class ChartTierConfigurationTests(unittest.TestCase):
    def test_chart_tier_binds_modulus_and_requires_the_configured_shape(self):
        width = (COMPOSITE.bit_length() + 7) // 8
        packet = b"\x02\x01" + (42).to_bytes(4 * width, "big")
        config = replace(CONFIG, ecm_tiers=((11, 47, 2),))

        with self.assertRaisesRegex(TypeError, "immutable"):
            ReferenceECMExecutor(
                chart_tiers={(COMPOSITE, 0): bytearray(packet)}
            )
        with self.assertRaisesRegex(ValueError, "invalid size"):
            ReferenceECMExecutor(chart_tiers={(COMPOSITE, 0): packet[:-1]})
        with self.assertRaisesRegex(ValueError, "odd modulus"):
            ReferenceECMExecutor(chart_tiers={(2 * COMPOSITE, 0): packet})

        for tier, records, workers, problem in (
            (1, packet * 2, 2, "outside the schedule"),
            (0, packet, 2, "differs from tier quota"),
            (0, packet * 2, 1, "at least two workers"),
        ):
            with self.subTest(problem=problem), Budget(seconds=5) as budget:
                executor = ReferenceECMExecutor(
                    chart_tiers={(COMPOSITE, tier): records}, workers=workers
                )
                with self.assertRaisesRegex(ValueError, problem):
                    executor.run(COMPOSITE, config=config, budget=budget)

    @unittest.skipUnless(
        (BUILD / "manifest.json").is_file(), "native ECM build"
    )
    def test_chart_tier_clips_to_the_pretest_prefix(self):
        width = (COMPOSITE.bit_length() + 7) // 8
        skipped = b"\x00\x03" + bytes(4 * width)
        factor = b"\x00\x02" + (137).to_bytes(width, "big") + bytes(3 * width)
        records = skipped * 2 + factor
        config = replace(CONFIG, ecm_tiers=((11, 47, 3),))
        executor = ReferenceECMExecutor(
            workers=2,
            native_pretest_curve_limit=2,
            chart_tiers={(COMPOSITE, 0): records},
        )
        policy = ECMAllocation(
            mode="native-siqs-pretest", pretest_work=100_000
        )

        with Budget(seconds=5) as budget:
            limited = executor.run(
                COMPOSITE,
                config=config,
                budget=PretestBudget(budget, policy, fallback=False),
            )
        (tier,) = limited.stats["ecm_execution"]["tier_decisions"]
        self.assertIsNone(limited.divisor)
        self.assertEqual(tier["quota"], 2)
        self.assertEqual(tier["completed"], 2)
        self.assertEqual(tier["chart_records"]["count"], 3)

        with Budget(seconds=5) as budget:
            complete = executor.run(COMPOSITE, config=config, budget=budget)
        self.assertEqual(complete.divisor, 137)


class SizedChildReferencePortfolioTests(unittest.TestCase):
    def test_short_transforms_select_only_the_measured_byte_width(self):
        control = ReferenceECMExecutor(seed=17)
        selected = ReferenceECMExecutor(
            seed=17, sized_child_short_transforms=True
        )
        self.assertNotEqual(control.identity, selected.identity)
        with self.assertRaisesRegex(ValueError, "requires a boolean"):
            ReferenceECMExecutor(sized_child_short_transforms=1)

        policy = ECMAllocation(
            mode=ROOT_WITH_SIZED_CHILD_PRETEST, pretest_work=118_000
        )
        config = replace(CONFIG, allocation=policy)
        for reference, bits, codec in (
            (control, 217, "rns"),
            (selected, 216, "rns"),
            (selected, 217, "rns-short-montgomery-crt"),
            (selected, 224, "rns-short-montgomery-crt"),
            (selected, 225, "rns"),
        ):
            with (
                self.subTest(bits=bits, codec=codec),
                Budget(seconds=4) as budget,
                patch.object(sized_child, "ReferenceECMExecutor") as nested,
            ):
                nested.return_value.run.return_value = WorkerRun(
                    None, "work_limit", {"native_progress": 7}, {}
                )
                n = (1 << (bits - 1)) + 1
                arguments = dict(
                    config=config,
                    budget=PretestBudget(budget, policy, fallback=True),
                    lineage="child",
                    allowance=118_000,
                )
                result = sized_child.run(
                    n, reference=reference, checkpoint=None, **arguments
                )
                self.assertEqual(
                    nested.call_args.kwargs["polynomial_tiers"],
                    ((*sized_child.GEOMETRY[:-1], codec),),
                )
                if codec == "rns-short-montgomery-crt":
                    with self.assertRaisesRegex(
                        ValueError, "child ECM checkpoint"
                    ):
                        sized_child.run(
                            n,
                            reference=control,
                            checkpoint=result.checkpoint,
                            **arguments,
                        )
                    nested.assert_called_once()

    def test_resume_preserves_tiers_and_remaining_child_work(self):
        p, q = (
            1811031490973400869,
            1167776011563831208913742230723098347288127547,
        )
        child = p * q
        original = (2**22) * child
        config = replace(
            CONFIG,
            allocation=ECMAllocation(
                mode=ROOT_WITH_SIZED_CHILD_PRETEST,
                pretest_work=9,
            ),
        )
        native_progress = {"native_progress": 7}
        execution = dict(
            backend="reference-native", native_entries=1, tier_decisions=[]
        )
        reference = ReferenceECMExecutor(seed=17, stage_one="prac-arm64")
        recorded = []

        def attempt(value, *, config, budget, lineage, checkpoint):
            self.assertTrue(reference.lock.locked())
            self.assertEqual(
                (value, config.ecm_tiers), (child, sized_child.TIERS)
            )
            self.assertEqual(lineage, f"{original}/{child}/1")
            self.assertIsInstance(budget, PretestBudget)
            before = budget.used
            recorded.append((before, budget.policy.pretest_work - before))
            stats = {"ecm_execution": dict(execution)}
            if checkpoint is None:
                budget.consume(41_000)
                return WorkerRun(None, "work_limit", native_progress, stats)

            self.assertEqual(checkpoint, native_progress)
            budget.consume(7_000)
            with self.assertRaisesRegex(HandoffRequiredError, "pretest_work"):
                budget.consume(1)
            return WorkerRun(p, "factor", {}, stats)

        owner = Mock()
        recipe = SimpleNamespace(digits=64)
        with (
            patch.object(sized_child, "ReferenceECMExecutor") as selected,
            patch(
                "v2.execution.native_qs_pretest.admit",
                return_value=((owner, recipe), None),
            ) as admit,
            Budget(seconds=4) as initial,
        ):
            selected.return_value.run.side_effect = attempt
            stopped = factorize_bounded(
                original,
                config=config,
                budget=initial,
                ecm_executor=reference,
            )
            self.assertEqual(stopped.reason, "work_limit")
            self.assertEqual(stopped.result.reconstruct(), original)
            saved = stopped.checkpoint["payload"]["state"]["current"][
                "worker_checkpoint"
            ]
            self.assertEqual(saved["payload"]["remaining"], 7_000)
            with Budget(seconds=4) as more:
                resumed = factorize_bounded(
                    original,
                    config=config,
                    budget=more,
                    ecm_executor=reference,
                    checkpoint=stopped.checkpoint,
                )

        self.assertEqual(
            [available for _, available in recorded], [48_000, 7_000]
        )
        self.assertGreater(recorded[1][0], stopped.work_used)
        self.assertEqual(admit.call_count, 1)
        self.assertFalse(reference.lock.locked())
        owner.close.assert_called_once()
        self.assertTrue(resumed.result.complete)
        self.assertEqual(resumed.result.reconstruct(), original)
        self.assertEqual([f.value for f in resumed.result.factors], [2, p, q])


class ReferencePortfolioAdmissionTests(unittest.TestCase):
    def test_earlier_completion_does_not_load_reference_build(self):
        with (
            Budget(seconds=5, cpu_seconds=5, rss_bytes=8 * 2**30) as budget,
            patch(
                "v2.ecm.reference_native.owner._build",
                side_effect=AssertionError("early reference preparation"),
            ),
        ):
            run = factorize_bounded(
                97,
                config=CONFIG,
                budget=budget,
                ecm_executor=ReferenceECMExecutor(seed=9),
            )
        self.assertEqual(run.result.reconstruct(), 97)
        self.assertTrue(run.result.complete)

    def test_explicit_curve_family_tier_binds_family_and_worker_count(self):
        settings = dict(curve_tiers={(11, 47): "suyama11-quotient"})
        chosen = ReferenceECMExecutor(**settings)
        team = ReferenceECMExecutor(workers=2, **settings)
        other = ReferenceECMExecutor(curve_tiers={(11, 47): "cd"})
        self.assertNotEqual(chosen.identity, team.identity)
        self.assertNotEqual(chosen.identity, other.identity)
        self.assertNotEqual(chosen.identity, ReferenceECMExecutor().identity)


@unittest.skipUnless(
    (build_directory(curve_families=True) / "manifest.json").is_file(),
    "native ECM with CURVE_FAMILY curves",
)
class NativeF2SourcePortfolioTests(unittest.TestCase):
    def test_proper_setup_factor_routes_through_ecm_receipt(self):
        n = 7 * 1_000_003
        executor = ReferenceECMExecutor(
            seed=9, curve_tiers={(11, 47): "suyama11-quotient"}
        )
        with Budget(seconds=5, cpu_seconds=5) as budget:
            run = factorize_bounded(
                n, config=CONFIG, budget=budget, ecm_executor=executor
            )

        self.assertEqual(run.result.reconstruct(), n)
        self.assertTrue(run.result.complete)
        (job,) = run.ecm_execution["jobs"]
        first, other = job["tier_decisions"]
        self.assertEqual(first["curve_family"], "suyama11-quotient")
        self.assertEqual(first["completed"], 1)
        self.assertEqual(first["progress"], "factor")
        self.assertEqual(first["curve_source"]["replay_actions"], 0)
        self.assertEqual(other["progress"], "not-reached")
        self.assertIn("curve_family-paired", job["curve_family_builds"])

    def test_team_handoff_reports_paid_setup_and_unused_workers(self):
        n = 7 * 1_000_003
        executor = ReferenceECMExecutor(
            seed=9, workers=3, curve_tiers={(11, 47): "suyama11-quotient"}
        )
        with Budget(seconds=5, cpu_seconds=5) as budget:
            run = factorize_bounded(
                n, config=CONFIG, budget=budget, ecm_executor=executor
            )
        self.assertTrue(run.result.complete)
        self.assertEqual(run.result.reconstruct(), n)
        (receipt,) = run.ecm_execution["jobs"]
        self.assertEqual(receipt["actual_workers"], 0)
        self.assertEqual(receipt["discarded_actions"], 0)
        self.assertGreater(receipt["native_entries"], 0)
        self.assertEqual(receipt["tier_decisions"][0]["completed"], 1)


@unittest.skipUnless((BUILD / "manifest.json").is_file(), "native ECM build")
class NativeReferencePortfolioTests(unittest.TestCase):
    def factorize(self, **options):
        with Budget(seconds=5, cpu_seconds=5, rss_bytes=8 * 2**30) as budget:
            return factorize_bounded(
                COMPOSITE,
                config=CONFIG,
                budget=budget,
                ecm_executor=ReferenceECMExecutor(seed=9),
                **options,
            )

    def test_explicit_factorization_and_actual_receipt(self):
        run = self.factorize()
        self.assertEqual(run.result.reconstruct(), COMPOSITE)
        self.assertTrue(run.result.complete)
        self.assertEqual(run.ecm_execution["backend"], "reference-native")
        self.assertGreater(run.ecm_execution["native_entries"], 0)

    def test_pretest_work_boundary_charges_every_action(self):
        with Budget(seconds=5, cpu_seconds=5, rss_bytes=8 * 2**30) as budget:
            allocation = ECMAllocation(mode="pretest", pretest_work=12)
            ledger = PretestBudget(budget, allocation, fallback=True)
            with NativeECM(1000, 10_000, ledger) as owner:
                with self.assertRaisesRegex(
                    HandoffRequiredError, "pretest_work"
                ):
                    owner.run(COMPOSITE, [42], ledger)
                self.assertEqual(budget.used, 12)

    def test_scoped_handoff_retains_incurred_native_actions(self):
        n = 440054034826859056921224347106145832973598799449799064289819
        allocation = ECMAllocation(mode="pretest", pretest_work=2**40)
        config = replace(
            CONFIG, allocation=allocation, ecm_tiers=((1000, 10000, 2),)
        )
        original = NativeECM._run

        def handoff_during_curve(owner, number, stream, budget, *args):
            policy = replace(allocation, pretest_work=budget.used + 12)
            ledger = PretestBudget(budget.budget, policy, fallback=False)
            return original(owner, number, stream, ledger, *args)

        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch.object(NativeECM, "_run", handoff_during_curve),
        ):
            run = factorize_bounded(
                n,
                config=config,
                budget=budget,
                ecm_executor=ReferenceECMExecutor(seed=9),
            )
        self.assertEqual(run.result.reconstruct(), n)
        self.assertEqual(run.reason, "pretest_exhausted")
        (job,) = run.ecm_execution["jobs"]
        self.assertGreater(job["native_entries"], 0)
        (tier,) = job["tier_decisions"]
        self.assertEqual(tier["incurred_actions"], 12)
        self.assertEqual(tier["completed"], 0)
        self.assertEqual(tier["progress"], "pretest_work")
        self.assertIsNone(run.checkpoint["payload"]["state"]["current"])

    def test_budget_stop_and_portfolio_resume_preserve_native_history(self):
        original = NativeECM._run

        def stop_after_native_work(owner, n, stream, budget, *args):
            initial_work = budget.used
            budget.cancelled = lambda: budget.used > initial_work
            return original(owner, n, stream, budget, *args)

        with patch.object(NativeECM, "_run", stop_after_native_work):
            stopped = self.factorize()
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(stopped.result.reconstruct(), COMPOSITE)
        completed = self.factorize(checkpoint=stopped.checkpoint)
        self.assertEqual(
            completed.ecm_execution["backend"], "reference-native"
        )
        self.assertEqual(completed.result, self.factorize().result)

    def test_paired_tier_resume_binds_selected_wheel(self):
        n = 440054034826859056921224347106145832973598799449799064289819
        config = replace(CONFIG, ecm_tiers=((1000, 10000, 2),))
        original = NativeECM._run

        def stop_during_curve(owner, number, stream, budget, *args):
            initial_work = budget.used
            budget.cancelled = lambda: budget.used > initial_work
            return original(owner, number, stream, budget, *args)

        def factorize(wheel, **options):
            executor = ReferenceECMExecutor(
                seed=9, paired_tiers=((1000, 10000, wheel),)
            )
            with Budget(seconds=5, cpu_seconds=5) as budget:
                return factorize_bounded(
                    n,
                    config=config,
                    budget=budget,
                    ecm_executor=executor,
                    **options,
                )

        with patch.object(NativeECM, "_run", stop_during_curve):
            stopped = factorize(630)
        self.assertEqual(stopped.reason, "cancelled")
        job = stopped.ecm_execution["jobs"][0]
        self.assertEqual(job["tier_decisions"][0]["paired_wheel"], 630)
        self.assertEqual(job["tier_decisions"][0]["completed"], 0)
        with self.assertRaises(ValueError):
            factorize(2310, checkpoint=stopped.checkpoint)

        resumed = factorize(630, checkpoint=stopped.checkpoint)
        self.assertEqual(resumed.result.reconstruct(), n)
        self.assertEqual(resumed.result, factorize(630).result)
        self.assertGreater(resumed.work_used, stopped.work_used)

    @unittest.skipUnless(
        (WIDE_BUILD / "manifest.json").is_file(), "polynomial native ECM build"
    )
    def test_mixed_continuation_resume_binds_both_builds(self):
        n = 440054034826859056921224347106145832973598799449799064289819
        config = replace(CONFIG, ecm_tiers=((11, 47, 1), (2000, 55000, 1)))
        geometry = ((2000, 55000, 210, 24, "gmp"),)
        original = NativeECM._run

        def stop_in_wide(owner, number, stream, budget, *args):
            if owner.polynomial is None:
                return original(owner, number, stream, budget, *args)
            budget.cancelled = (
                lambda: owner.lib.ref_batch_wide_work(owner.batch) > 100
            )
            try:
                return original(owner, number, stream, budget, *args)
            finally:
                budget.cancelled = None

        def factorize(tiers=geometry, **options):
            executor = ReferenceECMExecutor(seed=9, polynomial_tiers=tiers)
            with Budget(seconds=5, cpu_seconds=5) as budget:
                return factorize_bounded(
                    n,
                    config=config,
                    budget=budget,
                    ecm_executor=executor,
                    **options,
                )

        with patch.object(NativeECM, "_run", stop_in_wide):
            stopped = factorize()
        self.assertEqual(stopped.reason, "cancelled")
        job = stopped.ecm_execution["jobs"][0]
        self.assertTrue(job["build"] and job["polynomial_build"])
        self.assertGreater(job["polynomial_work"], 100)
        self.assertEqual(job["tier_decisions"][0]["completed"], 1)

        resumed = factorize(checkpoint=stopped.checkpoint)
        self.assertEqual(resumed.result, factorize().result)
        self.assertEqual(resumed.result.reconstruct(), n)
        self.assertGreater(resumed.work_used, stopped.work_used)
        with self.assertRaises(ValueError):
            factorize(
                ((2000, 55000, 210, 23, "gmp"),), checkpoint=stopped.checkpoint
            )

    @unittest.skipUnless(
        (WIDE_BUILD / "manifest.json").is_file(), "polynomial native ECM build"
    )
    def test_short_root_projection_binds_factor_resume(self):
        n = 440054034826859056921224347106145832973598799449799064289819
        short = "rns-short-root-projection"
        config = replace(CONFIG, ecm_tiers=((2000, 5000, 4),))
        original = NativeECM._run

        with (
            Budget(seconds=5) as budget,
            NativeECM(11, 47, budget, polynomial=(6, 1)) as probe,
        ):
            if not probe.lib.ref_wide_codecs() & (1 << WIDE_CODECS["rns"]):
                self.skipTest("RNS packed convolution unavailable")

        def stop_in_projection(owner, number, stream, budget, *args):
            budget.cancelled = lambda: owner.read_wide_work(owner.batch) > 100
            try:
                return original(owner, number, stream, budget, *args)
            finally:
                budget.cancelled = None

        def factorize(codec, **options):
            executor = ReferenceECMExecutor(
                seed=9,
                polynomial_tiers=((2000, 5000, 210, 24, codec),),
                polynomial_workers=2,
                polynomial_extension="dickson-3",
                stage_one="prac",
            )
            with Budget(seconds=5, cpu_seconds=5) as budget:
                return factorize_bounded(
                    n,
                    config=config,
                    budget=budget,
                    ecm_executor=executor,
                    **options,
                )

        with patch.object(NativeECM, "_run", stop_in_projection):
            stopped = factorize(short)
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(stopped.result.reconstruct(), n)
        (job,) = stopped.ecm_execution["jobs"]
        (tier,) = job["tier_decisions"]
        self.assertEqual(tier["polynomial"], [210, 24, short])
        self.assertGreater(job["polynomial_work"], 100)
        with self.assertRaises(ValueError):
            factorize("rns", checkpoint=stopped.checkpoint)
        resumed = factorize(short, checkpoint=stopped.checkpoint)
        self.assertEqual(resumed.result, factorize("rns").result)
        self.assertEqual(resumed.result.reconstruct(), n)
        self.assertGreater(resumed.work_used, stopped.work_used)

    @unittest.skipUnless(
        (WIDE_BUILD / "manifest.json").is_file(), "polynomial native ECM build"
    )
    def test_ordered_chart_tier_binds_factor_resume(self):
        proper = 2**89 - 1
        n = proper * (2**107 - 1)
        width = (n.bit_length() + 7) // 8
        first = b"\x02\x01" + (42).to_bytes(4 * width, "big")
        second = b"\x02\x01" + (43).to_bytes(4 * width, "big")
        # A caller may supply a checked setup divisor as a terminal chart.
        known = b"\x00\x02" + proper.to_bytes(width, "big") + bytes(3 * width)
        records = first + second + known
        config = replace(CONFIG, ecm_tiers=((2000, 5000, 3),))
        original = NativeECM._run

        def stop_in_chart(owner, number, stream, budget, *args, **options):
            budget.cancelled = lambda: owner.read_wide_work(owner.batch) > 100
            try:
                return original(
                    owner, number, stream, budget, *args, **options
                )
            finally:
                budget.cancelled = None

        def factorize(charts, **options):
            executor = ReferenceECMExecutor(
                seed=9,
                chart_tiers={(n, 0): charts},
                polynomial_tiers=((2000, 5000, 210, 24, "gmp"),),
                polynomial_workers=2,
                polynomial_extension="dickson-3",
                stage_one="prac",
            )
            with Budget(seconds=5, cpu_seconds=5) as budget:
                return factorize_bounded(
                    n,
                    config=config,
                    budget=budget,
                    ecm_executor=executor,
                    **options,
                )

        with patch.object(NativeECM, "_run", stop_in_chart):
            stopped = factorize(records)
        self.assertEqual(stopped.reason, "cancelled")
        self.assertEqual(stopped.result.reconstruct(), n)
        (job,) = stopped.ecm_execution["jobs"]
        (tier,) = job["tier_decisions"]
        self.assertEqual(
            tier["chart_records"],
            {
                "count": 3,
                "sha256": sha256(records).hexdigest(),
            },
        )
        self.assertGreater(job["polynomial_work"], 100)
        with self.assertRaises(ValueError):
            factorize(second + first + known, checkpoint=stopped.checkpoint)

        resumed = factorize(records, checkpoint=stopped.checkpoint)
        self.assertEqual(resumed.result, factorize(records).result)
        self.assertTrue(resumed.result.complete)
        self.assertEqual(resumed.result.reconstruct(), n)
        self.assertGreater(resumed.work_used, stopped.work_used)

    @unittest.skipUnless(
        (WIDE_BUILD / "manifest.json").is_file(), "polynomial native ECM build"
    )
    def test_mixed_polynomial_team_resume_binds_workers_and_program(self):
        n = 440054034826859056921224347106145832973598799449799064289819
        config = replace(CONFIG, ecm_tiers=((11, 47, 1), (2000, 55000, 2)))
        original = NativeECM._run

        def stop_in_team(owner, number, stream, budget, *args):
            if owner.polynomial is None:
                return original(owner, number, stream, budget, *args)
            budget.cancelled = lambda: owner.read_wide_work(owner.batch) > 100
            try:
                return original(owner, number, stream, budget, *args)
            finally:
                budget.cancelled = None

        def factorize(workers=2, stage_one="prac", **options):
            executor = ReferenceECMExecutor(
                seed=9,
                polynomial_tiers=((2000, 55000, 210, 24, "gmp"),),
                polynomial_workers=workers,
                stage_one=stage_one,
            )
            with Budget(seconds=5, cpu_seconds=5) as budget:
                return factorize_bounded(
                    n,
                    config=config,
                    budget=budget,
                    ecm_executor=executor,
                    **options,
                )

        with patch.object(NativeECM, "_run", stop_in_team):
            stopped = factorize()
        self.assertEqual(stopped.reason, "cancelled")
        job = stopped.ecm_execution["jobs"][0]
        self.assertEqual(job["topology"], "mixed")
        self.assertEqual(job["actual_workers"], 2)
        self.assertEqual(job["polynomial_workers"], 2)
        self.assertEqual(job["stage_one"], "prac")
        self.assertGreater(job["polynomial_work"], 100)
        with self.assertRaises(ValueError):
            factorize(workers=1, checkpoint=stopped.checkpoint)
        with self.assertRaises(ValueError):
            factorize(stage_one="prime-powers", checkpoint=stopped.checkpoint)
        resumed = factorize(checkpoint=stopped.checkpoint)
        self.assertEqual(resumed.result, factorize().result)
        self.assertGreater(resumed.work_used, stopped.work_used)

    @unittest.skipUnless(
        (WIDE_BUILD / "manifest.json").is_file(), "polynomial native ECM build"
    )
    def test_dickson_portfolio_reports_explicit_extension(self):
        n = 440054034826859056921224347106145832973598799449799064289819
        config = replace(CONFIG, ecm_tiers=((2000, 55000, 2),))
        tiers = ((2000, 55000, 210, 24, "gmp"),)
        linear = ReferenceECMExecutor(seed=9, polynomial_tiers=tiers)
        cubic = ReferenceECMExecutor(
            seed=9,
            polynomial_tiers=tiers,
            polynomial_extension="dickson-3",
        )
        self.assertNotEqual(linear.identity, cubic.identity)

        with Budget(seconds=5, cpu_seconds=5) as budget:
            run = factorize_bounded(
                n, config=config, budget=budget, ecm_executor=cubic
            )
        self.assertEqual(run.result.reconstruct(), n)
        job = run.ecm_execution["jobs"][0]
        self.assertEqual(
            job["tier_decisions"][0]["polynomial_extension"], "dickson-3"
        )
        self.assertGreater(job["polynomial_work"], 0)
