"""Remaining actual-family stage one with no setup or stage-two work."""

import copy
import json
import pickle
import unittest
from itertools import product
from unittest.mock import patch

from v2.ecm.chains import supports_modulus
from v2.ecm.curve_native_continuation import NativePreparedStageOne
from v2.ecm.native_packet import SOURCE
from v2.execution import stage_jobs
from v2.execution.budget import Budget, BudgetExhaustedError
from v2.execution.portfolio_config import (
    PortfolioConfig,
    close_execution_context,
)
from v2.tests.test_curve_family_native_continuation import (
    actual_family_states,
    configuration,
    source_context,
)

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()


def allowance(**options):
    return Budget(seconds=15, cpu_seconds=15, rss_bytes=8 * 2**30, **options)


def initial(n, point, a24, b1, b2):
    job = stage_jobs.new_job("ecm", n, 0, b1, b2)
    job.update(phase="stage_one", value=list(point), a24=a24)
    return job


def python_finish(job, budget, source, config):
    while not job["done"] and job["phase"] == "stage_one":
        stage_jobs.advance_job(job, budget, source, config)
    while not job["done"] and job["phase"] == "replay":
        stage_jobs.advance_job(job, budget, source, config)
        if job["phase"] == "stage_one":
            return python_finish(job, budget, source, config)
    return job


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativePreparedTests(unittest.TestCase):
    def test_partial_actual_families_widths_and_cursors_match_python(self):
        with allowance() as budget, NativePreparedStageOne() as owner:
            count = 0
            for n in (1009, 10**60 - 17, 10**80 - 11, 10**100 - 17):
                config = configuration(127, 257)
                source = source_context(config, budget)
                try:
                    for (
                        family,
                        model,
                        point,
                        coefficient,
                        _,
                    ) in actual_family_states(n, budget):
                        if model != "montgomery":
                            continue
                        for actions in (0, 2, 19):
                            saved = initial(n, point, coefficient, 127, 257)
                            for _ in range(actions):
                                if (
                                    saved["done"]
                                    or saved["phase"] != "stage_one"
                                ):
                                    break
                                stage_jobs.advance_job(
                                    saved, budget, source, config
                                )
                            if saved["done"] or saved["phase"] != "stage_one":
                                continue
                            expected = python_finish(
                                copy.deepcopy(saved), budget, source, config
                            )
                            actual = owner.run(
                                copy.deepcopy(saved),
                                budget,
                                source,
                                config,
                                family=family,
                            )
                            self.assertEqual(
                                actual, expected, (n, family, actions)
                            )
                            self.assertNotIn("sigma", actual)
                            self.assertNotIn("curve_family_source", actual)
                            json.dumps(actual)
                            self.assertEqual(
                                owner.packet.statistics["setup_ops"], 0
                            )
                            self.assertEqual(
                                owner.packet.statistics["stage_two_ops"], 0
                            )
                            count += 1
                finally:
                    close_execution_context(source)
            self.assertGreater(count, 40)
            self.assertEqual(owner.native_entries, count)

    def test_accepted_prac_and_stage_one_boundary_survive_coarse_segments(
        self,
    ):
        with allowance() as budget, NativePreparedStageOne() as owner:
            for n, mode in product(
                (10**80 - 11, 10**100 - 17), ("off", "reuse")
            ):
                config = PortfolioConfig(
                    trial_bound=2,
                    rho_attempts=0,
                    pm1_attempts=0,
                    siqs=None,
                    ecm_tiers=((2000, 2003, 8),),
                    ecm_kernel="python",
                    ecm_chain_mode=mode,
                    ecm_program_bytes=1024**2 if mode == "reuse" else 0,
                    ecm_chain_bytes=8 * 1024**2 if mode == "reuse" else 0,
                )
                source = source_context(config, budget)
                try:
                    _, _, point, coefficient, _ = next(
                        actual_family_states(n, budget)
                    )
                    saved = initial(n, point, coefficient, 2000, 2003)
                    for _ in range(2):
                        if saved["done"] or saved["phase"] != "stage_one":
                            break
                        stage_jobs.advance_job(saved, budget, source, config)
                    self.assertFalse(saved["done"])
                    expected = python_finish(
                        copy.deepcopy(saved), budget, source, config
                    )
                    actual = owner.run(
                        copy.deepcopy(saved),
                        budget,
                        source,
                        config,
                        family="suyama11",
                    )
                    self.assertEqual(actual, expected, mode)
                    self.assertEqual(owner.packet.statistics["setup_ops"], 0)
                    self.assertEqual(
                        owner.packet.statistics["stage_two_ops"], 0
                    )
                    self.assertGreater(
                        owner.packet.statistics["stage_one_ops"], 0
                    )
                    if mode == "reuse" and supports_modulus(n):
                        self.assertGreater(actual.get("chain_chunks", 0), 0)
                    else:
                        self.assertEqual(actual.get("chain_chunks", 0), 0)
                finally:
                    close_execution_context(source)

    def test_zero_x_proper_factor_saturation_and_retained_identity(self):
        with allowance() as budget, NativePreparedStageOne() as owner:
            config = configuration(7, 13)
            source = source_context(config, budget)
            try:
                for n, point in (
                    (15, (0, 1)),
                    (15, (3, 1)),
                    (35, (2, 1)),
                    (1009, (2, 1)),
                ):
                    saved = initial(n, point, 2, 7, 13)
                    actual = owner.run(
                        copy.deepcopy(saved), budget, source, config
                    )
                    expected = python_finish(saved, budget, source, config)
                    self.assertEqual(actual, expected)
                    if actual["factor"]:
                        factor = actual["factor"]
                        self.assertTrue(1 < factor < n)
                        self.assertEqual(factor * (n // factor), n)
                before = budget.used
                with self.assertRaises(ValueError):
                    owner.run(
                        initial(35, (2, 5), 2, 7, 13), budget, source, config
                    )
                self.assertGreater(budget.used, before)
                self.assertIsNone(owner.packet.job)
                self.assertTrue(
                    owner.run(
                        initial(1009, (2, 1), 2, 7, 13), budget, source, config
                    )
                )
            finally:
                close_execution_context(source)

    def test_cancellation_charges_restart_stale_capability_and_pointer_refusal(
        self,
    ):
        owner = NativePreparedStageOne()
        budget = allowance(cancelled=lambda: owner.packet.calls > 0)
        config = configuration(127, 257)
        source = source_context(config, budget)
        saved = initial(10**80 - 11, (2, 1), 2, 127, 257)
        try:
            with self.assertRaises(BudgetExhaustedError):
                owner.run(copy.deepcopy(saved), budget, source, config)
            self.assertGreater(budget.used, 0)
            self.assertIsNone(owner.packet.job)
            with allowance() as restored:
                restored.restore_charges(
                    work=budget.used,
                    wall=budget.wall_used,
                    cpu=budget.cpu_used,
                )
                with patch.dict(
                    owner.packet.manifest, curve_family_prepared_abi=0
                ):
                    with self.assertRaisesRegex(
                        ValueError, "capability refused"
                    ):
                        owner.run(
                            copy.deepcopy(saved), restored, source, config
                        )
                actual = owner.run(
                    copy.deepcopy(saved), restored, source, config
                )
                expected = python_finish(
                    copy.deepcopy(saved), restored, source, config
                )
                self.assertEqual(actual, expected)
                self.assertGreater(restored.used, budget.used)
            with self.assertRaisesRegex(TypeError, "checkpoint canonical"):
                pickle.dumps(owner)
        finally:
            owner.close()
            budget.close()
            close_execution_context(source)
        owner.close()
        with allowance() as budget:
            with self.assertRaises(RuntimeError):
                owner.run(saved, budget, source, config)


if __name__ == "__main__":
    unittest.main()
