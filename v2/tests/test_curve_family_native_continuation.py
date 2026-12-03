"""Native imports into classical Montgomery/cubic continuation."""

import copy
import itertools
import pickle
import unittest
from unittest.mock import patch

from v2.ecm import core
from v2.ecm import curve_cubic_continuation as cubic
from v2.ecm import curve_jkl as jkl
from v2.ecm import curve_optimized_setup as setup
from v2.ecm import curve_quotients as quotient
from v2.ecm.curve_families import setup_suyama11
from v2.ecm.curve_native_continuation import NativeContinuation
from v2.ecm.curve_optimized_search import OptimizedConfig
from v2.ecm.native_packet import SOURCE
from v2.ecm.stage_two import StageTwoSchedule, advance_prepared_job
from v2.execution import stage_jobs
from v2.execution.budget import Budget, BudgetExhaustedError
from v2.execution.portfolio_config import (
    PortfolioConfig,
    _execution_context,
    close_execution_context,
)

BUILT = (SOURCE / "build/curve_family/libfactor_ecm.dylib").is_file()


def allowance():
    return Budget(seconds=10, cpu_seconds=10, rss_bytes=8 * 2**30)


def configuration(b1, b2):
    return PortfolioConfig(
        trial_bound=2,
        rho_attempts=0,
        pm1_attempts=0,
        siqs=None,
        ecm_tiers=((b1, b2, 1),),
        ecm_kernel="python",
        ecm_chain_mode="off",
        gcd_batch=4,
        segment_size=16,
    )


def source_context(config, budget):
    context, programs = _execution_context({}, config, budget)
    source = programs or context
    source.stage_two_schedule = StageTwoSchedule(config.segment_size, 1024**2)
    return source


def python_run(
    n, point, coefficient, beta, model, b1, b2, budget, source, config
):
    job = stage_jobs.new_job("ecm", n, 0, b1, b2)
    job.update(
        phase="stage_two_setup",
        value=list(point),
        a24=coefficient if model == "montgomery" else 0,
        cursor=stage_jobs.prime_cursor(b1 + 1, b2 + 1),
    )
    context = (
        cubic.CubicContext(source, coefficient, beta, budget)
        if model == "cubic"
        else source
    )
    advance = cubic.advance if model == "cubic" else advance_prepared_job
    while not job["done"]:
        advance(job, context, budget, config) if model == "cubic" else advance(
            job, budget, context, config
        )
    return job


def canonical(job):
    keys = (
        "phase",
        "factor",
        "done",
        "value",
        "a24",
        "product",
        "terms",
        "recovery",
        "cursor",
        "baby",
        "giant",
        "previous",
        "center",
        "distance",
    )
    return {key: copy.deepcopy(job[key]) for key in keys if key in job}


def actual_family_states(n, budget):
    package = setup_suyama11(n, 1, budget).package
    yield "suyama11", "montgomery", package.point, package.a24, 1
    options = OptimizedConfig(family="gkl4")
    stream = setup.AuxiliaryStream(n, 7, setup.GKL, options)
    with patch.object(stream, "parameter", return_value=1):
        outcome, d = setup.setup(n, 0, stream, options, budget)
    package_gkl = outcome.package
    yield "gkl4", "montgomery", package_gkl.point, package_gkl.a24, 1
    point, d = setup.edwards_point(package_gkl, d, budget, inverse_first=True)
    q, _, _ = quotient.quotient_package(package_gkl, point, d, budget)
    yield "quotient", "montgomery", q.point, q.a24, 1
    cd = quotient.setup_cd(n, 1, budget).package
    yield "cd", "montgomery", cd.point, cd.a24, 1
    for index in range(len(jkl.EDWARDS)):
        point, a, d = jkl.setup(n, index, "edwards", budget)
        image = jkl.montgomery(point, a, d, n, budget, index)
        yield (
            "jkl_edwards" + str(index),
            "montgomery",
            image.point,
            image.a24,
            1,
        )
    point, _, _ = jkl.setup(n, 0, "hessian", budget)
    image = cubic.image(point, jkl.HESSIAN[0], n, budget)
    yield "jkl_hessian", "cubic", image.point, image.alpha, image.beta


@unittest.skipUnless(
    BUILT, "optional native CURVE_FAMILY feature is not built"
)
class NativeContinuationTests(unittest.TestCase):
    def test_actual_families_widths_and_retained_models_match_classical_python(
        self,
    ):
        with allowance() as budget, NativeContinuation(atomic=True) as owner:
            count = 0
            for b1, b2 in ((2, 13), (7, 53), (31, 127)):
                config = configuration(b1, b2)
                source = source_context(config, budget)
                try:
                    for n in (10**60 - 17, 10**80 - 11, 10**100 - 17, 1009):
                        for (
                            family,
                            model,
                            point,
                            coefficient,
                            beta,
                        ) in actual_family_states(n, budget):
                            expected = python_run(
                                n,
                                point,
                                coefficient,
                                beta,
                                model,
                                b1,
                                b2,
                                budget,
                                source,
                                config,
                            )
                            actual = owner.run(
                                n,
                                point,
                                coefficient,
                                b1,
                                b2,
                                budget,
                                source,
                                config,
                                beta=beta,
                                model=model,
                                family=family,
                            )
                            self.assertEqual(
                                canonical(actual),
                                canonical(expected),
                                (n, family, b1, b2),
                            )
                            self.assertNotIn("sigma", actual)
                            self.assertEqual(
                                actual["curve_family_source"].family, family
                            )
                            self.assertEqual(
                                owner.packet.statistics["setup_ops"], 0
                            )
                            self.assertEqual(
                                owner.packet.statistics["stage_one_ops"], 0
                            )
                            count += 1
                finally:
                    close_execution_context(source)
            self.assertEqual(count, 84)
            self.assertEqual(owner.native_entries, 84)

    def test_coarse_and_atomic_paths_proper_factors_and_term_replay(self):
        factors, saturated = set(), 0
        with allowance() as budget:
            for atomic, n, model in itertools.product(
                (False, True),
                (15, 35, 143, 323, 1009),
                ("montgomery", "cubic"),
            ):
                b1, b2 = 7, 53
                config = configuration(b1, b2)
                source = source_context(config, budget)
                point, coefficient, beta = (
                    ((2, 1), 2, 1) if model == "montgomery" else ((1, 1), 1, 2)
                )
                # beta*(alpha²-4beta) must be a unit at admission.
                if model == "cubic" and n == 35:
                    close_execution_context(source)
                    continue
                try:
                    expected = python_run(
                        n,
                        point,
                        coefficient,
                        beta,
                        model,
                        b1,
                        b2,
                        budget,
                        source,
                        config,
                    )
                    with NativeContinuation(atomic=atomic) as owner:
                        with patch.object(
                            core, "setup_curve", side_effect=AssertionError
                        ):
                            actual = owner.run(
                                n,
                                point,
                                coefficient,
                                b1,
                                b2,
                                budget,
                                source,
                                config,
                                beta=beta,
                                model=model,
                            )
                        self.assertEqual(
                            (actual["factor"], actual["phase"]),
                            (expected["factor"], expected["phase"]),
                        )
                        if actual["factor"] is not None:
                            factor = actual["factor"]
                            self.assertTrue(1 < factor < n)
                            self.assertEqual(factor * (n // factor), n)
                            factors.add(factor)
                        saturated += (
                            actual["phase"] == "term_replay"
                            and actual["factor"] is None
                        )
                finally:
                    close_execution_context(source)
        self.assertTrue(factors)
        self.assertGreater(saturated, 0)

    def test_refused_imports_keep_incurred_work_and_do_not_poison_reuse(self):
        with allowance() as budget, NativeContinuation() as owner:
            config = configuration(7, 53)
            source = source_context(config, budget)
            try:
                for point, coefficient, beta, model in (
                    ((5, 1), 2, 1, "montgomery"),
                    ((1, 1), 1, 0, "cubic"),
                    ((1, 1), 1, 2, "cubic"),
                ):
                    before = budget.used
                    with self.assertRaises(ValueError):
                        owner.run(
                            35,
                            point,
                            coefficient,
                            7,
                            53,
                            budget,
                            source,
                            config,
                            beta=beta,
                            model=model,
                        )
                    self.assertGreater(budget.used, before)
                    self.assertFalse(owner.packet.canonical_ready)
                result = owner.run(
                    1009, (2, 1), 2, 7, 53, budget, source, config
                )
                self.assertTrue(result["done"])
                with self.assertRaisesRegex(TypeError, "checkpoint canonical"):
                    pickle.dumps(owner)
            finally:
                close_execution_context(source)

    def test_interruption_settlement_stale_abi_and_charged_restart(self):
        owner = NativeContinuation(atomic=True)
        stopped = Budget(
            seconds=5,
            cpu_seconds=5,
            rss_bytes=8 * 2**30,
            cancelled=lambda: owner.packet.calls > 2,
        )
        config = configuration(31, 127)
        source = source_context(config, stopped)
        try:
            with self.assertRaises(BudgetExhaustedError):
                owner.run(1009, (2, 1), 2, 31, 127, stopped, source, config)
            self.assertGreater(stopped.used, 0)
            self.assertIsNone(owner.packet.job)
            with allowance() as restored:
                restored.restore_charges(
                    work=stopped.used,
                    wall=stopped.wall_used,
                    cpu=stopped.cpu_used,
                )
                with patch.dict(
                    owner.packet.manifest, curve_family_continuation_abi=0
                ):
                    with self.assertRaisesRegex(
                        ValueError, "capability refused"
                    ):
                        owner.run(
                            1009, (2, 1), 2, 31, 127, restored, source, config
                        )
                result = owner.run(
                    1009, (2, 1), 2, 31, 127, restored, source, config
                )
                self.assertTrue(result["done"])
                self.assertGreater(restored.used, stopped.used)
        finally:
            close_execution_context(source)
            stopped.close()
            owner.close()
        owner.close()
        with allowance() as budget:
            with self.assertRaises(RuntimeError):
                owner.run(1009, (2, 1), 2, 31, 127, budget, source, config)


if __name__ == "__main__":
    unittest.main()
