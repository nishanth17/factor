"""Native admission, Python fallback and portable one-shot trial receipts."""

import json
import subprocess
import sys
import unittest
from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import Mock, patch

from v2.execution.budget import Budget, BudgetExhaustedError
from v2.portfolio import PortfolioConfig, factorize_bounded
from v2.qs.auto import admit, native_input, run
from v2.qs.defaults import default_siqs_config
from v2.qs.native_siqs import NativeSIQSResult
from v2.qs.native_siqs.recipes import select_recipe

N = 3 * (4 * 10**58 + 7)


def configuration():
    return PortfolioConfig(
        trial_bound=2,
        rho_attempts=0,
        pm1_attempts=0,
        ecm_tiers=(),
        ecm_kernel="python",
        siqs=default_siqs_config(N),
    )


def execute(owner, selected, budget, receipt):
    receipt.update(
        backend="native-siqs-scalar",
        status="factored",
        recipe="60",
        seed=selected.config.seed,
        threads=10,
        library_sha256="a" * 64,
    )
    return NativeSIQSResult(
        "factored", (3, N // 3), ("proven-prime", "unresolved"), {}
    )


class AutomaticQSTests(unittest.TestCase):
    def test_input_scope(self):
        for digits in (60, 70, 80, 90):
            self.assertTrue(native_input(10 ** (digits - 1) + 1))
        for n in (1, -N, N + 1, 10**60 + 1, True):
            self.assertFalse(native_input(n))

    def test_cheap_exit_imports_no_native_or_python_collector(self):
        program = (
            "import sys\n"
            "from v2.portfolio import factorize_bounded\n"
            "assert factorize_bounded(17).result.complete\n"
            "assert 'v2.qs.native_siqs' not in sys.modules\n"
            "assert 'v2.qs.sieve_collector' not in sys.modules\n"
        )
        subprocess.run(
            [sys.executable, "-B", "-c", program], check=True, timeout=10
        )

    def test_default_configuration_reaches_native_regimes(self):
        for digits in (60, 70, 80, 90):
            n = 10 ** (digits - 1) + 1
            config = PortfolioConfig().for_input(n)
            self.assertEqual(config.siqs, default_siqs_config(n))

    def test_ineligible_admission_does_not_probe_builds(self):
        config = default_siqs_config(N)
        with (
            Budget(rss_bytes=None) as budget,
            patch("v2.qs.native_siqs.NativeSIQS.load") as load,
        ):
            self.assertEqual(
                admit(17, config, budget, seed=7)[1], "unsupported-input"
            )
            custom = replace(config, family_count=config.family_count + 1)
            self.assertEqual(
                admit(N, custom, budget, seed=7)[1], "custom-configuration"
            )
            load.assert_not_called()
        with Budget(rss_bytes=None, cancelled=lambda: False) as budget:
            self.assertEqual(
                admit(N, config, budget, seed=7)[1], "custom-budget"
            )

    def test_missing_stale_dependency_and_binding_fall_back(self):
        for error in (
            RuntimeError("missing"),
            ValueError("stale"),
            OSError("GMP"),
            ImportError("binding"),
        ):
            with self.subTest(error=error), Budget(rss_bytes=None) as budget:
                with patch(
                    "v2.qs.native_siqs.NativeSIQS.load", side_effect=error
                ):
                    admitted, reason = admit(
                        N, default_siqs_config(N), budget, seed=7
                    )
                self.assertIsNone(admitted)
                self.assertIn(str(error), reason)

    def test_unselected_loaded_build_is_closed(self):
        owner = Mock(manifest={})
        with (
            Budget(rss_bytes=None) as budget,
            patch("v2.qs.native_siqs.NativeSIQS.load", return_value=owner),
        ):
            self.assertIsNone(
                admit(N, default_siqs_config(N), budget, seed=7)[0]
            )
        owner.close.assert_called_once()
        owner.prepare.assert_not_called()

    def test_optional_absence_is_rechecked_next_call(self):
        with (
            Budget(rss_bytes=None) as budget,
            patch(
                "v2.qs.native_siqs.NativeSIQS.load",
                side_effect=OSError("absent"),
            ) as load,
        ):
            for _ in range(2):
                admit(N, default_siqs_config(N), budget, seed=7)
            self.assertEqual(load.call_count, 2)

    def test_automatic_trial_splits_without_python_job_or_pool(self):
        selected = select_recipe(N, seed=7)
        with (
            patch(
                "v2.qs.auto.admit", return_value=((object(), selected), None)
            ),
            patch("v2.qs.auto.run", side_effect=execute),
            patch(
                "v2.portfolio.SIQSJob",
                side_effect=AssertionError("Python job"),
            ),
            patch(
                "v2.qs.parallel.CollectionPool",
                side_effect=AssertionError("Python pool"),
            ),
        ):
            result = factorize_bounded(
                N,
                config=configuration(),
                ecm_executor=None,
                stop_after_split=True,
                budget=Budget(seconds=10, rss_bytes=None),
            )
        self.assertEqual(result.reason, "factor_found")
        self.assertEqual(result.result.reconstruct(), N)
        self.assertEqual(result.qs_execution["backend"], "native-siqs-scalar")
        self.assertEqual(result.checkpoint["payload"]["version"], 15)

    def test_native_stop_retains_charges_and_resumes_only_python(self):
        def stop(owner, selected, budget, receipt):
            budget.used += 12345
            receipt.update(backend="native-siqs-scalar", status="cancelled")
            raise BudgetExhaustedError("cancelled")

        with (
            patch(
                "v2.qs.auto.admit",
                return_value=((object(), select_recipe(N)), None),
            ),
            patch("v2.qs.auto.run", side_effect=stop),
        ):
            stopped = factorize_bounded(
                N,
                config=configuration(),
                ecm_executor=None,
                budget=Budget(seconds=10, rss_bytes=None),
            )
        current = stopped.checkpoint["payload"]["state"]["current"]
        self.assertNotIn("siqs_checkpoint", current)
        self.assertTrue(stopped.qs_execution["collection_discarded"])
        self.assertGreaterEqual(stopped.work_used, 12345)
        with patch(
            "v2.qs.auto.admit", side_effect=AssertionError("native resume")
        ):
            resumed = factorize_bounded(
                N,
                config=configuration(),
                ecm_executor=None,
                checkpoint=json.loads(json.dumps(stopped.checkpoint)),
                budget=Budget(seconds=0, rss_bytes=None),
            )
        self.assertEqual(resumed.result.reconstruct(), N)
        self.assertEqual(resumed.work_used, stopped.work_used)
        self.assertGreaterEqual(resumed.wall_seconds, stopped.wall_seconds)

    def test_native_fault_propagates_without_python_retry(self):
        with (
            patch(
                "v2.qs.auto.admit",
                return_value=((object(), select_recipe(N)), None),
            ),
            patch(
                "v2.qs.auto.run",
                side_effect=RuntimeError("arithmetic failure"),
            ),
            patch(
                "v2.portfolio.SIQSJob",
                side_effect=AssertionError("Python retry"),
            ),
        ):
            with self.assertRaisesRegex(RuntimeError, "arithmetic failure"):
                factorize_bounded(
                    N,
                    config=configuration(),
                    ecm_executor=None,
                    budget=Budget(seconds=10, rss_bytes=None),
                )

    def check_python_route(self, **options):
        def python_job(n, *, seed, config, budget, **kwargs):
            return SimpleNamespace(
                n=n,
                seed=seed,
                budget=budget,
                finished_reason="run_limit",
                run=lambda **kw: SimpleNamespace(
                    divisor=3, reason="factor", stats={}
                ),
            )

        with (
            patch("v2.portfolio.SIQSJob", side_effect=python_job),
            patch(
                "v2.qs.current_parallel.CurrentParallelSIQSJob",
                side_effect=python_job,
            ),
        ):
            return factorize_bounded(
                N,
                config=configuration(),
                ecm_executor=None,
                budget=Budget(seconds=10, rss_bytes=None),
                stop_after_split=True,
                **options,
            )

    def test_explicit_python_and_serial_skip_native_admission(self):
        for options in ({"qs_kernel": "python"}, {"qs_workers": None}):
            with patch(
                "v2.qs.auto.admit", side_effect=AssertionError("native")
            ):
                result = self.check_python_route(**options)
            self.assertEqual(result.result.reconstruct(), N)
            self.assertEqual(result.qs_execution["backend"], "python")

    def test_optional_absence_executes_python_and_reports_reason(self):
        with patch("v2.qs.auto.admit", return_value=(None, "test-missing")):
            result = self.check_python_route()
        self.assertEqual(result.reason, "factor_found")
        self.assertEqual(result.qs_execution["reason"], "test-missing")
        self.assertNotEqual(result.checkpoint["payload"]["version"], 15)

    def test_legacy_python_checkpoint_never_switches_to_native(self):
        saved = factorize_bounded(
            N,
            config=configuration(),
            ecm_executor=None,
            budget=Budget(seconds=0, rss_bytes=None),
            qs_kernel="python",
        )
        with patch("v2.qs.auto.admit", side_effect=AssertionError("native")):
            resumed = factorize_bounded(
                N,
                config=configuration(),
                ecm_executor=None,
                checkpoint=saved.checkpoint,
                budget=Budget(seconds=0, rss_bytes=None),
            )
        self.assertEqual(resumed.result.reconstruct(), N)

    def test_invalid_kernel_rejected(self):
        with self.assertRaisesRegex(ValueError, "QS kernel"):
            factorize_bounded(17, qs_kernel="unknown")

    def test_native_runner_charges_positions_and_closes_on_stop(self):
        owner = Mock(
            manifest={"neon": False, "library_sha256": "b" * 64},
            context=object(),
            ffi=SimpleNamespace(NULL=None),
        )
        owner.run.side_effect = BudgetExhaustedError("cancelled")
        owner.snapshot.return_value = {"positions": 117, "polynomials": 2}
        receipt = {}
        with Budget(rss_bytes=None) as budget:
            with self.assertRaises(BudgetExhaustedError):
                run(owner, select_recipe(N), budget, receipt)
            self.assertEqual(budget.used, 117)
        owner.close.assert_called_once()
        self.assertTrue(receipt["collection_discarded"])

    def test_native_setup_fault_is_not_optional_absence(self):
        owner = Mock(
            manifest={"neon": False, "library_sha256": "b" * 64},
            context=None,
            ffi=SimpleNamespace(NULL=None),
        )
        owner.prepare.side_effect = RuntimeError("setup failure")
        with Budget(rss_bytes=None) as budget:
            with self.assertRaisesRegex(RuntimeError, "setup failure"):
                run(owner, select_recipe(N), budget, {})
        owner.close.assert_called_once()


if __name__ == "__main__":
    unittest.main()
