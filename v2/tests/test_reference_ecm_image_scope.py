"""Verify checked image ownership across sequential paired ECM tiers."""

import unittest
from unittest.mock import Mock, patch

from v2.ecm.reference_native import owner
from v2.ecm.reference_native.build import BUILD
from v2.ecm.reference_native.executor import ReferenceECMExecutor
from v2.execution.budget import Budget
from v2.portfolio import PortfolioConfig


class CheckedImageTests(unittest.TestCase):
    def test_sequential_borrowers_share_one_opening(self):
        ffi, library = Mock(), object()
        selection = (ffi, library, "checked-build")
        with patch.object(owner, "_build", return_value=selection) as build:
            with owner._CheckedImage() as image:
                build.assert_not_called()
                self.assertIs(image.borrow(arm64_prac=True), selection)
                with self.assertRaisesRegex(
                    RuntimeError, "closed or borrowed"
                ):
                    image.borrow(arm64_prac=True)
                with self.assertRaisesRegex(RuntimeError, "owner first"):
                    image.close()
                image.release()
                with self.assertRaisesRegex(ValueError, "options changed"):
                    image.borrow(arm64_prac=False)
                self.assertIs(image.borrow(arm64_prac=True), selection)
                image.release()
            image.close()

        build.assert_called_once_with(arm64_prac=True)
        ffi.dlclose.assert_called_once_with(library)
        with self.assertRaisesRegex(RuntimeError, "closed or borrowed"):
            image.borrow(arm64_prac=True)

    def test_failing_owner_releases_before_closing_the_scope(self):
        ffi, library = Mock(NULL=None), Mock()
        library.ref_plan_create.return_value = None
        events = Mock()
        events.attach_mock(library.ref_plan_destroy, "destroy_plan")
        events.attach_mock(ffi.dlclose, "close_image")
        with (
            patch.object(owner, "_build", return_value=(ffi, library, "pin")),
            owner._CheckedImage() as image,
            Budget(seconds=5) as budget,
        ):
            with self.assertRaisesRegex(MemoryError, "plan allocation failed"):
                owner.NativeECM(200, 7700, budget, _image=image)
            ffi.dlclose.assert_not_called()

        self.assertEqual(
            [entry[0] for entry in events.mock_calls],
            ["destroy_plan", "close_image"],
        )

    def test_reuse_is_explicit_and_requires_one_paired_image(self):
        with self.assertRaisesRegex(ValueError, "requires a boolean"):
            ReferenceECMExecutor(reuse_checked_image=1)
        for options in (
            {"paired_in_polynomial_image": True, "stage_one": "prac-arm64"},
            {"polynomial_tiers": ((2000, 81000, 210, 8, "rns"),)},
            {"curve_tiers": {(200, 7700): "suyama11-quotient"}},
        ):
            with (
                self.subTest(options=options),
                self.assertRaisesRegex(ValueError, "paired Suyama schedule"),
            ):
                ReferenceECMExecutor(reuse_checked_image=True, **options)


@unittest.skipUnless((BUILD / "manifest.json").is_file(), "native ECM build")
class NativeReferenceImageScopeTests(unittest.TestCase):
    def test_paired_tiers_preserve_receipts_with_one_checked_opening(self):
        n = (1 << 127) - 1
        config = PortfolioConfig(
            ecm_kernel="python", ecm_tiers=((200, 7700, 2), (2000, 81000, 2))
        )
        results = []
        for reuse, openings in ((False, 2), (True, 1)):
            executor = ReferenceECMExecutor(seed=17, reuse_checked_image=reuse)
            with (
                Budget(seconds=5, cpu_seconds=5) as budget,
                patch.object(owner, "_build", wraps=owner._build) as build,
            ):
                result = executor.run(n, config=config, budget=budget)
                results.append((result, budget.used))
                self.assertEqual(build.call_count, openings)

        self.assertEqual(results[0], results[1])
        result, used = results[0]
        self.assertIsNone(result.divisor)
        self.assertEqual(result.reason, "curves_exhausted")
        self.assertGreater(used, 0)

    def test_cancelled_search_resumes_with_an_independent_lifetime(self):
        n = (1 << 127) - 1
        config = PortfolioConfig(
            ecm_kernel="python", ecm_tiers=((200, 7700, 2), (2000, 81000, 2))
        )
        scoped = ReferenceECMExecutor(seed=17, reuse_checked_image=True)
        ordinary = ReferenceECMExecutor(seed=17)
        run = owner.NativeECM.run

        def cancel_during_work(native, n, sigmas, budget, **options):
            initial = budget.used
            budget.cancelled = lambda: budget.used > initial
            return run(native, n, sigmas, budget, **options)

        with (
            Budget(seconds=5, cpu_seconds=5) as budget,
            patch.object(owner.NativeECM, "run", cancel_during_work),
        ):
            stopped = scoped.run(n, config=config, budget=budget)
        self.assertEqual(stopped.reason, "cancelled")
        self.assertIsNotNone(stopped.checkpoint)

        with Budget(seconds=5, cpu_seconds=5) as budget:
            continued = ordinary.run(
                n, config=config, budget=budget, checkpoint=stopped.checkpoint
            )
        self.assertIsNone(continued.divisor)
        self.assertEqual(continued.reason, "curves_exhausted")
