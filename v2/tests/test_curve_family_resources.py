"""CURVE_FAMILY integration with the production H3 root resource owner."""

import os
import unittest
from dataclasses import asdict
from math import prod

from v2.ecm.curve_ablations import AblationConfig
from v2.ecm.curve_chain_search import ChainConfig
from v2.ecm.curve_optimized_search import OptimizedConfig
from v2.ecm.curve_schedule_search import ScheduledConfig
from v2.ecm.curve_search import CurveSearch, SearchConfig
from v2.execution.budget import Budget
from v2.execution.resources import (
    RESOURCE_VERSION,
    ProcessSample,
    RemovedResourceLimitError,
    UnsupportedResourceVersionError,
)


class F2ResourceTests(unittest.TestCase):
    def test_retired_workspace_limit_is_rejected_by_every_config(self):
        for factory in (
            SearchConfig,
            AblationConfig,
            ScheduledConfig,
            OptimizedConfig,
            ChainConfig,
        ):
            self.assertNotIn("memory_bytes", asdict(factory()))
            with self.assertRaises(RemovedResourceLimitError):
                factory(memory_bytes=48 * 1024**2)

    def test_unlimited_root_and_diagnostic_work(self):
        owner = Budget(rss_bytes=None, used=10**15)
        search = CurveSearch(
            1009 * 1013, 7, SearchConfig(b1=2, b2=2, attempts=1), owner
        )
        result = search.run()
        self.assertEqual(result["attempts"], 1)
        self.assertGreater(result["work"], 10**15)
        self.assertEqual(prod(result["parts"]), 1009 * 1013)
        self.assertIsNone(result["resource_stop"])
        owner.close()

    def test_checkpoint_uses_root_limits_and_rejects_legacy_schema(self):
        owner = Budget(seconds=5, cpu_seconds=5, rss_bytes=None)
        search = CurveSearch(
            1009 * 1013,
            7,
            SearchConfig(b1=2, b2=2, attempts=2, stop_on_factor=False),
            owner,
        )
        search.run(max_attempts=1)
        snapshot = search.checkpoint()
        self.assertEqual(snapshot["resource_version"], RESOURCE_VERSION)
        self.assertNotIn("work_limit", snapshot["budget"])
        restored = CurveSearch.from_checkpoint(snapshot)
        self.assertEqual(restored.budget.used, owner.used)
        self.assertEqual(
            restored.budget.prior_wall, snapshot["budget"]["prior_wall"]
        )
        self.assertIsNone(restored.budget.rss_bytes)
        self.assertEqual(restored.run()["attempts"], 2)
        legacy = dict(snapshot)
        legacy.pop("resource_version")
        with self.assertRaises(UnsupportedResourceVersionError):
            CurveSearch.from_checkpoint(legacy)
        owner.close()
        restored.budget.close()

    def test_observed_rss_stop_keeps_root_evidence(self):
        class Provider:
            def sample(self, roots):
                return [ProcessSample(os.getpid(), 1, 1024, 0)]

        owner = Budget(rss_bytes=512, provider=Provider())
        search = CurveSearch(1009 * 1013, 7, SearchConfig(b1=2, b2=2), owner)
        result = search.run()
        self.assertEqual(result["reason"], "rss_limit")
        self.assertEqual(result["attempts"], 0)
        self.assertEqual(result["resource_stop"]["observed"], 1024)
        self.assertEqual(prod(result["parts"]), 1009 * 1013)
        owner.close()


if __name__ == "__main__":
    unittest.main()
