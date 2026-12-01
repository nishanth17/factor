"""Fixed paired ECM on a measured direct SIQS handoff."""

from dataclasses import replace

from ...execution.allocation import PretestBudget

VERSION = "reference-native-direct-siqs-ecm-v1"


def matches(n, original, multiplicity, config):
    """Recognize the measured children using only portfolio state."""
    return (
        multiplicity == 1
        and config.backend == "python-int"
        and 10**79 <= abs(original) < 10**80
        and 10**77 <= n < 10**79
        and n & 1
    )


def is_checkpoint(checkpoint):
    return (
        isinstance(checkpoint, dict) and checkpoint.get("version") == VERSION
    )


def run(n, *, config, budget, seed, lineage, checkpoint):
    """Search with the fixed starts while protecting the relation allowance."""
    from .executor import ReferenceECMExecutor
    from .late_child import TIERS

    class DirectSIQSExecutor(ReferenceECMExecutor):
        @property
        def _version(self):
            return VERSION

    executor = DirectSIQSExecutor(
        seed=seed,
        workers=8,
        stage_one="prac-arm64",
        paired_tiers=((10_000, 554_000, 630),),
        reuse_checked_image=True,
    )
    # The curve quotas bound this separate search. Retain the caller's
    # fallback time and CPU reserves against the same root ledger.
    policy = replace(
        config.allocation,
        mode="campaign",
        pretest_work=None,
        pretest_seconds=None,
        pretest_cpu_seconds=None,
    )
    outcome = executor.run(
        n,
        config=replace(config, ecm_kernel="python", ecm_tiers=TIERS),
        budget=PretestBudget(budget, policy, fallback=True),
        lineage=lineage,
        checkpoint=checkpoint,
    )
    outcome.stats["ecm_execution"].update(
        requested=config.ecm_kernel,
        reason=config.allocation.mode,
        mathematical_stream="manifest",
        boundary="direct-siqs",
    )
    return outcome
