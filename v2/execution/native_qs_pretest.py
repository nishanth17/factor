"""Apply a relative ECM cap only with an admitted native SIQS fallback."""

from dataclasses import replace

from ..qs.auto import (
    admit,
    native_input,
    off_anchor_siqs_child,
    short_siqs_child,
)
from .allocation import (
    NATIVE_CHILD_PRETEST_MODES,
    OFF_ANCHOR_PRETEST_MODES,
    SIZED_CHILD_PRETEST,
    PretestBudget,
)


class NativeSIQSPretest:
    """Keep one admission decision for the current cofactor's ECM stage."""

    def __init__(self, policy, *, original=None):
        self.policy = policy
        self.original = original
        self.current = self.ledger = None

    def for_stage(self, stage, current, config, budget):
        if stage != "ecm":
            self.current = self.ledger = None
            return budget, None
        if current is self.current:
            return self.ledger, None

        self.current, self.ledger = current, budget
        if not any(quota for _, _, quota in config.ecm_tiers):
            return budget, None
        n = int(current["n"])
        options = {}
        if self.policy.mode in OFF_ANCHOR_PRETEST_MODES:
            if self.original is None or not off_anchor_siqs_child(
                n, self.original, self.policy.mode
            ):
                return budget, None
            options.update(
                off_anchor_child=True, off_anchor_mode=self.policy.mode
            )
        elif self.policy.mode in NATIVE_CHILD_PRETEST_MODES:
            if self.original is None or not short_siqs_child(
                n, self.original, self.policy.mode
            ):
                return budget, None
            options["short_child"] = True
        elif not native_input(n):
            return budget, "unsupported-input"

        work, wall, cpu = budget.used, budget.wall_used, budget.cpu_used
        # The seed affects only numerical setup. This probe borrows no
        # portfolio RNG draws and closes before any ECM or SIQS work begins.
        admitted, reason = admit(n, config.siqs, budget, seed=0, **options)
        if admitted is None:
            return budget, reason
        owner, selection = admitted
        owner.close()

        policy = self.policy
        if policy.mode == SIZED_CHILD_PRETEST and selection.digits == 53:
            # A zero wall ceiling hands off before preparing an ECM plan.
            policy = replace(policy, pretest_work=0, pretest_seconds=0)
        remaining = replace(
            policy,
            pretest_work=work + policy.pretest_work,
            pretest_seconds=None
            if policy.pretest_seconds is None
            else wall + policy.pretest_seconds,
            pretest_cpu_seconds=None
            if policy.pretest_cpu_seconds is None
            else cpu + policy.pretest_cpu_seconds,
        )
        self.ledger = PretestBudget(budget, remaining, fallback=True)
        return self.ledger, "native-siqs-ready"
