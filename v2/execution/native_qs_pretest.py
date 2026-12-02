"""Apply a relative ECM cap only with an admitted native SIQS fallback."""

from dataclasses import replace

from ..qs.auto import (
    admit,
    direct_siqs_70_child,
    late_reference_short_descendant,
    native_input,
    off_anchor_siqs_child,
    short_siqs_child,
    wide_short_descendant,
)
from .allocation import (
    IMMEDIATE_SHORT_DESCENDANT_WIDTHS,
    LATE_CHILD_FALLBACK_MODES,
    LATE_CHILD_REFERENCE_ECM_SHORT_MODES,
    LATE_FALLBACK_CHILD_WIDTHS,
    NATIVE_CHILD_PRETEST_MODES,
    OFF_ANCHOR_PRETEST_MODES,
    ROOT_AND_CHILD_PRETEST_MODES,
    ROOT_WITH_SIZED_CHILD_PRETEST_MODES,
    SHORT_DESCENDANT_PRETEST_MODES,
    SIZED_CHILD_PRETEST,
    WIDE_100_DESCENDANT_FOLLOWUP_SHORT,
    PretestBudget,
    sized_root_child_work,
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
        mode = self.policy.mode
        options = {}
        if mode in OFF_ANCHOR_PRETEST_MODES:
            if self.original is not None and off_anchor_siqs_child(
                n, self.original, mode
            ):
                if direct_siqs_70_child(n, self.original, mode) or (
                    mode in LATE_CHILD_FALLBACK_MODES
                    and len(str(n)) in LATE_FALLBACK_CHILD_WIDTHS
                ):
                    # Preserve the full ECM schedule and probe the image
                    # only after the child hands off to SIQS.
                    return budget, None
                options.update(off_anchor_child=True, off_anchor_mode=mode)
            elif mode not in ROOT_AND_CHILD_PRETEST_MODES:
                return budget, None
            elif not native_input(n):
                return budget, "unsupported-input"
        elif mode in NATIVE_CHILD_PRETEST_MODES:
            if self.original is None or not short_siqs_child(
                n, self.original, mode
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
        sized_work = (
            sized_root_child_work(n, self.original)
            if mode in ROOT_WITH_SIZED_CHILD_PRETEST_MODES
            else None
        )
        if sized_work is not None:
            policy = replace(
                policy,
                pretest_work=sized_work,
                pretest_seconds=None,
                pretest_cpu_seconds=None,
            )
        elif (
            (mode == SIZED_CHILD_PRETEST and selection.digits == 53)
            or (
                mode in ROOT_AND_CHILD_PRETEST_MODES
                and options.get("off_anchor_child")
            )
            or (
                mode in SHORT_DESCENDANT_PRETEST_MODES
                and selection.digits in IMMEDIATE_SHORT_DESCENDANT_WIDTHS
            )
            or (
                mode in LATE_CHILD_REFERENCE_ECM_SHORT_MODES
                and late_reference_short_descendant(n, self.original)
            )
            or (
                mode == WIDE_100_DESCENDANT_FOLLOWUP_SHORT
                and wide_short_descendant(n, self.original)
            )
        ):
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
