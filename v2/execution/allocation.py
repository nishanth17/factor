"""Explicit finite pretesting and protected relation-engine allowances."""

import math
from dataclasses import dataclass

from ..common import utils

ALLOCATION_VERSION = "cumulative-pretest/reserved-fallback-v1"
SHORT_CHILD_PRETEST = "native-siqs-short-child-pretest"
CHILD_61_PRETEST = "native-siqs-61-child-pretest"
OFF_ANCHOR_CHILD_PRETEST = "native-siqs-off-anchor-child-pretest"
SIZED_CHILD_PRETEST = "native-siqs-sized-child-pretest"
EXPANDED_CHILD_PRETEST = "native-siqs-expanded-child-pretest"
RANGED_CHILD_PRETEST = "native-siqs-ranged-child-pretest"
EXTENDED_RANGE_CHILD_PRETEST = "native-siqs-extended-range-child-pretest"
SHORT_DESCENDANT_PRETEST = "native-siqs-short-descendant-pretest"
LATE_CHILD_FALLBACK = "native-siqs-72-77-child-fallback"
LATE_CHILD_FALLBACK_10_WORKERS = "native-siqs-72-77-child-fallback-10-workers"
WIDE_100_DESCENDANT_PRETEST = (
    "native-siqs-72-77-child-fallback-10-workers-wide-100"
)
WIDE_100_DESCENDANT_FOLLOWUP = WIDE_100_DESCENDANT_PRETEST + "-followup"
WIDE_100_DESCENDANT_FOLLOWUP_SHORT = WIDE_100_DESCENDANT_FOLLOWUP + "-short"
WIDE_100_DESCENDANT_FOLLOWUP_MODES = (
    WIDE_100_DESCENDANT_FOLLOWUP,
    WIDE_100_DESCENDANT_FOLLOWUP_SHORT,
)
WIDE_100_DESCENDANT_MODES = (
    WIDE_100_DESCENDANT_PRETEST,
    *WIDE_100_DESCENDANT_FOLLOWUP_MODES,
)
LATE_CHILD_REFERENCE_ECM = "native-siqs-72-77-child-reference-ecm"
LATE_CHILD_REFERENCE_ECM_TAIL = "native-siqs-72-77-child-reference-ecm-tail"
LATE_CHILD_REFERENCE_ECM_SHORT = (
    "native-siqs-72-77-child-reference-ecm-with-short-fallback"
)
LATE_CHILD_REFERENCE_ECM_PADDED = (
    "native-siqs-72-77-child-reference-ecm-padded"
)
LATE_CHILD_REFERENCE_ECM_SUYAMA_32K = (
    "native-siqs-72-77-child-reference-ecm-suyama-32k"
)
LATE_CHILD_REFERENCE_ECM_CANONICAL = (
    "native-siqs-72-77-child-reference-ecm-canonical"
)
LATE_CHILD_REFERENCE_ECM_SHORT_32K = (
    "native-siqs-72-77-child-reference-ecm-short-32k"
)
LATE_CHILD_REFERENCE_ECM_CURSOR_32K = (
    "native-siqs-72-77-child-reference-ecm-short-32k-cursor"
)
LATE_CHILD_REFERENCE_ECM_VECTOR_32K = (
    "native-siqs-72-77-child-reference-ecm-vector-32k"
)
LATE_CHILD_REFERENCE_ECM_PACKED_600K_32K = (
    "native-siqs-72-77-child-reference-ecm-packed-600k-32k"
)
LATE_CHILD_REFERENCE_ECM_PREPARED_600K_32K = (
    "native-siqs-72-77-child-reference-ecm-prepared-600k-32k"
)
LATE_CHILD_REFERENCE_ECM_PREPARED_WINNING = (
    "native-siqs-72-77-child-reference-ecm-prepared-600k-32k-winning-followup"
)
LATE_CHILD_REFERENCE_ECM_PREPARED_72_79 = (
    "native-siqs-72-79-child-reference-ecm-prepared-600k-32k"
)
DIRECT_SIQS_ECM_WIDE = LATE_CHILD_REFERENCE_ECM_PREPARED_72_79 + "-direct-600k"
DIRECT_SIQS_ECM_CUBIC = (
    LATE_CHILD_REFERENCE_ECM_PREPARED_72_79 + "-direct-cubic"
)
DIRECT_SIQS_ECM_WIDE_CUBIC = (
    LATE_CHILD_REFERENCE_ECM_PREPARED_72_79 + "-direct-600k-cubic"
)
DIRECT_SIQS_ECM_CUBIC_RNS33 = DIRECT_SIQS_ECM_CUBIC + "-rns33"
DIRECT_SIQS_ECM_CUBIC_RNS33_32_CURVES = (
    DIRECT_SIQS_ECM_CUBIC_RNS33 + "-32-curves"
)
DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN = (
    DIRECT_SIQS_ECM_CUBIC_RNS33 + "-32-curves-hessian"
)
DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24 = (
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN + "-24"
)
DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA = (
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24 + "-suyama-24"
)
DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA_SIQS70 = (
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA + "-with-70-digit-fallback"
)
DIRECT_SIQS_ECM_SUYAMA_SUFFIX_MODES = (
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA,
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA_SIQS70,
)
DIRECT_SIQS_ECM_MODES = (
    LATE_CHILD_REFERENCE_ECM_PREPARED_72_79,
    DIRECT_SIQS_ECM_WIDE,
    DIRECT_SIQS_ECM_CUBIC,
    DIRECT_SIQS_ECM_WIDE_CUBIC,
    DIRECT_SIQS_ECM_CUBIC_RNS33,
    DIRECT_SIQS_ECM_CUBIC_RNS33_32_CURVES,
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN,
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24,
    *DIRECT_SIQS_ECM_SUYAMA_SUFFIX_MODES,
)
LATE_CHILD_REFERENCE_ECM_PREPARED_MODES = (
    LATE_CHILD_REFERENCE_ECM_PREPARED_600K_32K,
    LATE_CHILD_REFERENCE_ECM_PREPARED_WINNING,
    *DIRECT_SIQS_ECM_MODES,
)
LATE_CHILD_REFERENCE_ECM_PACKED_PAIRED24 = (
    "native-siqs-72-77-child-reference-ecm-packed-600k-32k-paired24"
)
LATE_CHILD_REFERENCE_ECM_PACKED_FOLLOWUP = (
    "native-siqs-72-77-child-reference-ecm-packed-600k-32k-paired24-followup"
)
LATE_CHILD_REFERENCE_ECM_PACKED_SPLIT_FOLLOWUP = (
    "native-siqs-72-77-child-reference-ecm-packed-600k-32k-"
    "paired24-followup-parts"
)
LATE_CHILD_REFERENCE_ECM_PAIRED24_MODES = (
    LATE_CHILD_REFERENCE_ECM_PACKED_PAIRED24,
    LATE_CHILD_REFERENCE_ECM_PACKED_FOLLOWUP,
    LATE_CHILD_REFERENCE_ECM_PACKED_SPLIT_FOLLOWUP,
)
LATE_CHILD_REFERENCE_ECM_PACKED_MODES = (
    LATE_CHILD_REFERENCE_ECM_PACKED_600K_32K,
    *LATE_CHILD_REFERENCE_ECM_PREPARED_MODES,
    *LATE_CHILD_REFERENCE_ECM_PAIRED24_MODES,
)
LATE_CHILD_REFERENCE_ECM_CANONICAL_MODES = (
    LATE_CHILD_REFERENCE_ECM_CANONICAL,
    LATE_CHILD_REFERENCE_ECM_SHORT_32K,
    LATE_CHILD_REFERENCE_ECM_CURSOR_32K,
    LATE_CHILD_REFERENCE_ECM_VECTOR_32K,
    *LATE_CHILD_REFERENCE_ECM_PACKED_MODES,
)
LATE_CHILD_REFERENCE_ECM_32K_MODES = (
    LATE_CHILD_REFERENCE_ECM_SUYAMA_32K,
    *LATE_CHILD_REFERENCE_ECM_CANONICAL_MODES,
)
LATE_CHILD_REFERENCE_ECM_SHORT_MODES = (
    LATE_CHILD_REFERENCE_ECM_SHORT,
    LATE_CHILD_REFERENCE_ECM_PADDED,
    *LATE_CHILD_REFERENCE_ECM_32K_MODES,
)
LATE_CHILD_REFERENCE_ECM_MODES = (
    LATE_CHILD_REFERENCE_ECM,
    LATE_CHILD_REFERENCE_ECM_TAIL,
    *LATE_CHILD_REFERENCE_ECM_SHORT_MODES,
)
LATE_CHILD_FALLBACK_MODES = (
    LATE_CHILD_FALLBACK,
    LATE_CHILD_FALLBACK_10_WORKERS,
    *WIDE_100_DESCENDANT_MODES,
    *LATE_CHILD_REFERENCE_ECM_MODES,
)
ROOT_WITH_SMALL_CHILD_PRETEST = "native-siqs-root-and-small-child-pretest"
ROOT_WITH_SIZED_CHILD_PRETEST = "native-siqs-root-and-sized-child-pretest"
ROOT_WITH_SIZED_AND_SHORT_CHILD_PRETEST = (
    "native-siqs-root-and-sized-child-with-short-fallback"
)
ROOT_WITH_SIZED_AND_EXTENDED_SHORT_CHILD_PRETEST = (
    "native-siqs-root-and-sized-child-with-extended-short-fallback"
)
SIZED_CHILD_SHORT_FALLBACK_MODES = (
    ROOT_WITH_SIZED_AND_SHORT_CHILD_PRETEST,
    ROOT_WITH_SIZED_AND_EXTENDED_SHORT_CHILD_PRETEST,
)
EXTENDED_SHORT_CHILD_MODES = (
    ROOT_WITH_SIZED_AND_EXTENDED_SHORT_CHILD_PRETEST,
    *LATE_CHILD_REFERENCE_ECM_SHORT_MODES,
)
ROOT_WITH_SIZED_CHILD_PRETEST_MODES = (
    ROOT_WITH_SIZED_CHILD_PRETEST,
    *SIZED_CHILD_SHORT_FALLBACK_MODES,
)
ROOT_AND_CHILD_PRETEST_MODES = (
    ROOT_WITH_SMALL_CHILD_PRETEST,
    *ROOT_WITH_SIZED_CHILD_PRETEST_MODES,
)
SHORT_DESCENDANT_PRETEST_MODES = (
    SHORT_DESCENDANT_PRETEST,
    *LATE_CHILD_FALLBACK_MODES,
)
EXTENDED_RANGE_CHILD_PRETEST_MODES = (
    EXTENDED_RANGE_CHILD_PRETEST,
    *SHORT_DESCENDANT_PRETEST_MODES,
)
LATE_FALLBACK_CHILD_WIDTHS = range(72, 78)
IMMEDIATE_SHORT_DESCENDANT_WIDTHS = (41, 46, 47, 48)
OFF_ANCHOR_PRETEST_MODES = (
    OFF_ANCHOR_CHILD_PRETEST,
    SIZED_CHILD_PRETEST,
    EXPANDED_CHILD_PRETEST,
    RANGED_CHILD_PRETEST,
    *EXTENDED_RANGE_CHILD_PRETEST_MODES,
    *ROOT_AND_CHILD_PRETEST_MODES,
)
NATIVE_CHILD_PRETEST_MODES = (SHORT_CHILD_PRETEST, CHILD_61_PRETEST)
NATIVE_ROOT_PRETEST_MODES = (
    "native-siqs-pretest",
    *ROOT_AND_CHILD_PRETEST_MODES,
)


def sized_root_child_work(n, original):
    """Return the measured reference ECM ceiling for a 70-digit descendant."""
    if (
        original is not None
        and 10**69 <= abs(original) < 10**70
        and 10**63 <= n < 10**69
        and n & 1
    ):
        return 48_000 if n < 10**65 else 118_000
    return None


@dataclass(frozen=True)
class ECMAllocation:
    """Bound optional searches against the original cumulative ledger.

    None retains the legacy portfolio policy. Global ceilings include prior
    work and setup. Native-scoped ceilings start at each admitted cofactor,
    while all work uses the original root budget. Campaigns run the caller's
    finite tiers, subject to the same optional fallback reserves.
    """

    mode: str
    pretest_work: int | None = None
    pretest_seconds: float | None = None
    pretest_cpu_seconds: float | None = None
    fallback_work: int = 0
    fallback_seconds: float = 0.0
    fallback_cpu_seconds: float = 0.0

    def __post_init__(self):
        if self.mode not in (
            "pretest",
            "campaign",
            "native-siqs-pretest",
            *NATIVE_CHILD_PRETEST_MODES,
            *OFF_ANCHOR_PRETEST_MODES,
        ):
            raise ValueError("invalid ECM allocation mode")
        utils.require_integer(self.fallback_work, "fallback_work", 0)
        if self.mode != "campaign":
            utils.require_integer(self.pretest_work, "pretest_work", 0)
        elif any(
            value is not None
            for value in (
                self.pretest_work,
                self.pretest_seconds,
                self.pretest_cpu_seconds,
            )
        ):
            raise ValueError(
                "campaigns use finite tiers, not pretest ceilings"
            )

        for name in (
            "pretest_seconds",
            "pretest_cpu_seconds",
            "fallback_seconds",
            "fallback_cpu_seconds",
        ):
            value = getattr(self, name)
            if value is None and name.startswith("pretest"):
                continue
            if (
                isinstance(value, bool)
                or not isinstance(value, (int, float))
                or not math.isfinite(value)
                or value < 0
            ):
                raise ValueError(f"{name} must be finite and nonnegative")


class HandoffRequiredError(Exception):
    """An optional action would consume the selected engine's allowance."""


class PretestBudget:
    """Refuse before mutation while delegating every charge to one Budget."""

    def __init__(self, budget, policy, *, fallback):
        self.budget = budget
        self.policy = policy
        self.fallback = fallback
        self.needs_wall = policy.pretest_seconds is not None
        self.needs_cpu = policy.pretest_cpu_seconds is not None

    def __getattr__(self, name):
        return getattr(self.budget, name)

    def consume(self, amount=1):
        self.budget._consume_reserved(amount, self)

    def check(self, amount, wall, cpu):
        """Refuse optional work against the base ledger's sampled clocks."""
        policy = self.policy
        if (
            policy.pretest_work is not None
            and amount > policy.pretest_work - self.budget.used
        ):
            raise HandoffRequiredError("pretest_work")
        if (
            policy.pretest_seconds is not None
            and wall >= policy.pretest_seconds
        ):
            raise HandoffRequiredError("pretest_wall")
        if (
            policy.pretest_cpu_seconds is not None
            and cpu >= policy.pretest_cpu_seconds
        ):
            raise HandoffRequiredError("pretest_cpu")

        if self.fallback:
            if (
                self.budget.seconds is not None
                and self.budget.seconds - wall <= policy.fallback_seconds
            ):
                raise HandoffRequiredError("reserved_wall")
            if (
                self.budget.cpu_seconds is not None
                and self.budget.cpu_seconds - cpu
                <= policy.fallback_cpu_seconds
            ):
                raise HandoffRequiredError("reserved_cpu")


def fallback_refusal(budget, policy):
    """Check a first admission; resumed collection retains its admission."""
    budget.consume(0)
    return None
