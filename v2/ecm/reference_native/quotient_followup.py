"""Bounded post-hit search using the winning paired Suyama plan."""

from dataclasses import replace
from random import Random

from ...common.utils import _strong_probable_prime, valid_divisor
from ...execution.allocation import HandoffRequiredError
from ...execution.budget import BudgetExhaustedError
from ...execution.worker_contract import digest
from .executor import ReferenceECMExecutor

VERSION = "reference-native-portfolio-quotient-followup-v1"
BOUNDS = (2_000, 81_000)
MIN_QUOTIENT = 10**59
SHORT_QUOTIENT_MIN = 10**54
SHORT_QUOTIENT_BOUNDS = (10_000, 600_000)
SPLIT_VERSION = "reference-native-portfolio-quotient-split-followup-v1"
WINNING_VERSION = "reference-native-portfolio-quotient-winning-followup-v1"


def _composite_witness(quotient):
    """Return whether base two proves this odd quotient composite."""
    predecessor = quotient - 1
    shifts = (predecessor & -predecessor).bit_length() - 1
    return not _strong_probable_prime(
        quotient, 2, predecessor >> shifts, shifts
    )


def _starts(manifest, ordinal, winning):
    yield "winning", winning
    rng = Random(
        int(
            digest(
                [
                    "post-hit-independent-start-v1",
                    manifest.n,
                    manifest.seed,
                    manifest.lineage,
                    ordinal,
                    winning,
                ]
            ),
            16,
        )
    )
    independent = rng.randrange(6, 2**63)
    while independent == winning:
        independent = rng.randrange(6, 2**63)
    yield "independent", independent


def _probe(owner, quotient, sigma, budget):
    """Reset the modulus inside the existing team's immutable paired plan."""
    peak = owner.peak_workers
    discarded = owner.discarded_actions
    settled = owner._settled_prefix
    try:
        return owner.run(quotient, (sigma,), budget)
    finally:
        owner.peak_workers = max(peak, owner.peak_workers)
        owner.discarded_actions += discarded
        owner._settled_prefix = settled


class QuotientFollowupExecutor(ReferenceECMExecutor):
    """Keep a published 2K split while trying at most two extra starts."""

    @property
    def _version(self):
        return VERSION

    def _after_factor(self, owner, first, manifest, offset, budget, decision):
        quotient = first.cofactor
        if (
            (owner.b1, owner.b2) != BOUNDS
            or quotient < MIN_QUOTIENT
            or not _composite_witness(quotient)
        ):
            return first, None

        return self._try_quotient(
            owner, first, manifest, offset, budget, decision
        )

    @staticmethod
    def _followup_starts(manifest, ordinal, winning):
        return _starts(manifest, ordinal, winning)

    def _try_quotient(
        self,
        owner,
        first,
        manifest,
        offset,
        budget,
        decision,
        *,
        independent_only=False,
    ):
        quotient = first.cofactor
        ordinal = offset + first.completed
        winning = manifest.assignment(ordinal - 1)["sigma"]
        records = []
        decision["quotient_followup"] = dict(
            initial_divisor=first.factor, quotient=quotient, attempts=records
        )
        starts = self._followup_starts(manifest, ordinal, winning)
        if independent_only:
            # Skip the winning start while keeping the same seed derivation.
            next(starts)
        for source, sigma in starts:
            before = budget.used
            attempt = dict(source=source, sigma=sigma)
            records.append(attempt)
            try:
                result = _probe(owner, quotient, sigma, budget)
            except HandoffRequiredError as error:
                attempt["progress"] = str(error)
                return first, None
            except BudgetExhaustedError as error:
                attempt["progress"] = str(error)
                return first, str(error)
            finally:
                attempt["incurred_actions"] = budget.used - before

            attempt["progress"] = result.reason
            if result.checkpoint is not None:
                # The original split was already published. Preserve it
                # and abandon this optional curve at the outer checkpoint.
                return first, result.reason
            if result.factor is None:
                continue

            combined = first.factor * result.factor
            if not valid_divisor(combined, manifest.n):
                raise ArithmeticError("invalid combined ECM divisor")
            attempt.update(
                divisor=result.factor, factor_stage=result.factor_stage
            )
            return replace(
                first, factor=combined, cofactor=manifest.n // combined
            ), None
        return first, None


class WinningQuotientFollowupExecutor(QuotientFollowupExecutor):
    """Check the winning curve for a second factor in the 2K quotient."""

    @property
    def _version(self):
        return WINNING_VERSION

    @staticmethod
    def _followup_starts(manifest, ordinal, winning):
        # The first grouped GCD can settle before the same curve exposes
        # another factor. Continue on the smaller modulus using the same plan.
        yield "winning", winning


class SplitQuotientFollowupExecutor(QuotientFollowupExecutor):
    """Also try one independent start on a 55–59 digit 10K quotient."""

    @property
    def _version(self):
        return SPLIT_VERSION

    def _after_factor(self, owner, first, manifest, offset, budget, decision):
        if (owner.b1, owner.b2) != SHORT_QUOTIENT_BOUNDS:
            return super()._after_factor(
                owner, first, manifest, offset, budget, decision
            )

        quotient = first.cofactor
        if not (
            SHORT_QUOTIENT_MIN <= quotient < MIN_QUOTIENT
            and _composite_witness(quotient)
        ):
            return first, None
        return self._try_quotient(
            owner,
            first,
            manifest,
            offset,
            budget,
            decision,
            independent_only=True,
        )
