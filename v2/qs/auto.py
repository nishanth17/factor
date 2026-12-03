"""Lazy native SIQS admission, with an exact Python fallback before setup."""

from ..execution.allocation import (
    CHILD_61_PRETEST,
    DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA_SIQS70,
    EXPANDED_CHILD_PRETEST,
    EXTENDED_RANGE_CHILD_PRETEST_MODES,
    EXTENDED_SHORT_CHILD_MODES,
    IMMEDIATE_SHORT_DESCENDANT_WIDTHS,
    LATE_CHILD_FALLBACK,
    LATE_CHILD_FALLBACK_MODES,
    LATE_CHILD_REFERENCE_ECM,
    LATE_CHILD_REFERENCE_ECM_SHORT_MODES,
    LATE_FALLBACK_CHILD_WIDTHS,
    OFF_ANCHOR_CHILD_PRETEST,
    RANGED_CHILD_PRETEST,
    ROOT_AND_CHILD_PRETEST_MODES,
    ROOT_WITH_SIZED_CHILD_PRETEST_MODES,
    SHORT_CHILD_PRETEST,
    SHORT_DESCENDANT_PRETEST_MODES,
    SIZED_CHILD_SHORT_FALLBACK_MODES,
    WIDE_100_DESCENDANT_FOLLOWUP,
    WIDE_100_DESCENDANT_FOLLOWUP_SHORT,
    sized_root_child_work,
)

# The experimental scope is based on the current cofactor's size. The
# configured worker counts and finite limits match the direct feasibility run.
_OFF_ANCHOR_RECIPES = {53: ("short", 4), 78: ("larger", 10)}
_EXPANDED_CHILD_RECIPES = _OFF_ANCHOR_RECIPES | {
    54: ("short", 4),
    79: ("larger", 10),
}


_EXTENDED_RANGE_CHILD_RECIPES = {42: ("short", 4), 71: ("larger", 4)}
_WIDE_SHORT_LIMIT = 10**45


def native_input(n):
    """Recognize selected regimes without imports or build probes."""
    return (
        type(n) is int and n > 2 and n & 1 and len(str(n)) in (60, 70, 80, 90)
    )


def _short_siqs_input(n):
    return type(n) is int and n & 1 and 10**45 <= n < 10**49


def _siqs_61_input(n):
    return type(n) is int and n & 1 and 10**60 <= n < 10**61


def _extended_short_siqs_input(n, *, upper=10**44):
    # The short image starts at 120 bits, partway through 36 digits.
    return type(n) is int and n & 1 and 2**119 <= n < upper


def wide_short_descendant(n, original):
    """Recognize the added short route on a child of a 100-digit root."""
    return (
        original is not None
        and 10**99 <= abs(original) < 10**100
        and _extended_short_siqs_input(n, upper=_WIDE_SHORT_LIMIT)
        and n < abs(original)
    )


def late_reference_short_descendant(n, original):
    """Scope the added short handoff to proper children of 80-digit inputs."""
    return (
        original is not None
        and 10**79 <= abs(original) < 10**80
        and _extended_short_siqs_input(n)
    )


def short_siqs_child(n, original, mode=SHORT_CHILD_PRETEST):
    """Recognize the experimental short-child scope before importing SIQS."""
    if mode == CHILD_61_PRETEST:
        return _siqs_61_input(n) and n < abs(original)
    return (
        mode == SHORT_CHILD_PRETEST
        and _short_siqs_input(n)
        and n < abs(original)
    )


def _off_anchor_recipe(n, mode):
    if type(n) is not int or n <= 2 or not n & 1:
        return None
    if (
        mode == WIDE_100_DESCENDANT_FOLLOWUP_SHORT
        and _extended_short_siqs_input(n, upper=_WIDE_SHORT_LIMIT)
    ):
        return "short", 4
    if mode in EXTENDED_SHORT_CHILD_MODES and _extended_short_siqs_input(n):
        return "short", 4
    digits = len(str(n))
    if mode in ROOT_AND_CHILD_PRETEST_MODES:
        if (
            mode in SIZED_CHILD_SHORT_FALLBACK_MODES
            and digits in IMMEDIATE_SHORT_DESCENDANT_WIDTHS
        ):
            return "short", 4
        maximum = 69 if mode in ROOT_WITH_SIZED_CHILD_PRETEST_MODES else 63
        if not 49 <= digits <= maximum:
            return None
        mode = RANGED_CHILD_PRETEST
    if (
        mode in LATE_CHILD_FALLBACK_MODES
        and digits in LATE_FALLBACK_CHILD_WIDTHS
    ):
        return "larger", 4 if mode == LATE_CHILD_FALLBACK else 10
    if mode in EXTENDED_RANGE_CHILD_PRETEST_MODES:
        if (
            mode in SHORT_DESCENDANT_PRETEST_MODES
            and digits in IMMEDIATE_SHORT_DESCENDANT_WIDTHS
        ):
            return "short", 4
        if digits in _EXTENDED_RANGE_CHILD_RECIPES:
            return _EXTENDED_RANGE_CHILD_RECIPES[digits]
        mode = RANGED_CHILD_PRETEST
    if mode == RANGED_CHILD_PRETEST:
        # Keep the measured anchor recipes. The numeric image interpolates
        # its parameters for the other sizes in the explicit range.
        recipe = _EXPANDED_CHILD_RECIPES.get(digits)
        if recipe is None and 49 <= digits <= 69:
            return "numeric", 4
        return recipe
    if mode == EXPANDED_CHILD_PRETEST:
        return _EXPANDED_CHILD_RECIPES.get(digits)
    return _OFF_ANCHOR_RECIPES.get(digits)


def _direct_siqs_70_input(n, mode):
    return (
        mode == DIRECT_SIQS_ECM_CUBIC_RNS33_HESSIAN_24_SUYAMA_SIQS70
        and type(n) is int
        and 10**69 <= n < 10**70
        and n & 1
    )


def direct_siqs_70_child(n, original, mode):
    """Recognize the calibrated 70-digit fallback under the explicit mode."""
    return (
        _direct_siqs_70_input(n, mode)
        and original is not None
        and 10**79 <= abs(original) < 10**80
    )


def off_anchor_siqs_child(n, original, mode=OFF_ANCHOR_CHILD_PRETEST):
    """Recognize a supported odd cofactor below the original input."""
    if direct_siqs_70_child(n, original, mode):
        return True
    if (
        mode in SIZED_CHILD_SHORT_FALLBACK_MODES
        and n < 10**48
        and not 10**69 <= abs(original) < 10**70
    ):
        return False
    if (
        mode in ROOT_WITH_SIZED_CHILD_PRETEST_MODES
        and n >= 10**63
        and sized_root_child_work(n, original) is None
    ):
        return False
    if (
        mode in LATE_CHILD_REFERENCE_ECM_SHORT_MODES
        and not late_reference_short_descendant(n, original)
    ):
        mode = LATE_CHILD_REFERENCE_ECM
    if (
        mode == WIDE_100_DESCENDANT_FOLLOWUP_SHORT
        and not wide_short_descendant(n, original)
    ):
        mode = WIDE_100_DESCENDANT_FOLLOWUP
    return n < abs(original) and _off_anchor_recipe(n, mode) is not None


def admit(
    n,
    config,
    budget,
    *,
    seed,
    short_child=False,
    off_anchor_child=False,
    off_anchor_mode=OFF_ANCHOR_CHILD_PRETEST,
):
    """Return a loaded, unstarted owner or a bounded fallback explanation.

    Optional absence/identity/load errors permit Python. Mathematical setup
    and factoring occur outside this boundary and must never be retried here.
    """
    import time

    from ..execution.budget import Budget

    # The measured 70-digit fallback reuses the complete anchor recipe.
    calibrated_child = off_anchor_child and _direct_siqs_70_input(
        n, off_anchor_mode
    )
    off_anchor = None
    if off_anchor_child:
        if not calibrated_child:
            off_anchor = _off_anchor_recipe(n, off_anchor_mode)
            if off_anchor is None:
                return None, "unsupported-off-anchor-child"
    elif short_child:
        if not (_short_siqs_input(n) or _siqs_61_input(n)):
            return None, "unsupported-short-child"
    elif not native_input(n):
        return None, "unsupported-input"
    if (
        type(budget) is not Budget
        or budget.cancelled is not None
        or budget._wall_clock is not time.monotonic
        or budget._cpu_clock is not time.process_time
    ):
        return None, "custom-budget"
    if config is None:
        if not off_anchor_child:
            return None, "custom-configuration"
    elif config.backend != "python-int" or config.mode != "siqs":
        return None, "custom-configuration"
    if not (short_child or off_anchor_child):
        from .defaults import default_siqs_config

        if config != default_siqs_config(n):
            return None, "custom-configuration"
    from .native_siqs import NativeSIQS
    from .native_siqs.recipes import (
        BUILD_ROOT,
        select_recipe,
        validate_manifest,
    )

    if (short_child or off_anchor_child) and not calibrated_child:
        from .native_siqs import NativeSIQSConfig
        from .native_siqs.recipes import SelectedRecipe

        group, threads = off_anchor or ("short", 4)
        limits = (
            dict(
                max_polynomials=8_000_000,
                max_relations=1_000_000,
                row_excess=64,
            )
            if off_anchor_child
            else {}
        )
        recipe = NativeSIQSConfig.for_input(
            n, threads=threads, seed=seed, **limits
        )
        selected = SelectedRecipe(len(str(n)), group, recipe)
    else:
        selected = select_recipe(n, seed=seed)
    budget.consume(0)
    owner = None
    try:
        owner = NativeSIQS.load(
            n, selected.config, build_directory=BUILD_ROOT / selected.group
        )
        validate_manifest(owner.manifest, selected.group)
    except (ImportError, OSError, ValueError, RuntimeError) as error:
        if owner is not None:
            owner.close()
        return None, "native-unavailable: " + str(error)[:240]
    return (owner, selected), None


def run(owner, selected, budget, receipt):
    """Execute once, retaining paid work on interruption or failure."""
    from ..execution.budget import BudgetExhaustedError

    receipt.update(
        backend="native-siqs-neon"
        if owner.manifest["neon"]
        else "native-siqs-scalar",
        recipe=str(selected.digits),
        seed=selected.config.seed,
        threads=selected.config.threads,
        library_sha256=owner.manifest["library_sha256"],
        status="setup",
    )
    try:
        owner.prepare()
        budget.consume(0)
        result = owner.run(budget=budget)
        receipt["status"] = result.status
        return result
    except BudgetExhaustedError:
        receipt.update(status="cancelled", collection_discarded=True)
        raise
    finally:
        try:
            if owner.context != owner.ffi.NULL:
                stats = owner.snapshot()
                receipt["stats"] = stats
                # Positions are diagnostic work, not a grant. Update before
                # any refused poll so paid work survives a stopped call.
                budget.record_incurred_work(stats["positions"])
        finally:
            owner.close()
