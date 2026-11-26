"""Lazy native SIQS admission, with an exact Python fallback before setup."""


def native_input(n):
    """Recognize selected regimes without imports or build probes."""
    return (
        type(n) is int and n > 2 and n & 1 and len(str(n)) in (60, 70, 80, 90)
    )


def admit(n, config, budget, *, seed):
    """Return a loaded, unstarted owner or a bounded fallback explanation.

    Optional absence/identity/load errors permit Python. Mathematical setup
    and factoring occur outside this boundary and must never be retried here.
    """
    import time

    from ..execution.budget import Budget

    if not native_input(n):
        return None, "unsupported-input"
    if (
        type(budget) is not Budget
        or budget.cancelled is not None
        or budget._wall_clock is not time.monotonic
        or budget._cpu_clock is not time.process_time
    ):
        return None, "custom-budget"
    if config.backend != "python-int" or config.mode != "siqs":
        return None, "custom-configuration"
    from .defaults import default_siqs_config

    if config != default_siqs_config(n):
        return None, "custom-configuration"
    from .native_siqs import NativeSIQS
    from .native_siqs.recipes import (
        BUILD_ROOT,
        select_recipe,
        validate_manifest,
    )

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
