"""Bounded portfolio with automatic ECM and checked owned-pool lifetimes."""

import hashlib
import json
import math
import random
import sys
import time
from dataclasses import asdict, dataclass, replace

from . import constants
from .common import arithmetic, prime_sieve, utils
from .common.arithmetic import isqrt
from .common.preprocessing import (
    fermat_step,
    integer_root,
    power_residue_possible,
    strip_twos,
)
from .ecm.programs import (
    PAIRED_VERSION,
    PROGRAM_VERSION,
    WHEEL_VERSION,
)
from .execution.allocation import (
    ALLOCATION_VERSION,
    DIRECT_SIQS_ECM_MODES,
    DIRECT_SIQS_ECM_SUYAMA_SUFFIX_MODES,
    LATE_CHILD_REFERENCE_ECM_32K_MODES,
    LATE_CHILD_REFERENCE_ECM_MODES,
    LATE_CHILD_REFERENCE_ECM_PAIRED24_MODES,
    LATE_CHILD_REFERENCE_ECM_TAIL,
    NATIVE_CHILD_PRETEST_MODES,
    ROOT_WITH_SIZED_CHILD_PRETEST_MODES,
    WIDE_100_DESCENDANT_FOLLOWUP_MODES,
    WIDE_100_DESCENDANT_MODES,
    ECMAllocation,
    HandoffRequiredError,
    PretestBudget,
    fallback_refusal,
    sized_root_child_work,
)
from .execution.allocation import (
    OFF_ANCHOR_PRETEST_MODES as _OFF_ANCHOR_PRETEST_MODES,
)
from .execution.budget import Budget, BudgetExhaustedError
from .execution.portfolio_config import (
    _AUTO_SIQS as _AUTO_SIQS,
)
from .execution.portfolio_config import (
    PortfolioConfig as PortfolioConfig,
)
from .execution.portfolio_config import (
    _chain_bounds,
    _decode_siqs_config,
)
from .execution.portfolio_config import (
    _execution_context as _execution_context,
)
from .execution.portfolio_config import (
    close_execution_context as _close_execution_context,
)
from .execution.resources import (
    accounted_entry,
    decode_checkpoint,
    encode_checkpoint,
    removed_arguments,
    require_resource_version,
)
from .execution.schedules import SieveContext
from .execution.stage_jobs import (
    advance_job,
    new_job,
    peek_prime,
    prime_cursor,
    take_prime,
)
from .factor import FactorizationResult, PrimeFactor

_LAZY_RELATION_EXPORTS = frozenset(
    ("SIQSConfig", "SIQSJob", "SSSConfig", "SSSJob")
)


def _relation_type(name):
    if name not in globals():
        if name in ("SIQSConfig", "SIQSJob"):
            from .qs import SIQSConfig, SIQSJob

            globals().update(SIQSConfig=SIQSConfig, SIQSJob=SIQSJob)
        else:
            from .qs.sss import SSSConfig, SSSJob

            globals().update(SSSConfig=SSSConfig, SSSJob=SSSJob)
    return globals()[name]


def __getattr__(name):
    # Preserve public aliases and patchable job factories without importing a
    # relation engine on pure ECM, cheap exits or checkpoint packing.
    if name in _LAZY_RELATION_EXPORTS:
        return _relation_type(name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(set(globals()) | _LAZY_RELATION_EXPORTS)


CHECKPOINT_VERSION = 10
OPTIONAL_CHAIN_CHECKPOINT_VERSION = 11
ALLOCATION_CHECKPOINT_VERSION = 12
AUTOMATIC_CHECKPOINT_VERSION = 13
AUTOMATIC_NATIVE_CHECKPOINT_VERSION = 14
NATIVE_QS_CHECKPOINT_VERSION = 15
SCHEDULE_VERSION = "half-open-prime-powers/ecm-even-baby-v1"


@dataclass(frozen=True)
class PortfolioRun:
    """Result, stop reason, consumed resources, trace, and resume payload."""

    result: FactorizationResult
    reason: str
    work_used: int
    wall_seconds: float
    cpu_seconds: float
    events: tuple
    dropped_events: int
    checkpoint: dict
    resource_stop: dict | None = None
    ecm_execution: dict | None = None
    qs_execution: dict | None = None


def _canonical(value):
    """Encode exact decimal integers with stable keys for corruption checks."""
    return json.dumps(
        value,
        default=arithmetic.json_integer,
        sort_keys=True,
        separators=(",", ":"),
    )


def _tuples(value):
    """Restore Random's tuple-based state from JSON lists."""
    if isinstance(value, list):
        return tuple(_tuples(item) for item in value)
    return value


def _result(state):
    """Include current, pending, and exhausted cofactors in reconstruction."""
    remaining = list(state["remaining"])
    outstanding = list(state["pending"])
    if state["current"] is not None:
        outstanding.append([state["current"]["n"], state["current"]["mult"]])
    for n, multiplicity in outstanding:
        remaining.extend([n] * multiplicity)
    factors = tuple(
        PrimeFactor(int(value), record[0], utils.Primality(record[1]))
        for value, record in sorted(
            state["factors"].items(), key=lambda item: int(item[0])
        )
    )
    return FactorizationResult(
        state["original"],
        -1 if state["original"] < 0 else 1,
        factors,
        tuple(sorted(remaining)),
    )


def _add_factor(state, n, multiplicity, certainty):
    """Merge exact multiplicities without upgrading primality certainty."""
    key = str(n)
    if key in state["factors"]:
        state["factors"][key][0] += multiplicity
    else:
        state["factors"][key] = [multiplicity, certainty.value]


def _event(state, config, **record):
    """Keep a bounded event history; report omitted event counts explicitly."""
    if len(state["events"]) < config.trace_limit:
        state["events"].append(record)
    else:
        state["dropped_events"] += 1


def _split(state, divisor, *, component=None):
    """Queue a proper split and an optional known part of the divisor."""
    current = state["current"]
    n, multiplicity = current["n"], current["mult"]
    if not utils.valid_divisor(divisor, n):
        raise ValueError("portfolio split is not a proper divisor")
    backend = arithmetic.backend_for(n)
    remaining = arithmetic.divexact(n, divisor)
    if component is None:
        state["pending"].extend(
            (
                [backend.integer(divisor), multiplicity],
                [remaining, multiplicity],
            )
        )
    else:
        if not utils.valid_divisor(component, divisor):
            raise ValueError("settled component is not a proper divisor")
        first = arithmetic.divexact(divisor, component)
        # Keep the remaining cofactor at the top of the stack.
        state["pending"].extend(
            (
                [backend.integer(first), multiplicity],
                [backend.integer(component), multiplicity],
                [remaining, multiplicity],
            )
        )
    state["current"] = None


def _classification_bases(n, policy):
    """Keep legacy random jobs under their original certainty/RNG contract."""
    if policy == utils.LEGACY_PRIMALITY_POLICY and (
        n >= utils.WORD_DETERMINISTIC_LIMIT
    ):
        return None
    bases = utils.deterministic_bases(n)
    return list(bases) if bases is not None else None


def _classify_step(current, config, budget, generator, policy):
    """Run at most one primality witness, preserving RNG position on pause."""
    n = current["n"]
    witness_state = current.get("prime_job")
    if witness_state is None:
        budget.consume(len(utils.SMALL_PRIMES))
        for prime in utils.SMALL_PRIMES:
            if n == prime:
                return utils.Primality.PROVEN.value
            if n % prime == 0:
                return utils.Primality.COMPOSITE.value

        if n < 41 * 41:
            return utils.Primality.PROVEN.value
        shifts = ((n - 1) & -(n - 1)).bit_length() - 1
        bases = _classification_bases(n, policy)

        current["prime_job"] = {
            "d": (n - 1) >> shifts,
            "s": shifts,
            "index": 0,
            "bases": bases,
            "tested": [],
        }
        return None

    bases = witness_state["bases"]
    index = witness_state["index"]
    rounds = len(bases) if bases else config.primality_rounds
    # Refusal precedes the random draw so resume sees the same witness.
    budget.consume(n.bit_length() + witness_state["s"])
    base = bases[index] if bases else generator.randrange(2, int(n) - 1)
    survives = utils._strong_probable_prime(
        n, base, witness_state["d"], witness_state["s"]
    )
    witness_state["index"] += 1
    if not survives:
        return utils.Primality.COMPOSITE.value
    witness_state["tested"].append(base)
    if witness_state["index"] == rounds:
        return (
            utils.Primality.PROVEN.value
            if bases
            else utils.Primality.PROBABLE.value
        )
    return None


def _off_anchor_siqs_child(state, config):
    if not config._off_anchor_siqs:
        return False
    from .qs.auto import off_anchor_siqs_child

    return off_anchor_siqs_child(
        state["current"]["n"], state["original"], config.allocation.mode
    )


def _handoff(state, config, budget, reason):
    """Commit handoff with spent work and partial-assignment evidence."""
    current = state["current"]
    job = current.get("job")
    if config.allocation is not None and current["stage"] == "trial":
        # Relation engines require power preprocessing even when optional
        # trial work cannot be admitted. Its exact roots use the shared ledger.
        current.update(stage="powers", pending_handoff=reason, job=None)
        return
    current.pop("pending_handoff", None)
    if config.allocation is not None:
        if job is not None:
            cursor = job.get("cursor")
            _event(
                state,
                config,
                stage=job["kind"],
                n=current["n"],
                seed=job["seed"],
                b1=job["b1"],
                b2=job["b2"],
                tier=current["tier"],
                attempt=current["attempt"],
                work=budget.used - job["start_work"],
                outcome="handoff",
                phase=job["phase"],
                cursor={key: cursor[key] for key in ("left", "next", "index")}
                if cursor is not None
                else None,
            )
        _event(
            state,
            config,
            stage="handoff",
            n=current["n"],
            outcome=reason,
            from_stage=current["stage"],
            work_used=budget.used,
            remaining_work=None,
        )
    current["job"] = None
    if config.siqs is not None or _off_anchor_siqs_child(state, config):
        current.update(stage="siqs", siqs_start_work=budget.used)
    elif config.sss is not None:
        current.update(stage="sss", sss_start_work=budget.used)
    else:
        state["remaining"].extend([current["n"]] * current["mult"])
        state["current"] = None
        if config.allocation is not None and reason != "schedule_exhausted":
            state["stop_reason"] = "pretest_exhausted"


def _admit_fallback(current, config, budget):
    """Do not require a fresh full reservation for an already admitted job."""
    if config.allocation is None or current.get("fallback_admitted"):
        return
    reason = fallback_refusal(budget, config.allocation)
    if reason is not None:
        raise BudgetExhaustedError(reason)
    current["fallback_admitted"] = True


def _advance_direct_siqs_ecm(state, config, budget, runtime):
    from .ecm.execution_identity import append_decision
    from .ecm.reference_native import pre_siqs

    current = state["current"]
    n = current["n"]
    outcome = pre_siqs.run(
        n,
        config=config,
        budget=budget,
        seed=state["ecm_auto"]["seed"],
        lineage=f"{state['original']}/{n}/{current['mult']}",
        checkpoint=current.get("direct_siqs_ecm"),
    )
    execution = outcome.stats["ecm_execution"]
    append_decision(state, dict(execution, n=int(n)))
    _event(
        state,
        config,
        stage="ecm_workers",
        n=n,
        outcome=outcome.reason,
        stats=outcome.stats,
    )
    if outcome.divisor is not None:
        _split(state, outcome.divisor)
        runtime.clear()
        return True
    if outcome.reason == "curves_exhausted" or outcome.stats.get(
        "pretest_handoff"
    ):
        current["direct_siqs_ecm"] = True
        return False
    current["direct_siqs_ecm"] = outcome.checkpoint
    raise BudgetExhaustedError(outcome.reason, outcome.resource_stop)


def _advance_native_qs(state, config, budget, generator, runtime, receipt):
    """Try optional native admission once at a fresh SIQS boundary."""
    if runtime.get("native_checked"):
        return False
    current = state["current"]
    _admit_fallback(current, config, budget)
    if "siqs_seed" not in current:
        budget.consume()
        current["siqs_seed"] = generator.getrandbits(63)
    from .qs.auto import admit, run, short_siqs_child

    n = current["n"]
    options = {}
    if _off_anchor_siqs_child(state, config):
        options.update(
            off_anchor_child=True, off_anchor_mode=config.allocation.mode
        )
    elif config.allocation is not None and short_siqs_child(
        n, state["original"], config.allocation.mode
    ):
        options["short_child"] = True
    admitted, reason = admit(
        n, config.siqs, budget, seed=current["siqs_seed"], **options
    )
    runtime["native_checked"] = True
    receipt.clear()
    receipt.update(backend="python", reason=reason)
    if admitted is None:
        return False

    owner, selected = admitted
    receipt.clear()
    # This envelope records the one-shot trial and its paid work. There is
    # never an in-progress native collection in a portable checkpoint.
    try:
        result = run(owner, selected, budget, receipt)
        budget.publication()
    except BudgetExhaustedError:
        receipt.update(status="cancelled", collection_discarded=True)
        _event(state, config, stage="siqs", n=current["n"], **receipt)
        raise
    finally:
        state["qs_execution"] = dict(receipt)
    _event(state, config, stage="siqs", n=current["n"], **receipt)
    if result.factors:
        if (
            len(result.factors) != 2
            or math.prod(result.factors) != current["n"]
        ):
            raise ValueError("native SIQS returned an invalid factor pair")
        _split(state, result.factors[0])
    else:
        state["remaining"].extend([current["n"]] * current["mult"])
        state["current"] = None
    runtime.clear()
    return True


def _advance(
    state,
    config,
    budget,
    context,
    generator,
    siqs_runtime,
    programs,
    policy,
    ecm_executor=None,
    *,
    qs_workers=None,
    qs_pool=None,
):
    """Commit one portfolio transition or one resumable candidate action."""
    if state["current"] is None:
        if not state["pending"]:
            return
        budget.consume()
        n, multiplicity = state["pending"].pop()
        state["current"] = {
            "n": n,
            "mult": multiplicity,
            "stage": "twos",
            "attempt": 0,
            "tier": 0,
            "job": None,
            "fermat": 0,
            "power_index": 0,
        }

    current = state["current"]
    n = current["n"]
    if current["stage"] == "twos":
        budget.consume(n.bit_length())
        odd, exponent = strip_twos(n)
        if exponent:
            _add_factor(
                state, 2, exponent * current["mult"], utils.Primality.PROVEN
            )
        current.update(n=odd, stage="classify")
        if odd == 1:
            state["current"] = None
        return

    if current["stage"] == "classify":
        key = str(n)
        certainty = state["classifications"].get(key)
        if certainty is None:
            certainty = _classify_step(
                current, config, budget, generator, policy
            )
            if certainty is None:
                return
            state["classifications"][key] = certainty

        current.pop("prime_job", None)
        if certainty != utils.Primality.COMPOSITE.value:
            _add_factor(state, n, current["mult"], utils.Primality(certainty))
            state["current"] = None
        else:
            current.update(
                stage="trial", cursor=prime_cursor(3, config.trial_bound + 1)
            )
        return

    if current["stage"] == "trial":
        prime = peek_prime(current["cursor"], context, budget)
        if prime is None:
            current["stage"] = "powers"
            return
        cursor = current["cursor"]
        count = min(
            config.trial_chunk, len(cursor["values"]) - cursor["index"]
        )
        # Reserve a fixed chunk allowance, including an early successful
        # division. Resume therefore consumes exactly the same reservations.
        budget.consume(count * n.bit_length())
        root = isqrt(n)

        for _ in range(count):
            prime = cursor["values"][cursor["index"]]
            if prime > root:
                _add_factor(state, n, current["mult"], utils.Primality.PROVEN)
                state["current"] = None
                return
            exponent = 0
            while n % prime == 0:
                n = arithmetic.divexact(n, prime)
                exponent += 1
            take_prime(cursor)
            if exponent:
                _add_factor(
                    state,
                    prime,
                    exponent * current["mult"],
                    utils.Primality.PROVEN,
                )
                current.update(n=n, stage="classify")
                if n == 1:
                    state["current"] = None
                return

        return

    if current["stage"] == "powers":
        if "power_exponents" not in current:
            budget.consume(n.bit_length())
            current["power_exponents"] = prime_sieve.small_sieve(
                n.bit_length()
            )

        exponents = current["power_exponents"]
        position = current["power_index"]
        if position == len(exponents):
            current["stage"] = "fermat"
            return
        exponent = exponents[position]
        budget.consume(n.bit_length())
        if not power_residue_possible(n, exponent):
            current["power_index"] += 1
            return
        base = integer_root(n, exponent)
        current["power_index"] += 1
        if base**exponent == n:
            # Folding the exponent into multiplicity preserves every later
            # split without expanding repeated pending work.
            state["pending"].append([base, current["mult"] * exponent])
            state["current"] = None
        return

    if current["stage"] == "fermat":
        if current["fermat"] >= config.fermat_steps:
            current["stage"] = "rho"
            return
        budget.consume(n.bit_length())
        root = isqrt(n)
        candidate = root + int(root * root < n) + current["fermat"]
        divisor = fermat_step(n, candidate)
        current["fermat"] += 1
        if divisor is not None:
            _split(state, divisor)
        return

    if current["stage"] == "sss":
        _admit_fallback(current, config, budget)
        job = siqs_runtime.get("job")
        if job is None:
            if current.get("sss_checkpoint") is not None:
                job = _relation_type("SSSJob").from_checkpoint(
                    current["sss_checkpoint"], budget=budget, config=config.sss
                )
            else:
                if "sss_seed" not in current:
                    budget.consume()
                    current["sss_seed"] = generator.getrandbits(63)
                job = _relation_type("SSSJob")(
                    n,
                    seed=current["sss_seed"],
                    config=config.sss,
                    budget=budget,
                )

            if job.n != n or job.seed != current["sss_seed"]:
                raise ValueError("SSS checkpoint differs from its parent")
            siqs_runtime["job"] = job

        result = job.run(batch_limit=1)
        if result.divisor is not None or result.reason in (
            "search_exhausted",
        ):
            _event(
                state,
                config,
                stage=config.sss.mode,
                n=n,
                seed=job.seed,
                work=budget.used - current["sss_start_work"],
                outcome="factor" if result.divisor else result.reason,
                stats=result.stats,
            )
            siqs_runtime.clear()
            if result.divisor is not None:
                _split(state, result.divisor)
            else:
                state["remaining"].extend([n] * current["mult"])
                state["current"] = None
        elif result.reason != "paused":
            raise BudgetExhaustedError(result.reason)
        return

    if current["stage"] == "siqs":
        _admit_fallback(current, config, budget)
        job = siqs_runtime.get("job")
        job_type = _relation_type("SIQSJob")
        if qs_workers is not None:
            from .qs.current_parallel import CurrentParallelSIQSJob

            job_type = CurrentParallelSIQSJob
        if job is None:
            siqs_config = config.siqs
            if siqs_config is None:
                # An off-anchor child can reach SIQS even when the root did
                # not select a stage. Resolve the same fallback on resume.
                from .qs.defaults import default_siqs_config

                siqs_config = default_siqs_config(n, backend=config.backend)
            if current.get("siqs_checkpoint") is not None:
                if qs_workers is None:
                    job = job_type.from_checkpoint(
                        current["siqs_checkpoint"],
                        budget=budget,
                        config=siqs_config,
                    )
                else:
                    job = job_type.from_checkpoint(
                        current["siqs_checkpoint"],
                        budget=budget,
                        workers=qs_workers,
                    )
                    if job.config != siqs_config:
                        raise ValueError("parallel SIQS configuration changed")
            else:
                if "siqs_seed" not in current:
                    budget.consume()
                    current["siqs_seed"] = generator.getrandbits(63)
                job = job_type(
                    n,
                    seed=current["siqs_seed"],
                    config=siqs_config,
                    budget=budget,
                    **(
                        {"workers": qs_workers}
                        if qs_workers is not None
                        else {}
                    ),
                )

            if job.n != n or job.seed != current["siqs_seed"]:
                raise ValueError(
                    "SIQS checkpoint differs from its parent assignment"
                )
            siqs_runtime["job"] = job

        job.budget = budget
        if qs_workers is None:
            result = job.run(max_blocks=1)
            finished = job.finished_reason is not None
        else:
            result = job.run(
                pool=qs_pool,
                max_assignments=None
                if qs_workers.lookahead
                else qs_workers.workers,
            )
            finished = result.reason in (
                "families_exhausted",
                "run_limit",
                "worker_failure",
                "memory_limit",
            )
        if result.divisor is not None or finished:
            _event(
                state,
                config,
                stage="siqs",
                n=n,
                seed=job.seed,
                work=budget.used - current["siqs_start_work"],
                outcome="factor" if result.divisor else result.reason,
                stats=result.stats,
            )
            siqs_runtime.clear()
            if result.divisor is not None:
                _split(state, result.divisor)
            else:
                state["remaining"].extend([n] * current["mult"])
                state["current"] = None
        elif result.reason != "paused":
            raise BudgetExhaustedError(result.reason)
        return

    kind = current["stage"]
    if (
        kind == "ecm"
        and ecm_executor is not None
        and not current.get("ecm_serial", False)
    ):
        from .execution.worker_contract import LeaseRefusedError

        if current["tier"] >= len(config.ecm_tiers):
            _handoff(state, config, budget, "schedule_exhausted")
            return
        run = getattr(ecm_executor, "run_portfolio", ecm_executor.run)
        if hasattr(ecm_executor, "run_portfolio") and (
            current["job"] is not None or current["attempt"] or current["tier"]
        ):
            raise ValueError(
                "selector cannot replace existing serial ECM progress"
            )
        try:
            from .ecm.execution_identity import executor_entries

            explicit_before = executor_entries(ecm_executor)
            if (
                config.allocation is not None
                and config.allocation.mode in LATE_CHILD_REFERENCE_ECM_MODES
            ):
                from functools import partial

                from .ecm.reference_native import late_child

                if late_child.matches(n, state["original"], config.ecm_tiers):
                    selected = late_child.run
                    mode = config.allocation.mode
                    if (
                        mode in LATE_CHILD_REFERENCE_ECM_PAIRED24_MODES
                        and n.bit_length() <= 252
                    ):
                        from .ecm.reference_native import late_child_suffix

                        selected = late_child_suffix.run
                    elif mode == LATE_CHILD_REFERENCE_ECM_TAIL or (
                        mode in LATE_CHILD_REFERENCE_ECM_32K_MODES
                        and n.bit_length() <= 252
                    ):
                        from .ecm.reference_native import late_child_tail

                        selected = late_child_tail.run
                    run = partial(selected, seed=ecm_executor.seed)
            if (
                config.allocation is not None
                and config.allocation.mode
                in ROOT_WITH_SIZED_CHILD_PRETEST_MODES
            ):
                allowance = sized_root_child_work(n, state["original"])
                if allowance is not None:
                    from functools import partial

                    from .ecm.reference_native import sized_child

                    if isinstance(
                        budget, PretestBudget
                    ) or sized_child.is_checkpoint(
                        current.get("worker_checkpoint")
                    ):
                        run = partial(
                            sized_child.run,
                            reference=ecm_executor,
                            allowance=allowance,
                        )
            if (
                config.allocation is not None
                and config.allocation.mode in WIDE_100_DESCENDANT_MODES
            ):
                from functools import partial

                from .ecm.reference_native import wide_descendant

                include = wide_descendant.matches(
                    n, state["original"], config.ecm_tiers
                ) and not any(
                    job.get("reason") in WIDE_100_DESCENDANT_MODES
                    for job in state.get("ecm_execution", {}).get("jobs", ())
                )
                selected = wide_descendant.run
                if (
                    config.allocation.mode
                    in WIDE_100_DESCENDANT_FOLLOWUP_MODES
                ):
                    from .ecm.reference_native import wide_followup

                    selected = wide_followup.run
                run = partial(
                    selected,
                    reference=ecm_executor,
                    include=include,
                )
            outcome = run(
                int(n),
                config=config,
                budget=budget,
                lineage=f"{state['original']}/{n}/{current['mult']}",
                checkpoint=current.get("worker_checkpoint"),
            )
        except LeaseRefusedError as error:
            raise BudgetExhaustedError(str(error)) from error
        if outcome is None:
            # Decide once per cofactor. Warming a pool or resuming later cannot
            # replace an incumbent curve prefix or move its fallback RNG draws.
            current["ecm_serial"] = True
            fallback = ecm_executor.last_stats.get("ecm_execution")
            if fallback is not None:
                current["ecm_execution"] = dict(fallback)
            _event(
                state,
                config,
                stage="ecm_selection",
                n=n,
                outcome="legacy_serial",
                stats=ecm_executor.last_stats,
            )
        else:
            current["worker_checkpoint"] = outcome.checkpoint
            from .ecm.execution_identity import (
                append_decision,
                executor_packet,
                packet_identity,
            )

            execution = outcome.stats.get("ecm_execution")
            if execution is None:
                threads = outcome.stats.get("native_threads", 0)
                execution = dict(
                    requested=config.ecm_kernel,
                    backend=config.ecm_kernel,
                    implementation=(
                        "whole-native"
                        if config.ecm_kernel == "c-gmp-full"
                        else "python"
                        if config.ecm_kernel == "python"
                        else "stage-one-native"
                    ),
                    topology="threads"
                    if threads
                    else (
                        "scalar"
                        if getattr(
                            getattr(ecm_executor, "settings", None),
                            "workers",
                            1,
                        )
                        == 1
                        else "processes"
                    ),
                    workers=threads
                    or getattr(
                        getattr(ecm_executor, "settings", None), "workers", 1
                    ),
                    native_entries=executor_entries(ecm_executor)
                    - explicit_before,
                    reason="explicit_executor",
                    build=packet_identity(executor_packet(ecm_executor)),
                )
                configured = execution["workers"]
                actual = (
                    configured
                    if (
                        execution["native_entries"]
                        or outcome.stats.get("native_slices", 0)
                        or outcome.stats.get("worker_dispatches", 0)
                    )
                    else int(bool(outcome.stats.get("completed_after", 0)))
                )
                variant = (execution.get("build") or {}).get("variant")
                quantum = (execution.get("build") or {}).get("slice_actions")
                recipe = (
                    f"{variant or 'native-thread'}/"
                    f"{getattr(ecm_executor, 'schedule', 'unknown')}/"
                    f"chunk{getattr(ecm_executor, 'chunk_size', 'unknown')}/"
                    f"cap{getattr(ecm_executor, 'capacity', 'unknown')}"
                    if threads
                    else f"scalar/{quantum}"
                    if variant == "scalar"
                    else f"processes/{configured}/{config.ecm_kernel}"
                    if configured > 1
                    else "explicit-python-scalar"
                )
                execution.update(
                    configured_workers=configured,
                    actual_workers=actual,
                    recipe=recipe,
                )
            from .ecm.execution_identity import tier_decisions

            if "tier_decisions" not in execution:
                execution["tier_decisions"] = tier_decisions(
                    config.ecm_tiers, outcome.checkpoint, execution
                )
            append_decision(state, dict(execution, n=int(n)))
            _event(
                state,
                config,
                stage="ecm_workers",
                n=n,
                outcome=outcome.reason,
                stats=outcome.stats,
            )
            if outcome.divisor is not None:
                component = outcome.stats.get("settled_split_component")
                if component is None:
                    _split(state, outcome.divisor)
                else:
                    _split(state, outcome.divisor, component=component)
                if split_stop := outcome.stats.get("settled_split_stop"):
                    # A paid optional probe can stop after the first split
                    # has passed its native publication boundary.
                    raise BudgetExhaustedError(
                        split_stop, outcome.resource_stop
                    )
            elif outcome.reason == "curves_exhausted":
                current.update(tier=len(config.ecm_tiers), attempt=0)
                current.pop("worker_checkpoint", None)
            elif outcome.stats.get("pretest_handoff"):
                current.pop("worker_checkpoint", None)
                _handoff(state, config, budget, outcome.reason)
            else:
                raise BudgetExhaustedError(outcome.reason)
            return

    if kind == "rho":
        attempts, b1, b2 = config.rho_attempts, 0, 0
    elif kind == "pm1":
        attempts, b1, b2 = config.pm1_attempts, config.pm1_b1, config.pm1_b2
    elif current["tier"] < len(config.ecm_tiers):
        b1, b2, attempts = config.ecm_tiers[current["tier"]]
    else:
        _handoff(state, config, budget, "schedule_exhausted")
        return

    if current["attempt"] >= attempts:
        current["attempt"] = 0
        if kind == "rho":
            current["stage"] = "pm1"
        elif kind == "pm1":
            current["stage"] = "ecm"
        else:
            current["tier"] += 1
        return

    if current["job"] is None:
        budget.consume()
        seed = (
            current["attempt"] if kind == "pm1" else generator.getrandbits(63)
        )
        current["job"] = new_job(kind, n, seed, b1, b2)
        current["job"]["start_work"] = budget.used
        current.pop("ecm_execution_index", None)

    job = current["job"]
    started = time.perf_counter()
    job_context = (
        programs if kind == "ecm" and programs is not None else context
    )
    native_before = 0
    receipt = None
    if kind == "ecm" and config.ecm_kernel == "auto-full":
        from .ecm.native_auto import entries, prepare_serial

        if getattr(job_context, "automatic_current", None) is not current:
            current["ecm_execution"] = prepare_serial(
                int(n),
                config,
                budget,
                job_context,
                saved=current.get("ecm_execution"),
            )
            job_context.automatic_current = current
            _event(
                state,
                config,
                stage="ecm_backend",
                n=n,
                outcome=current["ecm_execution"]["backend"],
                stats=dict(current["ecm_execution"]),
            )
        native_before = entries(job_context)
    if kind == "ecm":
        from .ecm.execution_identity import append_decision

        index = current.get("ecm_execution_index")
        if index is None:
            execution = current.get("ecm_execution")
            if execution is None:
                packet = getattr(job_context, "native_packet", None)
                execution = dict(
                    requested=config.ecm_kernel,
                    backend=config.ecm_kernel,
                    implementation=(
                        "whole-native"
                        if getattr(packet, "full_ecm", False)
                        else "python"
                        if config.ecm_kernel == "python"
                        else "stage-one-native"
                    ),
                    topology="scalar",
                    workers=1,
                    reason="explicit_serial",
                    build=None,
                )
            record = dict(
                execution,
                n=int(n),
                tier=current["tier"],
                seed=job["seed"],
                b1=b1,
                b2=b2,
                native_entries=0,
                actual_workers=1,
            )
            index = append_decision(state, record)
            current["ecm_execution_index"] = index
        if index is not None:
            receipt = state["ecm_execution"]["jobs"][index]
        if config.ecm_kernel != "auto-full":
            from .ecm.native_auto import entries

            native_before = entries(job_context)
    try:
        advance_job(job, budget, job_context, config)
    finally:
        if kind == "ecm":
            delta = entries(job_context) - native_before
            if receipt is not None:
                receipt["native_entries"] += delta
                if delta and receipt.get("build") is None:
                    from .ecm.execution_identity import packet_identity

                    receipt["build"] = packet_identity(
                        getattr(job_context, "native_packet", None)
                    )
    phase = job["phase"]
    timing_key = f"{kind}:{phase}"
    state["stage_seconds"][timing_key] = (
        state["stage_seconds"].get(timing_key, 0)
        + time.perf_counter()
        - started
    )
    if job["done"]:
        _event(
            state,
            config,
            stage=kind,
            n=n,
            seed=job["seed"],
            b1=b1,
            b2=b2,
            sigma=job.get("sigma"),
            base=job.get("base"),
            work=budget.used - job["start_work"],
            outcome="factor" if job["factor"] else "exhausted",
            **(
                {"execution": dict(current["ecm_execution"])}
                if "ecm_execution" in current
                else {}
            ),
        )
        if job["factor"] is not None:
            _split(state, job["factor"])
        else:
            current.update(job=None, attempt=current["attempt"] + 1)


def _chain_job_supported(job, config):
    if job["kind"] != "ecm" or job["b1"] not in _chain_bounds(config):
        return False
    from .ecm.chains import supports_modulus

    return supports_modulus(job["n"])


def _chain_policy(config):
    if config.ecm_chain_mode == "off":
        return None
    from .ecm.chains import CHAIN_VERSION

    if config.ecm_chain_family != "auto":
        return _chain_identity(2000, config) + "/reuse8/chunk16/40-80digits-v1"
    return CHAIN_VERSION + "/reuse8/chunk16/40-80digits-v1"


def _chain_identity(bound, config):
    """Leave accepted default identities intact; pin explicit alternatives."""
    if config.ecm_chain_family == "auto":
        from .ecm.chains import identity

        return identity(bound, config.backend)
    from .ecm.chain_options import identity

    return identity(bound, config.backend, config.ecm_chain_family)


def _legacy_pm1(config):
    """Old snapshots retain their original chunk and gap execution."""
    return not config.pm1_attempts or (
        config.pm1_gap_mode == "cached" and config.pm1_chunk_size is None
    )


@encode_checkpoint
def _pack(state, config, budget, generator, policy):
    """Snapshot RNG, pending work, schedule identity, and resource use."""
    wall_used, cpu_used = budget.wall_used, budget.cpu_used
    configuration = asdict(config)
    if config.allocation is None:
        configuration.pop("allocation")
    if config.ecm_chain_family == "auto" or config.ecm_chain_mode == "off":
        configuration.pop("ecm_chain_family")
    version = 6
    if (
        _legacy_pm1(config)
        and config.ecm_chain_mode == "off"
        and config.backend == "python-int"
        and config.ecm_pair_distance is None
        and config.ecm_pair_wheel is None
    ):
        # Preserve mainline's native schemas. Version 5 was independently
        # used by P4.3 and P5.2; version 6 combines GMP and program identity.
        version = 5 if config.ecm_program_bytes else 4
        configuration.pop("backend")
        for name in ("siqs", "sss"):
            if configuration[name] is not None:
                configuration[name].pop("backend")
    if not config.ecm_program_bytes:
        configuration.pop("ecm_program_bytes")
    if config.ecm_pair_distance is None:
        configuration.pop("ecm_pair_distance")
    else:
        version = 7
    if config.ecm_pair_wheel is None:
        configuration.pop("ecm_pair_wheel")
    else:
        version = 8
    if _legacy_pm1(config) and config.ecm_chain_mode == "off":
        configuration.pop("pm1_gap_mode")
        configuration.pop("pm1_chunk_size")
    else:
        version = 9
    if config.ecm_chain_mode == "off":
        configuration.pop("ecm_chain_mode")
        configuration.pop("ecm_chain_bytes")
    else:
        version = CHECKPOINT_VERSION
        if config.ecm_chain_family != "auto":
            version = OPTIONAL_CHAIN_CHECKPOINT_VERSION
    if config.allocation is not None:
        version = ALLOCATION_CHECKPOINT_VERSION
        configuration = asdict(config)
    if config.ecm_kernel == "python":
        configuration.pop("ecm_kernel")
    # Default scheduling keeps the legacy checkpoint identity and semantics.
    if config.siqs is not None and config.siqs.solve_policy == "window":
        configuration["siqs"].pop("solve_policy")
    payload = {
        "version": version,
        "primality": policy,
        "schedule": WHEEL_VERSION
        if config.ecm_pair_wheel is not None
        else PAIRED_VERSION
        if config.ecm_pair_distance is not None
        else PROGRAM_VERSION
        if config.ecm_program_bytes
        else SCHEDULE_VERSION,
        "chains": _chain_policy(config),
        "backend": arithmetic.get_backend(config.backend).identity,
        "config": configuration,
        "state": state,
        "rng": generator.getstate()
        if (state["pending"] or state["current"] is not None)
        else None,
        "work_used": budget.used,
        "wall_used": wall_used,
        "cpu_used": cpu_used,
        "limits": {
            "work": None,
            "seconds": budget.seconds,
            "cpu_seconds": budget.cpu_seconds,
            "remaining_work": None,
            "remaining_seconds": max(0, budget.seconds - wall_used)
            if budget.seconds is not None
            else None,
            "remaining_cpu_seconds": max(0, budget.cpu_seconds - cpu_used)
            if budget.cpu_seconds is not None
            else None,
        },
    }
    if config.allocation is not None:
        payload["allocation"] = ALLOCATION_VERSION
    if config.ecm_kernel not in ("python", "auto-full"):
        from .ecm.native_packet import source_identity

        payload["native_packet"] = source_identity()
    if config.ecm_chain_mode == "off":
        payload.pop("chains")
    if "ecm_auto" in state:
        # Older readers must reject automatic state before they can ignore its
        # worker metadata. Retain the mathematical subschema for validation.
        payload["portfolio_version"] = payload["version"]
        payload["version"] = AUTOMATIC_CHECKPOINT_VERSION
    if config.ecm_kernel == "auto-full":
        payload["portfolio_version"] = version
        payload["version"] = AUTOMATIC_NATIVE_CHECKPOINT_VERSION
    if "qs_execution" in state:
        payload["qs_portfolio_version"] = payload["version"]
        payload["version"] = NATIVE_QS_CHECKPOINT_VERSION
    encoded = _canonical(payload)
    checkpoint = {
        "payload": json.loads(encoded),
        "sha256": hashlib.sha256(encoded.encode()).hexdigest(),
    }
    overhead = [budget.wall_used - wall_used, budget.cpu_used - cpu_used]
    # Charge encoding on resume too; repeated pauses cannot reset its cost.
    checkpoint["serialization_overhead"] = overhead
    checkpoint["overhead_sha256"] = hashlib.sha256(
        _canonical(overhead).encode()
    ).hexdigest()
    return checkpoint


def _verify_progress(current, config, policy):
    """Verify retained witnesses and complete prime buffers before reuse."""
    witness = current.get("prime_job")
    if witness:
        n = current["n"]
        expected_shifts = ((n - 1) & -(n - 1)).bit_length() - 1
        expected_bases = _classification_bases(n, policy)

        rounds = (
            len(expected_bases) if expected_bases else config.primality_rounds
        )
        utils.require_integer(witness["index"], "witness index", 0)
        if (
            current["stage"] != "classify"
            or n < 41 * 41
            or witness["s"] != expected_shifts
            or witness["d"] != (n - 1) >> expected_shifts
            or witness["bases"] != expected_bases
            or witness["index"] >= rounds
            or len(witness["tested"]) != witness["index"]
        ):
            raise ValueError("invalid primality progress metadata")

        for index, base in enumerate(witness["tested"]):
            utils.require_integer(base, "witness", 2)
            if expected_bases and base != expected_bases[index]:
                raise ValueError("invalid deterministic witness prefix")
            if not expected_bases and base >= n - 1:
                raise ValueError("random witness is outside its domain")
            if not utils._strong_probable_prime(
                n, base, witness["d"], witness["s"]
            ):
                raise ValueError("checkpoint retained a failed witness")

    cursors = [current.get("cursor")]
    if current["job"]:
        if current["job"]["kind"] != current["stage"]:
            raise ValueError("candidate kind disagrees with portfolio stage")
        job = current["job"]
        if job["kind"] == "pm1" and not _legacy_pm1(config):
            # Reject oversized new tables before backend rehydration copies
            # their contents. Full arithmetic verification remains charged.
            if (
                len(job.get("even_powers", [])) > 64
                or len(job.get("gap_powers", {})) > 64
            ):
                raise ValueError("p-1 gap storage exceeds its cap")
            if (job["b1"], job["b2"], job["seed"]) != (
                config.pm1_b1,
                config.pm1_b2,
                current["attempt"],
            ) or current["attempt"] >= config.pm1_attempts:
                raise ValueError("p-1 assignment disagrees with campaign")
        if config.ecm_program_bytes and job["kind"] == "ecm":
            tier = utils.require_integer(current["tier"], "ECM tier", 0)
            if tier >= len(config.ecm_tiers):
                raise ValueError(
                    "ECM program tier exceeds configured campaign"
                )
            b1, b2, curves = config.ecm_tiers[tier]
            attempt = utils.require_integer(
                current["attempt"], "ECM attempt", 0
            )
            if attempt >= curves or (job["b1"], job["b2"]) != (b1, b2):
                raise ValueError("ECM program bounds disagree with campaign")
            stage_one = job["phase"] in ("setup", "stage_one", "replay")
            if job["cursor"]["hi"] != (b1 + 1 if stage_one else b2 + 1):
                raise ValueError("ECM program cursor has the wrong endpoint")
        if "chain_identity" in job:
            if (
                job["kind"] != "ecm"
                or not _chain_job_supported(job, config)
                or job["chain_identity"] != _chain_identity(job["b1"], config)
            ):
                raise ValueError("incompatible ECM chain progress")
            utils.require_integer(job["chain_chunks"], "chain chunks", 1)
            utils.require_integer(job["chain_replays"], "chain replays", 0)
            if not job["chain_replays"] <= job["chain_chunks"] <= 303:
                raise ValueError("invalid ECM chain recovery counters")
        elif any(key in job for key in ("chain_chunks", "chain_replays")):
            raise ValueError("missing ECM chain progress identity")
        cursors.append(job.get("cursor"))
    if not any(cursor is not None for cursor in cursors):
        return
    verifier = SieveContext(config.max_hi, segment_size=config.segment_size)

    for cursor in cursors:
        if cursor is None:
            continue
        for name in ("left", "next", "hi", "index"):
            utils.require_integer(cursor[name], name, 0)
        # The odd-slot bound excludes 2, which can share a tiny first block
        # with every odd candidate. Exact buffer verification still follows.
        max_values = config.segment_size + int(
            cursor["left"] <= 2 < cursor["next"]
        )
        if not (
            cursor["left"] <= cursor["next"] <= cursor["hi"] <= config.max_hi
            and cursor["next"] - cursor["left"] <= 2 * config.segment_size
            and 0 <= cursor["index"] <= len(cursor["values"]) <= max_values
        ):
            raise ValueError("invalid buffered prime metadata")

        expected = list(verifier.primes(cursor["left"], cursor["next"]))
        if expected != cursor["values"]:
            raise ValueError("corrupt buffered prime values")

    if current["job"] and current["job"]["kind"] == "ecm":
        job = current["job"]
        if _chain_job_supported(job, config):
            if config.ecm_chain_family == "auto":
                from .ecm.chains import verify_progress

                verify_progress(job, config.backend, verifier)
            else:
                from .ecm.chain_options import verify_progress

                verify_progress(
                    job, config.backend, verifier, config.ecm_chain_family
                )

    if (
        current["job"]
        and current["job"]["kind"] == "ecm"
        and (
            config.ecm_pair_distance is not None
            or config.ecm_pair_wheel is not None
        )
    ):
        from .ecm.paired import verify_progress

        verify_progress(current["job"], config, verifier)


@decode_checkpoint
def _unpack(checkpoint, config):
    """Reject corrupt, incompatible, oversized, or inconsistent snapshots."""
    try:
        encoded = _canonical(checkpoint["payload"])
        payload = json.loads(encoded)
        overhead = checkpoint["serialization_overhead"]
        if len(overhead) != 2 or any(
            isinstance(value, bool)
            or not isinstance(value, (int, float))
            or not math.isfinite(value)
            or value < 0
            for value in overhead
        ):
            raise ValueError("invalid serialization resource metadata")

        if (
            hashlib.sha256(_canonical(overhead).encode()).hexdigest()
            != (checkpoint["overhead_sha256"])
        ):
            raise ValueError("serialization overhead checksum mismatch")

        if (
            hashlib.sha256(encoded.encode()).hexdigest()
            != checkpoint["sha256"]
        ):
            raise ValueError("checkpoint checksum mismatch")

        if payload["version"] == NATIVE_QS_CHECKPOINT_VERSION:
            base_version = payload.get("qs_portfolio_version")
            receipt = payload.get("state", {}).get("qs_execution")
            if (
                type(base_version) is not int
                or not 2 <= base_version <= AUTOMATIC_NATIVE_CHECKPOINT_VERSION
                or type(receipt) is not dict
                or receipt.get("backend")
                not in ("native-siqs-neon", "native-siqs-scalar")
                or receipt.get("status")
                not in ("factored", "exhausted", "cancelled")
            ):
                raise ValueError("invalid native SIQS trial envelope")
            payload["version"] = base_version
        elif "qs_portfolio_version" in payload or (
            isinstance(payload.get("state"), dict)
            and "qs_execution" in payload["state"]
        ):
            raise ValueError("native SIQS trial requires version 15")

        if payload["version"] == AUTOMATIC_NATIVE_CHECKPOINT_VERSION:
            base_version = payload.get("portfolio_version")
            if (
                type(base_version) is not int
                or not 2 <= base_version <= ALLOCATION_CHECKPOINT_VERSION
                or config.ecm_kernel != "auto-full"
                or not isinstance(payload.get("state"), dict)
            ):
                raise ValueError("invalid whole-native automatic envelope")
            payload["version"] = base_version
        elif payload["version"] == AUTOMATIC_CHECKPOINT_VERSION:
            base_version = payload.get("portfolio_version")
            if (
                type(base_version) is not int
                or not 2 <= base_version <= ALLOCATION_CHECKPOINT_VERSION
                or not isinstance(payload.get("state"), dict)
                or "ecm_auto" not in payload["state"]
                or "ecm_worker_identity" not in payload["state"]
            ):
                raise ValueError("invalid automatic checkpoint envelope")
            payload["version"] = base_version
        elif "portfolio_version" in payload or (
            isinstance(payload.get("state"), dict)
            and "ecm_auto" in payload["state"]
        ):
            raise ValueError("automatic checkpoint requires version 13")

        policy = payload.get("primality", utils.LEGACY_PRIMALITY_POLICY)
        if policy not in (
            utils.PRIMALITY_POLICY,
            utils.LEGACY_PRIMALITY_POLICY,
        ):
            raise ValueError("incompatible primality policy")

        expected_config = json.loads(_canonical(asdict(config)))
        if config.ecm_kernel == "python":
            expected_config.pop("ecm_kernel")
        expected_packet = None
        if config.ecm_kernel not in ("python", "auto-full"):
            from .ecm.native_packet import source_identity

            expected_packet = source_identity()
        if payload.get("native_packet") != expected_packet:
            raise ValueError("incompatible native ECM packet identity")
        if (
            config.siqs is not None
            and config.siqs.solve_policy == "window"
            and "solve_policy" not in (payload["config"].get("siqs") or {})
        ):
            expected_config["siqs"].pop("solve_policy")
        legacy = config.sss is None and (
            payload["version"] == 3
            or (payload["version"] == 2 and config.siqs is None)
        )
        if payload["version"] != ALLOCATION_CHECKPOINT_VERSION:
            if config.allocation is None:
                expected_config.pop("allocation")
            if (
                config.ecm_chain_family == "auto"
                or config.ecm_chain_mode == "off"
            ):
                expected_config.pop("ecm_chain_family")
            if config.ecm_chain_mode == "off":
                expected_config.pop("ecm_chain_mode")
                expected_config.pop("ecm_chain_bytes")
            if _legacy_pm1(config) and payload["version"] < 9:
                expected_config.pop("pm1_gap_mode")
                expected_config.pop("pm1_chunk_size")
            if config.ecm_pair_distance is None:
                expected_config.pop("ecm_pair_distance")
            if config.ecm_pair_wheel is None:
                expected_config.pop("ecm_pair_wheel")
            if not config.ecm_program_bytes and (
                "ecm_program_bytes" not in payload["config"]
            ):
                expected_config.pop("ecm_program_bytes")
            legacy = config.sss is None and (
                payload["version"] == 3
                or (payload["version"] == 2 and config.siqs is None)
            )
            if legacy and "sss" not in payload["config"]:
                expected_config.pop("sss")
            if payload["version"] == 2 and legacy:
                expected_config.pop("siqs")
            if payload["version"] < 6 and "backend" not in payload["config"]:
                expected_config.pop("backend")
                for name in ("siqs", "sss"):
                    if expected_config.get(name) is not None:
                        expected_config[name].pop("backend", None)

        if (
            type(payload["version"]) is not int
            or payload["version"]
            not in (
                2,
                3,
                4,
                5,
                6,
                7,
                8,
                9,
                CHECKPOINT_VERSION,
                OPTIONAL_CHAIN_CHECKPOINT_VERSION,
                ALLOCATION_CHECKPOINT_VERSION,
            )
            or (payload["version"] < 9 and not _legacy_pm1(config))
            or (payload["version"] < 10 and config.ecm_chain_mode != "off")
            or (payload["version"] == 10 and config.ecm_chain_mode == "off")
            or (
                payload["version"] < 11
                and config.ecm_chain_mode != "off"
                and config.ecm_chain_family != "auto"
            )
            or (
                payload["version"] == 11
                and (
                    config.ecm_chain_mode == "off"
                    or config.ecm_chain_family == "auto"
                )
            )
            or (
                payload.get("allocation")
                != (
                    ALLOCATION_VERSION
                    if config.allocation is not None
                    else None
                )
            )
            or (
                (payload["version"] == ALLOCATION_CHECKPOINT_VERSION)
                != (config.allocation is not None)
            )
            or payload.get("chains") != _chain_policy(config)
            or (payload["version"] < 8 and config.ecm_pair_wheel is not None)
            or (
                payload["version"] < 7 and config.ecm_pair_distance is not None
            )
            or (payload["version"] in (2, 3) and not legacy)
            or (payload["version"] < 5 and config.ecm_program_bytes != 0)
            or (payload["version"] < 5 and config.backend != "python-int")
            or (
                payload["version"] == 5
                and "backend" in payload["config"]
                and config.ecm_program_bytes != 0
            )
            or payload["schedule"]
            != (
                WHEEL_VERSION
                if config.ecm_pair_wheel is not None
                else PAIRED_VERSION
                if config.ecm_pair_distance is not None
                else PROGRAM_VERSION
                if config.ecm_program_bytes
                else SCHEDULE_VERSION
            )
            or payload["backend"]
            != arithmetic.get_backend(config.backend).identity
            or payload["config"] != expected_config
        ):
            raise ValueError("incompatible checkpoint metadata")

        state = payload["state"]
        from .ecm.execution_identity import validate_history

        validate_history(state)
        utils.require_integer(payload["work_used"], "work_used", 0)
        for name in ("wall_used", "cpu_used"):
            value = payload[name]
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError("invalid checkpoint resource metadata")
            if not math.isfinite(value) or value < 0:
                raise ValueError("invalid checkpoint resource metadata")

        payload["wall_used"] += overhead[0]
        payload["cpu_used"] += overhead[1]
        utils.require_integer(state["original"])
        if not state["original"] or abs(state["original"]).bit_length() > (
            config.max_input_bits
        ):
            raise ValueError("checkpoint input exceeds configured limit")
        if (
            max(
                len(state[name])
                for name in (
                    "factors",
                    "remaining",
                    "pending",
                    "classifications",
                )
            )
            > config.max_input_bits
        ):
            raise ValueError("checkpoint exceeds input-derived storage limit")

        for value, certainty in state["classifications"].items():
            n = int(value)
            utils.require_integer(n, "classified cofactor", 2)
            if n > abs(state["original"]):
                raise ValueError("classification belongs to another modulus")
            classification = utils.Primality(certainty)
            if classification is not utils.Primality.COMPOSITE:
                actual = utils.classify_prime(
                    n, tolerance=config.primality_rounds, rng=random.Random(0)
                )
                if actual is utils.Primality.COMPOSITE or (
                    classification is utils.Primality.PROVEN
                    and (
                        actual is not utils.Primality.PROVEN
                        or _classification_bases(n, policy) is None
                    )
                ):
                    raise ValueError("invalid cached primality evidence")

        for value, (multiplicity, certainty) in state["factors"].items():
            utils.require_integer(int(value), "factor", 2)
            utils.require_integer(multiplicity, "multiplicity", 1)
            if int(value) > abs(state["original"]) or multiplicity > (
                config.max_input_bits
            ):
                raise ValueError("checkpoint multiplicity exceeds input cap")
            if utils.Primality(certainty) is utils.Primality.COMPOSITE:
                raise ValueError("composite recorded as terminal factor")
            actual = utils.classify_prime(
                int(value),
                tolerance=config.primality_rounds,
                rng=random.Random(0),
            )
            if actual is utils.Primality.COMPOSITE or (
                certainty == utils.Primality.PROVEN.value
                and (
                    actual is not utils.Primality.PROVEN
                    or _classification_bases(int(value), policy) is None
                )
            ):
                raise ValueError(
                    "checkpoint contains invalid primality evidence"
                )

        for value, multiplicity in state["pending"]:
            utils.require_integer(value, "cofactor", 2)
            utils.require_integer(multiplicity, "multiplicity", 1)
            if (
                value > abs(state["original"])
                or multiplicity > config.max_input_bits
            ):
                raise ValueError("checkpoint multiplicity exceeds input cap")

        for value in state["remaining"]:
            utils.require_integer(value, "cofactor", 2)
            if value > abs(state["original"]):
                raise ValueError("checkpoint cofactor exceeds its input")
        current = state["current"]
        if current:
            utils.require_integer(current["n"], "cofactor", 2)
            utils.require_integer(current["mult"], "multiplicity", 1)
            if current["n"] > abs(state["original"]):
                raise ValueError("checkpoint cofactor exceeds its input")
            if current["mult"] > config.max_input_bits or current[
                "stage"
            ] not in (
                "twos",
                "classify",
                "trial",
                "powers",
                "fermat",
                "rho",
                "pm1",
                "ecm",
                "siqs",
                "sss",
            ):
                raise ValueError("invalid current-cofactor metadata")

        if config.allocation is not None:
            if state.get("stop_reason") not in (None, "pretest_exhausted"):
                raise ValueError("invalid allocation stop reason")
            if current:
                if "fallback_admitted" in current and (
                    type(current["fallback_admitted"]) is not bool
                    or current["stage"] not in ("siqs", "sss")
                ):
                    raise ValueError("invalid fallback admission metadata")
                if "pending_handoff" in current and (
                    current["stage"] not in ("powers", "fermat")
                    or current["pending_handoff"]
                    not in (
                        "pretest_work",
                        "pretest_wall",
                        "pretest_cpu",
                        "reserved_work",
                        "reserved_wall",
                        "reserved_cpu",
                    )
                ):
                    raise ValueError("invalid pending handoff metadata")

        if (
            current
            and "worker_checkpoint" in current
            and (
                not isinstance(state.get("ecm_worker_identity"), str)
                or current["stage"] != "ecm"
                or current["job"] is not None
            )
        ):
            raise ValueError("unbound ECM worker progress")

        if current and "direct_siqs_ecm" in current:
            from .ecm.reference_native import pre_siqs

            saved = current["direct_siqs_ecm"]
            if (
                config.allocation is None
                or config.allocation.mode not in DIRECT_SIQS_ECM_MODES
                or "ecm_auto" not in state
                or current["stage"] != "siqs"
                or current["job"] is not None
                or not pre_siqs.matches(
                    current["n"], state["original"], current["mult"], config
                )
                or (
                    saved is not True
                    and (
                        not pre_siqs.is_checkpoint(
                            saved, config.allocation.mode
                        )
                        or "siqs_seed" in current
                    )
                )
            ):
                raise ValueError("unbound direct-SIQS ECM progress")

        if current and "ecm_serial" in current:
            if (
                current["ecm_serial"] is not True
                or not isinstance(state.get("ecm_worker_identity"), str)
                or "worker_checkpoint" in current
                or current["stage"] not in ("ecm", "siqs", "sss")
            ):
                raise ValueError("invalid incumbent ECM selection progress")

        if current and current["job"] and current["job"]["n"] != current["n"]:
            raise ValueError("candidate modulus disagrees with parent")
        if current:
            if current["stage"] == "siqs":
                if current["job"] is not None or (
                    config.siqs is None
                    and not _off_anchor_siqs_child(state, config)
                ):
                    raise ValueError("incompatible SIQS dispatcher progress")
                utils.require_integer(
                    current["siqs_start_work"], "SIQS work start", 0
                )
            elif current["stage"] == "sss":
                if config.sss is None or current["job"] is not None:
                    raise ValueError("incompatible SSS dispatcher progress")
                utils.require_integer(
                    current["sss_start_work"], "SSS work start", 0
                )
            else:
                _verify_progress(current, config, policy)

        # Validate reconstruction after checking integer exponent bounds.
        _result(state)
        generator = random.Random()
        if payload["rng"] is not None:
            generator.setstate(_tuples(payload["rng"]))
    except (KeyError, TypeError, AttributeError, IndexError) as error:
        raise ValueError("malformed checkpoint") from error

    payload["primality"] = policy
    return payload, generator


def _promote_state(state, name):
    """Restore only arithmetic state; counters, cursors and RNG stay native."""
    backend = arithmetic.get_backend(name)
    state["pending"] = [
        [backend.integer(n), mult] for n, mult in state["pending"]
    ]
    state["remaining"] = [backend.integer(n) for n in state["remaining"]]
    current = state["current"]
    if current is not None:
        current["n"] = backend.integer(current["n"])
        if current.get("prime_job"):
            witness = current["prime_job"]
            witness["d"] = backend.integer(witness["d"])
        if current.get("job"):
            from .execution.stage_jobs import promote_job

            promote_job(current["job"], backend)


@removed_arguments(("ecm_memory_bytes",))
@accounted_entry
def factorize_bounded(
    n,
    *,
    seed=0,
    config=None,
    budget=None,
    checkpoint=None,
    stop_after_split=False,
    ecm_executor="auto",
    qs_workers="auto",
    qs_pool=None,
    qs_kernel="auto",
):
    """Factor with automatic ECM and selected QS; None forces serial QS.

    Automatically created contexts are closed before returning or raising.
    Explicit contexts remain borrowed. Omitted budgets/memory receive finite
    parallel-capable grants; explicit allowances and legacy checkpoints win.
    """
    if checkpoint is not None:
        require_resource_version(checkpoint)
    options = dict(
        seed=seed,
        config=config,
        budget=budget,
        checkpoint=checkpoint,
        stop_after_split=stop_after_split,
        qs_workers=qs_workers,
        qs_pool=qs_pool,
        qs_kernel=qs_kernel,
    )
    if isinstance(ecm_executor, str):
        if ecm_executor != "auto":
            raise ValueError("ECM executor must be auto, None or a context")
        from .ecm.auto import AutomaticECMOwner

        with AutomaticECMOwner(seed=seed) as owner:
            return _factorize_bounded(
                n, ecm_executor=owner, _owned_ecm=True, **options
            )
    from .ecm.auto import AutomaticECMOwner

    if isinstance(ecm_executor, AutomaticECMOwner):
        return _factorize_bounded(
            n, ecm_executor=ecm_executor, _automatic_ecm=True, **options
        )
    return _factorize_bounded(n, ecm_executor=ecm_executor, **options)


def _factorize_bounded(
    n,
    *,
    seed=0,
    config=None,
    budget=None,
    checkpoint=None,
    stop_after_split=False,
    ecm_executor=None,
    _owned_ecm=False,
    _automatic_ecm=False,
    qs_workers=None,
    qs_pool=None,
    qs_kernel="auto",
):
    """Factor under one budget, retaining exact state on pause/exhaustion.

    Resume with the same config and a Budget whose total allowances include
    consumed resources. Increasing an allowance explicitly grants extra work.
    Cancellation never removes a cofactor. Exhausted ECM schedules reach
    optional SIQS/SSS under the same allowance when configured.
    stop_after_split stops when a proper divisor is exposed, retaining children
    for a later full-factorization resume under the identical configuration.
    """
    utils.require_integer(n)
    if n == 0:
        raise ValueError("zero has no finite prime factorization")
    if type(stop_after_split) is not bool:
        raise TypeError("stop_after_split must be Boolean")
    if qs_kernel not in ("auto", "python"):
        raise ValueError("QS kernel must be auto or python")
    automatic_qs = isinstance(qs_workers, str) and qs_workers == "auto"
    if qs_workers is not None and not automatic_qs:
        from .qs.current_parallel import QSWorkerConfig

        if not isinstance(qs_workers, QSWorkerConfig):
            raise TypeError("qs_workers must be a QSWorkerConfig")
    elif qs_pool is not None:
        raise ValueError("qs_pool requires explicit qs_workers")
    own_qs_pool = (
        qs_workers is not None and not automatic_qs and qs_pool is None
    )
    if config is None:
        # A resume retains the saved p-1 executor; fresh calls use the accepted
        # default. Other configuration still has to match the snapshot.
        saved_config = {}
        if checkpoint is not None:
            try:
                saved_config = checkpoint["payload"]["config"]
                if type(saved_config) is not dict:
                    raise ValueError("malformed checkpoint config")
            except (KeyError, TypeError) as error:
                raise ValueError("malformed checkpoint") from error
        resume_options = {}
        if checkpoint is not None:
            resume_options = {
                "ecm_chain_mode": saved_config.get("ecm_chain_mode", "off"),
                "ecm_chain_family": saved_config.get(
                    "ecm_chain_family", "auto"
                ),
                "ecm_chain_bytes": saved_config.get("ecm_chain_bytes", 0),
                "ecm_program_bytes": saved_config.get("ecm_program_bytes", 0),
                "ecm_kernel": saved_config.get("ecm_kernel", "python"),
                "ecm_tiers": saved_config.get(
                    "ecm_tiers", ((constants.ECM_B1, constants.ECM_B2, 32),)
                ),
            }
        if (
            saved_config.get("allocation") is not None
            or saved_config.get("siqs") is not None
        ):
            saved_config = dict(saved_config)
            if saved_config.get("allocation") is not None:
                saved_config["allocation"] = ECMAllocation(
                    **saved_config["allocation"]
                )
            if saved_config.get("siqs") is not None:
                saved_config["siqs"] = _decode_siqs_config(
                    saved_config["siqs"]
                )
            if saved_config.get("sss") is not None:
                from .qs import SieveConfig

                values = dict(saved_config["sss"])
                values["collector"] = SieveConfig(**values["collector"])
                saved_config["sss"] = _relation_type("SSSConfig")(**values)
            config = PortfolioConfig(**saved_config)
        else:
            config = PortfolioConfig(
                **resume_options,
                siqs=None if checkpoint is not None else _AUTO_SIQS,
                pm1_gap_mode=saved_config.get("pm1_gap_mode", "cached")
                if checkpoint is not None
                else "recurrence",
                pm1_chunk_size=saved_config.get("pm1_chunk_size")
                if checkpoint is not None
                else 64,
            )
    automatic_memory = config._automatic_memory
    if checkpoint is not None:
        try:
            _owned_ecm and ("ecm_auto" in checkpoint["payload"]["state"])
        except (KeyError, TypeError) as error:
            raise ValueError("malformed checkpoint") from error
    if budget is None:
        budget = Budget()
    if abs(n).bit_length() > config.max_input_bits:
        raise ValueError("input exceeds max_input_bits")
    if checkpoint is None:
        config = config.for_input(n)
    elif config._automatic_ecm_tiers:
        # An omitted tier setting means retain the checkpoint's exact plan,
        # including legacy fixed32; explicit tier conflicts still reject.
        try:
            tiers = checkpoint["payload"]["config"]["ecm_tiers"]
        except (KeyError, TypeError) as error:
            raise ValueError("malformed checkpoint") from error
        config = replace(config, ecm_tiers=tiers)

    requested_kernel = config.ecm_kernel
    if (
        config.allocation is not None
        and config.allocation.mode in ROOT_WITH_SIZED_CHILD_PRETEST_MODES
    ):
        from .ecm.reference_native.executor import ReferenceECMExecutor

        if not isinstance(ecm_executor, ReferenceECMExecutor):
            raise ValueError(
                "sized child pretest requires a reference ECM executor"
            )
    wide_100_descendant = (
        config.allocation is not None
        and config.allocation.mode in WIDE_100_DESCENDANT_MODES
    )
    if wide_100_descendant:
        from .ecm.reference_native.executor import ReferenceECMExecutor

        if not isinstance(ecm_executor, ReferenceECMExecutor) or (
            ecm_executor.identity
            != ReferenceECMExecutor(
                seed=ecm_executor.seed, workers=4, stage_one="prac-arm64"
            ).identity
        ):
            raise ValueError(
                "wide 100-digit pretest requires the four-worker PRAC executor"
            )
    if (
        config.allocation is not None
        and config.allocation.mode in LATE_CHILD_REFERENCE_ECM_MODES
        and (
            not (_owned_ecm or _automatic_ecm)
            or requested_kernel != "auto-full"
            or config.ecm_pair_distance is not None
            or config.ecm_pair_wheel is not None
            or config.ecm_chain_family != "auto"
        )
    ):
        raise ValueError(
            "late child reference ECM requires the automatic whole-native "
            "owner and its standard ECM geometry"
        )
    if (
        config.ecm_kernel == "auto-full"
        and ecm_executor is not None
        and not (_owned_ecm or _automatic_ecm)
    ):
        from .ecm.auto import AutomaticECMOwner

        if not isinstance(ecm_executor, AutomaticECMOwner):
            # An explicit process owner keeps Python workers. A supplied native
            # owner keeps its explicit topology and whole-native execution.
            native_module = sys.modules.get(
                __package__ + ".execution.ecm_native"
            )
            native = native_module is not None and isinstance(
                ecm_executor, native_module.NativeECMExecutor
            )
            config = replace(
                config, ecm_kernel="c-gmp-full" if native else "python"
            )

    if checkpoint is None:
        if budget.used or budget.prior_wall or budget.prior_cpu:
            raise ValueError("a fresh run requires an unused budget")
        generator = utils.resolve_rng(seed)
        policy = utils.PRIMALITY_POLICY
        state = {
            "original": n,
            "pending": [[abs(n), 1]] if abs(n) > 1 else [],
            "current": None,
            "factors": {},
            "remaining": [],
            "classifications": {},
            "events": [],
            "dropped_events": 0,
            "stage_seconds": {},
            "context_ready": False,
        }
    else:
        payload, generator = _unpack(checkpoint, config)
        policy = payload["primality"]
        state = payload["state"]
        if state["original"] != n:
            raise ValueError("checkpoint belongs to another input")
        budget.restore_charges(
            work=payload["work_used"],
            wall=payload["wall_used"],
            cpu=payload["cpu_used"],
        )

    if _owned_ecm or _automatic_ecm:
        if checkpoint is not None and "ecm_auto" not in state:
            # Legacy serial/custom checkpoints never adopt a new stream.
            ecm_executor = None
        else:
            ecm_executor.configure(
                config,
                generator,
                state.get("ecm_auto"),
                automatic_memory=automatic_memory,
                retained_intent=not _owned_ecm,
            )
            state["ecm_auto"] = ecm_executor.header
    state.setdefault("ecm_requested", requested_kernel)

    # Opt-in search semantics never impersonate the incumbent RNG/checkpoint.
    saved_executor = state.get("ecm_worker_identity")
    supplied_executor = None if ecm_executor is None else ecm_executor.identity
    if checkpoint is not None and saved_executor != supplied_executor:
        raise ValueError(
            "ECM worker checkpoint requires its original executor/rule"
        )
    if ecm_executor is not None:
        state["ecm_worker_identity"] = supplied_executor

    _promote_state(state, config.backend)

    if automatic_qs:
        if checkpoint is not None:
            # A saved serial call stays serial; a saved process call retains
            # its exact recipe even if automatic routing changes later.
            saved_workers = state.get("qs_workers")
            if saved_workers is None or not state.get(
                "qs_workers_auto", False
            ):
                qs_workers = None
            else:
                from .qs.current_parallel import QSWorkerConfig

                qs_workers = QSWorkerConfig(**saved_workers)
        elif config.siqs is not None:
            from .qs.production_policy import default_qs_workers, qs_recipe

            qs_workers = default_qs_workers(n, config.siqs)
            if qs_workers is not None:
                state["qs_workers_auto"] = True
                recipe = qs_recipe(n)
                state["qs_routing"] = dict(
                    policy="a7a-Y0",
                    anchor=recipe.anchor,
                    extrapolated=recipe.extrapolated,
                )
        else:
            qs_workers = None
    worker_marker = qs_workers.record() if qs_workers is not None else None
    if checkpoint is not None and state.get("qs_workers") != worker_marker:
        raise ValueError("resume QS worker settings changed")
    if worker_marker is not None:
        state["qs_workers"] = worker_marker
    effective_qs_workers = qs_workers
    automatic_native_qs = (
        qs_kernel == "auto" and automatic_qs and qs_pool is None
    )
    native_qs = automatic_native_qs and checkpoint is None
    direct_siqs_ecm = (
        config.allocation is not None
        and config.allocation.mode in DIRECT_SIQS_ECM_MODES
    )
    resume_native_qs = (
        checkpoint is not None
        and automatic_native_qs
        and config.allocation is not None
        and (
            wide_100_descendant
            or config.allocation.mode in DIRECT_SIQS_ECM_SUYAMA_SUFFIX_MODES
        )
    )
    # An already active ECM stage has paid against its earlier allowance.
    # Recreate the relative pretest only for untouched stages and descendants.
    restored = state["current"] if resume_native_qs else None
    active_ecm = (
        restored
        if restored
        and restored["stage"] == "ecm"
        and (not wide_100_descendant or "worker_checkpoint" in restored)
        else None
    )
    if (
        wide_100_descendant
        and restored
        and restored["stage"] == "siqs"
        and state.get("qs_execution", {}).get("collection_discarded")
    ):
        raise ValueError("cannot resume a discarded native SIQS collection")
    qs_execution = dict(backend="not-engaged", reason="SIQS-not-reached")

    reason = "exhausted"
    siqs_runtime = {}
    allocation = config.allocation
    native_pretest = None
    if allocation is not None and allocation.mode in (
        "native-siqs-pretest",
        *NATIVE_CHILD_PRETEST_MODES,
        *_OFF_ANCHOR_PRETEST_MODES,
    ):
        optional_budget = budget
        if allocation.mode in _OFF_ANCHOR_PRETEST_MODES:
            enable_pretest = config._off_anchor_siqs
        else:
            enable_pretest = config.siqs is not None
        if (native_qs or resume_native_qs) and enable_pretest:
            from .execution.native_qs_pretest import NativeSIQSPretest

            native_pretest = NativeSIQSPretest(allocation, original=n)
    elif allocation is not None:
        optional_budget = PretestBudget(
            budget, allocation, fallback=bool(config.siqs or config.sss)
        )
    else:
        optional_budget = budget

    context = programs = None
    owned_qs_pool = None
    try:
        budget.consume(0)
        if checkpoint is not None and config.ecm_kernel == "auto-full":
            from .ecm.native_admission import verify_saved_builds

            verify_saved_builds(
                state.get("ecm_execution", {}).get("jobs", ()), budget
            )
        if checkpoint is not None and config.allocation is not None:
            # Verification has already reconstructed the bounded snapshot.
            # Charge its bytes on the shared ledger even if pretesting stops;
            # actual verification/decoding time is included by Budget's clock.
            budget.consume(len(_canonical(checkpoint["payload"]).encode()))
        context = programs = None
        if config.allocation is None:
            context, programs = _execution_context(state, config, budget)
        if checkpoint is not None and state["current"] is not None:
            try:
                job = state["current"].get("job")
                restore_budget = budget
                if config.allocation is not None and job is not None:
                    restore_budget = optional_budget
                if job is not None and _chain_job_supported(job, config):
                    # Bounded schedule/coordinate reconstruction was checked by
                    # unpack; a refused continuation must still pay that work.
                    restore_budget.consume(
                        2000 + job["n"].bit_length() + len(job["powers"])
                    )
                if (
                    job is not None
                    and job["kind"] == "pm1"
                    and not _legacy_pm1(config)
                ):
                    from .pm1.gaps import verify_powers

                    verify_powers(job, restore_budget, config.pm1_gap_mode)
            except HandoffRequiredError as error:
                _handoff(state, config, budget, str(error))
        while state["pending"] or state["current"] is not None:
            stage = (
                state["current"]["stage"] if state["current"] else "dispatch"
            )
            started = time.perf_counter()
            optional = stage in (
                "trial",
                "fermat",
                "rho",
                "pm1",
                "ecm",
            )
            ledger = budget
            if optional and config.allocation is not None:
                ledger = optional_budget
            try:
                current = state["current"]
                if (
                    current is not None
                    and current.get("pending_handoff")
                    and stage == "fermat"
                ):
                    _handoff(state, config, budget, current["pending_handoff"])
                    continue
                if optional and native_pretest and current is not active_ecm:
                    ledger, selected = native_pretest.for_stage(
                        stage, current, config, budget
                    )
                    if selected is not None:
                        _event(
                            state,
                            config,
                            stage="ecm_pretest",
                            n=current["n"],
                            outcome=selected,
                        )
                if ledger is not budget:
                    ledger.consume(0)
                if context is None and stage in ("trial", "pm1", "ecm"):
                    context, programs = _execution_context(
                        state, config, ledger
                    )
                if stage == "siqs" and _off_anchor_siqs_child(state, config):
                    # Quiesce owned ECM before either relation engine starts.
                    # Borrowed executors still own their own lifetimes.
                    _close_execution_context(programs or context)
                    context = programs = None
                    if _owned_ecm and ecm_executor is not None:
                        ecm_executor.release_for_siqs(budget)
                native_done = False
                if stage == "siqs":
                    # Keep the new opt-in allocation on its native route
                    # after a checkpoint, including newly split descendants.
                    # A paid SIQS seed already owns its relation engine.
                    native_at_boundary = native_qs or (
                        resume_native_qs and "siqs_seed" not in current
                    )
                    if direct_siqs_ecm:
                        saved = current.get("direct_siqs_ecm")
                        # Resume before native SIQS only if its one-shot trial
                        # has never taken the target's seed.
                        native_at_boundary = native_at_boundary or (
                            automatic_native_qs
                            and saved is not None
                            and "siqs_seed" not in current
                        )
                        if saved is not True and (
                            native_at_boundary or saved is not None
                        ):
                            from .ecm.reference_native import pre_siqs

                            if pre_siqs.matches(
                                current["n"],
                                state["original"],
                                current["mult"],
                                config,
                            ):
                                native_done = _advance_direct_siqs_ecm(
                                    state, config, budget, siqs_runtime
                                )
                    if not native_done:
                        if native_at_boundary:
                            native_done = _advance_native_qs(
                                state,
                                config,
                                budget,
                                generator,
                                siqs_runtime,
                                qs_execution,
                            )
                        else:
                            qs_execution.update(
                                backend="python",
                                reason="checkpoint"
                                if checkpoint is not None
                                else "explicit-python",
                            )
                if (
                    not native_done
                    and stage == "siqs"
                    and own_qs_pool
                    and qs_pool is None
                ):
                    from .qs.parallel import CollectionPool

                    owned_qs_pool = CollectionPool(
                        effective_qs_workers.mode, effective_qs_workers.workers
                    )
                    qs_pool = owned_qs_pool
                if not native_done:
                    _advance(
                        state,
                        config,
                        ledger,
                        context,
                        generator,
                        siqs_runtime,
                        programs,
                        policy,
                        ecm_executor,
                        qs_workers=effective_qs_workers,
                        qs_pool=qs_pool,
                    )
            except HandoffRequiredError as error:
                # Any retained chunk is already atomic and charged. Do not
                # retry a partial curve after the one-way fallback transition.
                _handoff(state, config, budget, str(error))
            state["stage_seconds"][stage] = (
                state["stage_seconds"].get(stage, 0)
                + time.perf_counter()
                - started
            )
            if stop_after_split:
                partial = _result(state)
                values = [factor.value for factor in partial.factors]
                values.extend(partial.remaining)
                if any(utils.valid_divisor(value, abs(n)) for value in values):
                    reason = "factor_found"
                    break
    except BudgetExhaustedError as error:
        reason = str(error)
    finally:
        _close_execution_context(programs or context)
        if owned_qs_pool is not None:
            owned_qs_pool.close(budget=budget)

    result = _result(state)
    if result.complete:
        reason = "complete"
    elif reason == "exhausted":
        reason = state.get("stop_reason", reason)
    # Live fallback state must reach the parent snapshot before packing.
    if siqs_runtime.get("job") is not None:
        stage = state["current"]["stage"]
        state["current"][stage + "_checkpoint"] = siqs_runtime[
            "job"
        ].checkpoint()

    if _owned_ecm and ecm_executor is not None:
        # Include owned-pool shutdown in the final clocks/checkpoint. The outer
        # owner also closes on exceptions before result construction finishes.
        ecm_executor.close()
    snapshot = _pack(state, config, budget, generator, policy)
    from .ecm.execution_identity import summary

    return PortfolioRun(
        result,
        reason,
        budget.used,
        budget.wall_used,
        budget.cpu_used,
        arithmetic.canonical(tuple(state["events"])),
        state["dropped_events"],
        snapshot,
        budget.stop,
        summary(state, state["ecm_requested"]),
        qs_execution,
    )


# Explicit star imports retain the same public relation aliases as before.
__all__ = [name for name in globals() if not name.startswith("_")] + sorted(
    _LAZY_RELATION_EXPORTS
)
