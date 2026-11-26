"""Public explicit native SIQS execution with frozen recipes and resources."""

import json
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from ...common import utils
from ...execution.budget import Budget, BudgetExhaustedError
from ...execution.resources import accounted_entry, active_owner
from ...factor import FactorizationResult, PrimeFactor
from . import NativeSIQS
from .recipes import BUILD_ROOT, select_recipe, validate_manifest


@dataclass(frozen=True)
class NativeSIQSRun:
    """A reconstructed result and the actual native recipe/build identity."""

    result: FactorizationResult
    status: str
    recipe: str
    backend: str
    build: dict
    config: object
    stats: dict
    resource_stop: object = None


def _factorization(n, native):
    if not native.factors:
        return FactorizationResult(n, -1 if n < 0 else 1, (), (abs(n),))
    factors = tuple(native.factors)
    if (
        len(factors) != 2
        or len(native.certainty) != 2
        or factors[0] * factors[1] != abs(n)
        or any(type(p) is not int or not 1 < p < abs(n) for p in factors)
    ):
        raise ValueError("native SIQS returned an invalid factor pair")
    labels = {
        "probable-prime": utils.Primality.PROBABLE,
        "proven-prime": utils.Primality.PROVEN,
    }
    counts, remaining = Counter(), []
    for factor, label in zip(factors, native.certainty):
        if label == "unresolved":
            remaining.append(factor)
        elif label in labels:
            counts[(factor, labels[label])] += 1
        else:
            raise ValueError("native SIQS returned an unknown certainty label")
    terms = tuple(
        PrimeFactor(p, exponent, label)
        for (p, label), exponent in sorted(counts.items())
    )
    return FactorizationResult(
        n, -1 if n < 0 else 1, terms, tuple(sorted(remaining))
    )


@accounted_entry
def _run(n, *, build_root, threads, seed, budget):
    utils.require_integer(n, "n")
    selected = select_recipe(abs(n), threads=threads, seed=seed)
    budget.consume(0)
    directory = Path(build_root or BUILD_ROOT) / selected.group
    path = directory / "manifest.json"
    if not path.is_file():
        raise RuntimeError(
            "selected native SIQS build is missing; "
            "run pypy3.11 -m v2.qs.native_siqs.build"
        )
    if path.stat().st_size > 65536:
        raise ValueError("native SIQS manifest exceeds its load envelope")
    validate_manifest(json.loads(path.read_text()), selected.group)
    resource_stop = None
    with NativeSIQS(
        abs(n), selected.config, build_directory=directory
    ) as owner:
        validate_manifest(owner.manifest, selected.group)
        build = dict(
            directory=str(directory.resolve()),
            library_sha256=owner.manifest["library_sha256"],
            source=owner.manifest["source"],
            compiler=owner.manifest["compiler"],
            selected_recipe=owner.manifest["selected_recipe"],
        )
        try:
            native = owner.run(budget=budget)
            result = _factorization(n, native)
            status, stats = native.status, native.stats
        except BudgetExhaustedError as error:
            # NativeSIQS.run has cancelled and joined the entire team. A
            # refused publication retains the complete unresolved input.
            result = FactorizationResult(n, -1 if n < 0 else 1, (), (abs(n),))
            status, stats = "cancelled", owner.snapshot()
            resource_stop = error.payload or {"reason": str(error)}
        backend = (
            "native-siqs-neon"
            if owner.manifest["neon"]
            else "native-siqs-scalar"
        )
    if resource_stop is None:
        budget.publication()
    return NativeSIQSRun(
        result,
        status,
        str(selected.digits),
        backend,
        build,
        selected.config,
        stats,
        resource_stop,
    )


def run(n, *, build_root=None, threads=10, seed=104729, budget=None):
    """Use a supplied/ambient budget, or a finite native-only default.

    Native cancelled/exhausted state is released rather than checkpointed.
    Existing Python checkpoints cannot be resumed by this interface.
    """
    if budget is None and active_owner() is None:
        budget = Budget(seconds=60, rss_bytes=8 * 2**30)
    return _run(
        n, build_root=build_root, threads=threads, seed=seed, budget=budget
    )
