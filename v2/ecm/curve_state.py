"""Versioned curve-package stage-one exports and direct ordinary-polynomial
continuation input.

The caller retains the export identity separately from transported JSON.
Checksums bind an issued export; they are not a cryptographic proof of an
untrusted party's factoring history. Only the actual producer issues
coverage.
"""

import hashlib
import json
import math
from dataclasses import dataclass
from importlib import import_module
from pathlib import Path

from ..execution.resources import RESOURCE_VERSION
from .curve_state_coverage import canonical, digest, verify_plan

VERSION = "f2-stage-one-export-v1"
MAX_DOCUMENT_BYTES = 64 * 2**20


def producer_source(budget, *, incurred=False):
    paths = [
        Path(__file__).with_name(name)
        for name in (
            "curve_state.py",
            "curve_state_coverage.py",
            "curve_state_capture.py",
        )
    ]
    charge = budget.record_incurred_work if incurred else budget.consume
    charge(64 + sum(path.stat().st_size for path in paths))
    value = hashlib.sha256()
    for path in paths:
        value.update(path.name.encode())
        value.update(path.read_bytes())
    return VERSION + "/" + value.hexdigest()


def build_identity(budget):
    """Check the current optional curve-package image without loading another
    backend.
    """
    from .native_packet import SOURCE

    directory = SOURCE / "build/curve_family"
    manifest_path = directory / "manifest.json"
    budget.consume(16384)
    manifest = json.loads(manifest_path.read_text())
    if (
        manifest.get("features") != {"curve_family": 1}
        or manifest.get("abi") != 1
    ):
        raise ValueError(
            "CURVE_FAMILY export requires the admitted feature build"
        )
    binding = manifest["abi_binding"]
    for path, expected in (
        (directory / "libfactor_ecm.dylib", manifest["library_sha256"]),
        (directory / binding["file"], binding["sha256"]),
        *((SOURCE / name, pin) for name, pin in manifest["source"].items()),
    ):
        budget.consume(path.stat().st_size + 64)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(
                "stale CURVE_FAMILY source/build for stage-one export"
            )
    return dict(
        library=manifest["library_sha256"],
        binding=binding["sha256"],
        source=digest(manifest["source"]),
        gmp=manifest["gmp_runtime"],
        capabilities={
            k: v for k, v in manifest.items() if k.startswith("curve_family_")
        },
    )


def _point(point, n, fields):
    if (
        type(point) is not list
        or len(point) != fields
        or any(type(value) is not int or not 0 <= value < n for value in point)
    ):
        raise ValueError("invalid canonical CURVE_FAMILY point")


def verify_coverage(coverage, budget):
    plan = coverage["plan"]
    verify_plan(plan, budget)
    if coverage["plan_identity"] != digest(plan):
        raise ValueError("coverage plan identity changed")
    events = coverage["events"]
    if type(events) is not list or len(events) > 100000:
        raise ValueError("invalid CURVE_FAMILY coverage transcript")
    prefix = residual = covered = 0
    for event in events:
        budget.consume(64)
        if event["before"] != [prefix, residual, covered]:
            raise ValueError("noncontiguous CURVE_FAMILY coverage")
        after = event["after"]
        if type(after) is not list or len(after) != 3:
            raise ValueError("invalid CURVE_FAMILY coverage position")
        a, b, c = after
        if any(type(v) is not int for v in after) or not (
            prefix <= a <= len(plan["prefix"])
            and residual <= b <= len(plan["residual"])
            and covered <= c <= len(plan["powers"])
        ):
            raise ValueError("coverage exceeds the actual scalar plan")
        if plan["package"] == "optimized-v4":
            if event["powers"] != plan["powers"][covered:c]:
                raise ValueError(
                    "v4 coverage skipped or repeated a prime power"
                )
        elif event["powers"]:
            raise ValueError(
                "v5 coverage must reference prefix/residual positions"
            )
        prefix, residual, covered = after
    if coverage["end"] != [prefix, residual, covered]:
        raise ValueError("final scalar coverage position changed")
    if coverage["trace_identity"] != digest(events):
        raise ValueError("CURVE_FAMILY scalar transcript changed")
    complete = (
        prefix == len(plan["prefix"]) and residual == len(plan["residual"])
        if plan["package"] == "exact-chains-v5"
        else covered == len(plan["powers"])
    )
    if coverage["complete"] and not complete:
        raise ValueError("stage-one lcm coverage is incomplete")


@dataclass(frozen=True)
class StageOneExport:
    """Immutable export with a separately retained transport identity."""

    document: str

    @property
    def identity(self):
        return hashlib.sha256(self.document.encode()).hexdigest()

    def to_dict(self, budget):
        budget.consume(len(self.document) + 64)
        return json.loads(self.document)

    def continuation_input(self, budget, *, point=None):
        state = load_export(self.to_dict(budget), self.identity, budget)
        data = json.loads(state.document)
        if data["status"] != "ready":
            raise ValueError(
                "terminal CURVE_FAMILY outcome is not a continuation point"
            )
        output = data["completed"]
        if output["model"] != "montgomery-xz":
            raise ValueError(
                "unsupported general-beta Hessian/cubic POLYNOMIAL state"
            )
        actual = output["point"]
        if point is not None:
            candidate = list(point)
            _point(candidate, data["n"], 2)
            x, z = candidate
            u, w = actual
            budget.consume(8)
            if math.gcd(z, data["n"]) != 1 or (x * w - u * z) % data["n"]:
                raise ValueError("new invocation point is not unit-equivalent")
            actual = candidate
        charges = data["charges"]["end"]
        budget.restore_charges(
            work=charges["work"], wall=charges["wall"], cpu=charges["cpu"]
        )
        return dict(
            n=data["n"],
            point=tuple(actual),
            a24=output["a24"],
            source_id=data["producer"]["source"],
            search_id=digest([self.identity, actual]),
        )


def load_export(data, expected_identity, budget):
    """Validate transport against the separately retained issued identity."""
    try:
        return _load_export(data, expected_identity, budget)
    except (KeyError, TypeError, IndexError, AttributeError) as error:
        raise ValueError("invalid CURVE_FAMILY export structure") from error


def _load_export(data, expected_identity, budget):
    budget.consume(64)
    if type(data) is not dict or set(data) != {
        "version",
        "resource_version",
        "producer",
        "package",
        "config",
        "n",
        "seed",
        "index",
        "parameter",
        "owner_identity",
        "search_identity",
        "job_seed",
        "original",
        "completed",
        "coverage",
        "programs",
        "status",
        "factor",
        "parts",
        "records_before",
        "charges",
        "native_entries",
        "continuation_entries",
        "resume",
    }:
        raise ValueError("invalid CURVE_FAMILY export schema")
    raw = canonical(data)
    budget.consume(len(raw))
    if len(raw) > MAX_DOCUMENT_BYTES or (
        type(expected_identity) is not str
        or hashlib.sha256(raw.encode()).hexdigest() != expected_identity
    ):
        raise ValueError("CURVE_FAMILY export identity/corruption refused")
    if (
        data.get("version") != VERSION
        or data.get("resource_version") != RESOURCE_VERSION
    ):
        raise ValueError("unsupported CURVE_FAMILY export version")
    n = data["n"]
    if type(n) is not int or n < 3 or not n % 2 or n.bit_length() > 512:
        raise ValueError("POLYNOMIAL requires an odd 3..512-bit modulus")
    from .curve_native import source_identity

    producer = data["producer"]
    if producer["source"] != producer_source(budget) or (
        producer["arithmetic"] != source_identity()
        or producer["backend"] != "native-gmp"
        or producer["build"] != build_identity(budget)
    ):
        raise ValueError("changed CURVE_FAMILY producer source/backend/build")
    from .curve_families import FAMILY_VERSION, SAMPLING_VERSION
    from .curve_native_optimized_search import NativeOptimizedSearch
    from .curve_native_search import NativeChainSearch

    search_type = {
        "exact-chains-v5": NativeChainSearch,
        "optimized-v4": NativeOptimizedSearch,
    }.get(data["package"])
    if search_type is None:
        raise ValueError("unsupported CURVE_FAMILY export package")
    config = search_type.config_type(**data["config"])
    if (
        config.backend != "python-int"
        or type(data["seed"]) is not int
        or not (
            0 <= data["seed"] < 2**256
            and type(data["index"]) is int
            and 0 <= data["index"] < config.attempts
        )
    ):
        raise ValueError("changed CURVE_FAMILY export recipe/attempt")
    base_identity = digest(
        [
            search_type.version,
            FAMILY_VERSION,
            SAMPLING_VERSION,
            RESOURCE_VERSION,
            n,
            data["seed"],
            data["config"],
            "python-int",
        ]
    )
    if data["owner_identity"] != digest(
        [base_identity, "native-gmp", producer["arithmetic"]]
    ):
        raise ValueError(
            "changed CURVE_FAMILY search configuration/source identity"
        )
    if data["status"] not in {
        "ready",
        "factor",
        "retry",
        "saturated",
        "low_order",
        "duplicate",
        "family_exhausted",
        "no_factor",
        "unavailable",
    }:
        raise ValueError("invalid CURVE_FAMILY terminal state")
    if type(data["native_entries"]) is not int or data["native_entries"] < 0:
        raise ValueError("invalid native CURVE_FAMILY entry evidence")
    if data["continuation_entries"] != 0:
        raise ValueError(
            "CURVE_FAMILY export has already executed continuation work"
        )
    verify_coverage(data["coverage"], budget)
    if data["config"]["stage"] != "stage_one" or (
        data["config"]["b1"] != data["coverage"]["plan"]["b1"]
        or data["config"]["b1"] > data["config"]["b2"]
    ):
        raise ValueError("CURVE_FAMILY stage-one boundary/bounds changed")
    if data["search_identity"] != digest(
        [data["owner_identity"], data["index"]]
    ):
        raise ValueError("CURVE_FAMILY attempt identity changed")
    factor = data["factor"]
    if factor is not None and (
        type(factor) is not int or not 1 < factor < n or n % factor
    ):
        raise ValueError("invalid terminal CURVE_FAMILY divisor")
    if data["parts"] != ([factor, n // factor] if factor else [n]):
        raise ValueError("CURVE_FAMILY reconstruction changed")
    if data["resume"]["next_attempt"] != data["index"] + 1:
        raise ValueError("invalid CURVE_FAMILY canonical resume position")
    original = data["original"]
    if original is not None:
        if original["mapped"] is not None:
            _point(original["mapped"], n, 2)
        if original["full"] is not None and len(original["full"]) == 4:
            from .curve_jkl import verify

            verify(
                tuple(original["full"]),
                original["a"],
                original["d"],
                n,
                "edwards",
            )
        expected_model = (
            config.stage_one_model
            if data["package"] == "optimized-v4"
            else "hessian"
            if config.family == "jkl_hessian"
            else "edwards"
        )
        if original["model"] != expected_model:
            raise ValueError("original CURVE_FAMILY model changed")
    if data["status"] == "ready":
        if (
            factor is not None
            or original is None
            or not data["coverage"]["complete"]
        ):
            raise ValueError(
                "ready CURVE_FAMILY state lacks original "
                "point/completed coverage"
            )
        result = data["completed"]
        expected_model = (
            "cubic-xz" if config.family == "jkl_hessian" else "montgomery-xz"
        )
        if result["model"] != expected_model or not data["native_entries"]:
            raise ValueError(
                "completed CURVE_FAMILY model/native evidence changed"
            )
        _point(result["point"], n, 2)
        if result["model"] == "montgomery-xz":
            a24 = result["a24"]
            if type(a24) is not int or not 0 <= a24 < n:
                raise ValueError("invalid exported curve constant")
            budget.consume(4)
            if any(
                math.gcd(v, n) != 1
                for v in (result["point"][1], 4 * a24, 4 * (a24 - 1))
            ):
                raise ValueError(
                    "nonunit or singular CURVE_FAMILY continuation state"
                )
            if a24 != original["a24"]:
                raise ValueError(
                    "CURVE_FAMILY curve constant changed during stage one"
                )
        elif result["model"] != "cubic-xz":
            raise ValueError("unsupported exported model")
    elif data["completed"] is not None:
        raise ValueError(
            "terminal CURVE_FAMILY metadata contains an eligible point"
        )
    charges = data["charges"]
    for key in ("work", "wall", "cpu"):
        values = [charges[part][key] for part in ("before", "setup", "end")]
        if (
            any(
                type(value) not in ((int,) if key == "work" else (int, float))
                or not math.isfinite(value)
                or value < 0
                for value in values
            )
            or not values[0] <= values[1] <= values[2]
        ):
            raise ValueError("invalid CURVE_FAMILY cumulative history")
    return StageOneExport(raw)


def make_continuation(
    state, geometry, budget, *, backend="N", options=None, point=None
):
    """Continue directly through the installed polynomial package's native/P/G
    API.
    """
    if type(state) is not StageOneExport or backend not in ("P", "G", "N"):
        raise ValueError(
            "invalid CURVE_FAMILY/POLYNOMIAL continuation request"
        )
    data = json.loads(state.document)
    if (geometry.b1, geometry.b2) != (
        data["config"]["b1"],
        data["config"]["b2"],
    ):
        budget.consume(1)
        raise ValueError("continuation bounds differ from CURVE_FAMILY export")
    arguments = state.continuation_input(budget, point=point)
    if backend == "N":
        consumer = import_module(
            ".native_polynomial", __package__
        ).NativeContinuation
        return consumer(
            geometry=geometry, budget=budget, options=options, **arguments
        )
    consumer = import_module(
        ".polynomial_continuation", __package__
    ).Continuation
    return consumer(
        geometry=geometry,
        budget=budget,
        backend=backend,
        options=options,
        **arguments,
    )
