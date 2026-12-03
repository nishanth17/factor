"""Explicitly owned coarse C/GMP polynomial operations and continuation."""

import hashlib
import json
import math
import sys
import threading
from dataclasses import asdict
from functools import lru_cache, wraps
from pathlib import Path

from ..common.arithmetic import BackendUnavailableError
from ..execution.budget import BudgetExhaustedError
from ..execution.resources import RESOURCE_VERSION, require_resource_version
from .polynomial_continuation import Geometry
from .polynomial_options import checked_options

SOURCE = Path(__file__).with_name("polynomial_native")
NATIVE_VERSION = "f3-native-degree-one-v1"
_EXECUTION_MODES = {
    "scalar": 0,
    "c-codec": 1,
    "neon-codec": 2,
    "c-roots": 3,
    "neon-roots": 4,
    "neon": 5,
    "direct": 6,
    "rns": 7,
    "rns-radix4": 8,
    "rns-montgomery-crt": 9,
    "rns-short-root-projection": 12,
}
EXECUTIONS = tuple(_EXECUTION_MODES)
COUNTERS = (
    "work",
    "packing_bytes",
    "unpacking_bytes",
    "packed_products",
    "coefficient_products",
    "window_nodes",
    "clipped_nodes",
    "middle_nodes",
    "inverse_series",
    "remainders",
    "tree_nodes",
    "scaled_children",
    "normalization_products",
    "point_operations",
    "gcd",
    "recovery",
    "completed_blocks",
    "resource_polls",
    "cache_hits",
    "cache_evictions",
    "cache_bytes",
    "max_atomic_ns",
    "copies",
    "allocations",
    "decoded_coefficients",
    "codec_c_bytes",
    "codec_neon_blocks",
    "codec_tail_bytes",
    "root_c_pairs",
    "root_neon_pairs",
    "root_scalar_tails",
    "simd_fallbacks",
    "codec_le_neon_blocks",
    "codec_be_neon_blocks",
    "rns_products",
    "rns_butterflies",
)
PHASES = (
    "control",
    "arithmetic",
    "packing",
    "trees",
    "points",
    "normalization",
    "finalization_recovery",
    "gmp_product",
    "resource_poll",
    "transport",
)


def digest(value):
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@lru_cache(maxsize=4)
def _open_binding(library_path, binary_hash, expected_build):
    import cffi

    ffi = cffi.FFI()
    header = (SOURCE / "polynomial.h").read_text()
    declarations = "\n".join(
        line for line in header.splitlines() if not line.startswith("#")
    )
    ffi.cdef(declarations)
    lib = ffi.dlopen(library_path)
    if (
        lib.polynomial_abi() != 1
        or ffi.string(lib.polynomial_build_id()).decode() != expected_build
    ):
        ffi.dlclose(lib)
        raise ValueError(
            "native POLYNOMIAL loaded ABI/build "
            "mismatch; use a fresh interpreter"
        )
    return ffi, lib


def binding():
    """Load a checked optional build without compiling or installing."""
    if sys.implementation.name != "pypy" or sys.version_info[:2] != (3, 11):
        raise BackendUnavailableError(
            "native POLYNOMIAL requires PyPy implementing Python 3.11"
        )
    from .reference_native.build import (
        WIDE_BUILD,
        WIDE_LIBRARY,
        source_hashes,
    )

    library = WIDE_BUILD / WIDE_LIBRARY
    try:
        manifest = json.loads((WIDE_BUILD / "manifest.json").read_text())
        binary = sha(library)
        dependency_hash = sha(Path(manifest["gmp"]))
    except OSError as error:
        raise BackendUnavailableError(
            "build the reference ECM polynomial image "
            "before selecting POLYNOMIAL"
        ) from error

    sources = source_hashes(polynomial=True)
    source = hashlib.sha256(
        json.dumps(sources, sort_keys=True).encode()
    ).hexdigest()
    if (
        manifest.get("polynomial") is not True
        or manifest.get("abi") != 1
        or manifest.get("sources") != sources
        or manifest.get("library_sha256") != binary
        or manifest.get("gmp_sha256") != dependency_hash
    ):
        raise ValueError("native POLYNOMIAL provenance mismatch")
    try:
        ffi, lib = _open_binding(str(library), binary, source)
    except (ImportError, OSError) as error:
        raise BackendUnavailableError(
            "native POLYNOMIAL optional loader unavailable"
        ) from error
    manifest.update(
        source=source, build_id=source, gmp_library_sha256=dependency_hash
    )
    return ffi, lib, manifest


def exclusive(method):
    @wraps(method)
    def call(self, *args, **kwargs):
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native POLYNOMIAL owner is active")
        try:
            if self.closed:
                raise RuntimeError("native POLYNOMIAL owner is closed")
            return method(self, *args, **kwargs)
        finally:
            self._lock.release()

    return call


class NativePolynomialKernel:
    """One retained scratch/cache owner with coarse foreign calls."""

    def __init__(
        self,
        n,
        budget,
        *,
        options=None,
        max_length=16385,
        observe=False,
        execution="scalar",
        _binding=None,
    ):
        if type(n) is not int or not 2 <= n < 2**512:
            raise ValueError(
                "native POLYNOMIAL requires a 2..512-bit integer modulus"
            )
        if type(max_length) is not int or not 1 <= max_length <= 32769:
            raise ValueError("unsupported native polynomial length")
        if type(observe) is not bool:
            raise TypeError("observe requires a Boolean")
        if execution not in EXECUTIONS:
            raise ValueError("unknown native polynomial execution")
        from ..execution.ecm_workers import _base_budget

        root = _base_budget(budget)
        if not hasattr(root, "record_incurred_work"):
            raise ValueError(
                "native POLYNOMIAL requires the committed B4a resource bridge"
            )
        self.n, self.budget, self.root = n, budget, root
        self.options = checked_options(options)
        self.observed = observe
        self.execution = execution
        self.width = (n.bit_length() + 7) // 8
        self.max_length = max_length
        self._lock = threading.Lock()
        self.closed = False
        self.context = None
        self.charged = 0
        self._pending = None
        self._publication()
        self.ffi, self.lib, self.manifest = _binding or binding()
        native = asdict(self.options)
        for field, choices in (
            ("evaluation", ("remainder", "scaled")),
            ("products", ("full", "windowed", "clipped")),
            ("packing", ("single", "two_point", "reciprocal", "four_point")),
            ("tree_layout", ("nested", "flat")),
        ):
            native[field] = choices.index(native[field])
        opts = self.ffi.new("polynomial_options *", native)

        @self.ffi.callback("int(void *)")
        def poll(_opaque):
            try:
                self._settle()
                self.budget.consume(0)
                return 0
            except BaseException as error:
                self._pending = error
                return 1

        self._poll = poll
        raw = n.to_bytes(self.width, "big")
        self.context = self.lib.polynomial_create(
            raw, len(raw), opts, poll, self.ffi.NULL
        )
        if self.context == self.ffi.NULL:
            self.context = None
            raise MemoryError("native POLYNOMIAL context allocation failed")
        try:
            from .native_resources import native_bulk_allowed

            if self.lib.polynomial_execution(
                self.context, _EXECUTION_MODES[execution]
            ):
                raise ValueError("native polynomial execution refused")
            if self.lib.polynomial_poll_mode(
                self.context, int(native_bulk_allowed(budget))
            ):
                raise ValueError(
                    "native POLYNOMIAL resource-poll policy refused"
                )
            if self.lib.polynomial_observe(self.context, int(observe)):
                raise ValueError("native POLYNOMIAL observer policy refused")
            self.identity = "N/C-GMP/" + digest(
                dict(
                    source=self.manifest["source"],
                    binary=self.manifest["library_sha256"],
                    build=self.manifest["build_id"],
                    adapter=sha(Path(__file__)),
                    gmp=self.manifest["gmp_library_sha256"],
                    execution=execution,
                )
            )
            self._publication()
        except BaseException:
            self.close()
            raise

    def _publication(self):
        method = getattr(self.budget, "publication", None)
        if method is None:
            self.budget.consume(0)
        else:
            method()

    def _settle(self):
        if self.context is None:
            return
        work = int(self.lib.polynomial_counter(self.context, 0))
        delta = work - self.charged
        if delta < 0:
            raise ValueError("native POLYNOMIAL incurred work moved backwards")
        # The same whole-native ECM bridge records incurred work before a root
        # poll may refuse publication, including work discarded by an
        # interrupted block.
        self.charged = work
        self.root.record_incurred_work(delta)

    def _call(self, method, *args, publication=True):
        self._pending = None
        if publication:
            self._publication()
        try:
            status = int(method(self.context, *args))
        finally:
            self._settle()
        if self._pending is not None:
            raise self._pending
        if status == -2:
            raise MemoryError("native POLYNOMIAL allocation failed")
        if status == -3:
            raise BudgetExhaustedError("cancelled")
        if status < 0:
            raise ValueError(
                "native POLYNOMIAL operation refused: " + str(status)
            )
        if publication:
            self._publication()
        return status

    def _encode(self, values, *, empty=False):
        if (
            not isinstance(values, (list, tuple))
            or not (0 if empty else 1) <= len(values) <= self.max_length
        ):
            raise ValueError("invalid native polynomial length")
        if any(
            type(value) is not int or not 0 <= value < self.n
            for value in values
        ):
            raise ValueError("noncanonical native coefficient")
        return b"".join(value.to_bytes(self.width, "big") for value in values)

    def _output(self):
        count = int(self.lib.polynomial_output_count(self.context))
        size = int(self.lib.polynomial_output_bytes(self.context))
        if not 0 <= count <= 32769 or size != count * self.width:
            raise ValueError("native POLYNOMIAL output geometry mismatch")
        if not count:
            return []
        raw = self.ffi.new("unsigned char[]", size)
        if self.lib.polynomial_output(self.context, raw, size):
            raise ValueError("native POLYNOMIAL canonical export failed")
        view = bytes(self.ffi.buffer(raw, size))
        values = [
            int.from_bytes(view[i : i + self.width], "big")
            for i in range(0, size, self.width)
        ]
        self._settle()
        if any(value >= self.n for value in values):
            raise ValueError(
                "native POLYNOMIAL exported a noncanonical residue"
            )
        return values

    def _operate(self, operation, a, b=(), start=0, stop=0):
        aa, bb = self._encode(a), self._encode(b, empty=True)
        self._call(
            self.lib.polynomial_execute,
            operation,
            aa,
            len(a),
            bb,
            len(b),
            start,
            stop,
        )
        result = self._output()
        self._publication()
        return result

    @exclusive
    def multiply(self, a, b):
        if len(a) + len(b) - 1 > self.max_length:
            raise ValueError("native product exceeds supported length")
        return self._operate(0, a, b)

    @exclusive
    def multiply_window(self, a, b, start, stop):
        if (
            type(start) is not int
            or type(stop) is not int
            or not 0 <= start <= stop <= self.max_length
            or len(a) + len(b) - 1 > self.max_length
        ):
            raise ValueError("invalid native product window")
        return self._operate(1, a, b, start, stop)

    @exclusive
    def multiply_monic(self, a, b):
        if len(a) + len(b) - 1 > self.max_length:
            raise ValueError("native monic product exceeds supported length")
        return self._operate(2, a, b)

    @exclusive
    def inverse_series(self, a, length):
        if (
            type(length) is not int
            or not 1 <= length <= (self.max_length + 1) // 2
        ):
            raise ValueError("invalid native inverse precision")
        return self._operate(3, a, stop=length)

    @exclusive
    def remainder(self, a, monic):
        return self._operate(4, a, monic)

    @exclusive
    def evaluate_roots(self, polynomial, roots):
        return self._operate(5, polynomial, roots)

    @exclusive
    def negate_roots(self, roots):
        """Canonical modular negatives, including zero and composite rings."""
        return self._operate(6, roots)

    @exclusive
    def repeat_primitive(self, operation, a, b=(), *, repeats=1):
        """Repeat retained primitives with one transport boundary."""
        if (
            operation not in (0, 6)
            or type(repeats) is not int
            or not 1 <= repeats <= 100000
        ):
            raise ValueError("invalid bounded primitive batch")
        if operation == 0 and len(a) + len(b) - 1 > self.max_length:
            raise ValueError("native product exceeds supported length")
        aa, bb = self._encode(a), self._encode(b, empty=True)
        self._call(
            self.lib.polynomial_execute_repeat,
            operation,
            aa,
            len(a),
            bb,
            len(b),
            0,
            0,
            repeats,
        )
        result = self._output()
        self._publication()
        return result

    def _counts(self):
        if self.closed or self.context is None:
            raise RuntimeError("native POLYNOMIAL owner is closed")
        return {
            name: int(self.lib.polynomial_counter(self.context, i))
            for i, name in enumerate(COUNTERS)
        }

    @property
    @exclusive
    def counts(self):
        return self._counts()

    @property
    @exclusive
    def observation(self):
        """Exclusive clocks and retained capacities, excluding GMP scratch."""
        phases = {
            name: {
                "wall": int(
                    self.lib.polynomial_phase_counter(self.context, i, 0)
                )
                / 1e9,
                "cpu": int(
                    self.lib.polynomial_phase_counter(self.context, i, 1)
                )
                / 1e9,
            }
            for i, name in enumerate(PHASES)
        }
        heap = {
            name: int(self.lib.polynomial_heap_counter(self.context, i))
            for i, name in enumerate(
                (
                    "descriptors",
                    "permanent_mpz",
                    "scratch_mpz",
                    "packing_buffers",
                    "trees",
                    "packed_cache",
                )
            )
        }
        return dict(
            enabled=self.observed,
            exclusive_phases=phases,
            retained_native_bytes=sum(heap.values()),
            retained_native_categories=heap,
            max_packed_multiply_seconds=self._counts()["max_atomic_ns"] / 1e9,
            heap_scope="owned C/mpz capacities; excludes allocator metadata, "
            "GMP transient scratch and Python/CFFI ownership",
        )

    def close(self):
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("native POLYNOMIAL owner is active")
        try:
            if self.closed:
                return
            if self.context is not None:
                self._settle()
                self.lib.polynomial_destroy(self.context)
                self.context = None
            self.closed = True
        finally:
            self._lock.release()

    def __enter__(self):
        return self

    def __exit__(self, *_args):
        self.close()


class NativeContinuation(NativePolynomialKernel):
    """Retain the entire degree-one numerical pipeline between block calls."""

    def __init__(
        self,
        point,
        n,
        a24,
        geometry,
        budget,
        *,
        source_id,
        search_id,
        options=None,
        observe=False,
        execution="scalar",
        _binding=None,
    ):
        if not isinstance(geometry, Geometry):
            raise TypeError("expected Geometry")
        if (
            type(n) is not int
            or n < 3
            or n % 2 == 0
            or n.bit_length() > 512
            or not isinstance(point, (tuple, list))
            or len(point) != 2
            or any(type(v) is not int or not 0 <= v < n for v in point)
            or tuple(point) == (0, 0)
            or type(a24) is not int
            or not 0 <= a24 < n
        ):
            raise ValueError("invalid ordinary Montgomery stage-one state")
        for name, value in (("source", source_id), ("search", search_id)):
            if not isinstance(value, str) or not 1 <= len(value) <= 128:
                raise ValueError("explicit " + name + " identity required")
        degree = sum(
            math.gcd(j, geometry.wheel) == 1
            for j in range(1, geometry.wheel // 2)
        )
        if degree > 8192 or geometry.block_size > degree:
            raise ValueError("unsupported native baby/block degree")
        self.degree = degree
        self.geometry, self.point, self.a24 = geometry, tuple(point), a24
        self.source_id, self.search_id = source_id, search_id
        self._terminal = None
        self._prior_counts = dict.fromkeys(COUNTERS, 0)
        super().__init__(
            n,
            budget,
            options=options,
            max_length=32769,
            observe=observe,
            execution=execution,
            _binding=_binding,
        )
        self.kernel = self
        try:
            self._call(
                self.lib.polynomial_begin,
                point[0].to_bytes(self.width, "big"),
                point[1].to_bytes(self.width, "big"),
                a24.to_bytes(self.width, "big"),
                geometry.b1,
                geometry.b2,
                geometry.wheel,
                geometry.block_size,
            )
            self._identity = digest(
                dict(
                    version=NATIVE_VERSION,
                    source=source_id,
                    search=search_id,
                    backend=self.identity,
                    n=n,
                    point=point,
                    a24=a24,
                    geometry=asdict(geometry),
                    options=asdict(self.options),
                )
            )
        except BaseException:
            self.close()
            raise

    def _counts(self):
        current = super()._counts()
        if hasattr(self, "_prior_counts"):
            for name in COUNTERS:
                if name == "cache_bytes":
                    continue
                if name == "max_atomic_ns":
                    current[name] = max(
                        current[name], self._prior_counts[name]
                    )
                else:
                    current[name] += self._prior_counts[name]
        return current

    def _checkpoint(self):
        next_index, ready = (
            self.ffi.new("uint32_t *"),
            self.ffi.new("unsigned *"),
        )
        self._call(
            self.lib.polynomial_state, next_index, ready, publication=False
        )
        saved = dict(
            version=NATIVE_VERSION,
            resource_version=RESOURCE_VERSION,
            identity=self._identity,
            backend=self.identity,
            next_giant=int(next_index[0]),
            ready=bool(ready[0]),
            h=self._output(),
            charges=self.root.charges(),
            counts=self._counts(),
            terminal=self._terminal,
        )
        saved["digest"] = digest(saved)
        return saved

    @exclusive
    def checkpoint(self):
        return self._checkpoint()

    @exclusive
    def restart(self):
        """Repeat this checked state after completion, retaining capacities.

        This is an explicit same-state warm control. Numerical work, counters
        and root history remain paid; preparation and every block run again.
        """
        if self._terminal is None:
            raise ValueError("restart requires a completed continuation")
        self._terminal = None
        self._call(
            self.lib.polynomial_begin,
            self.point[0].to_bytes(self.width, "big"),
            self.point[1].to_bytes(self.width, "big"),
            self.a24.to_bytes(self.width, "big"),
            self.geometry.b1,
            self.geometry.b2,
            self.geometry.wheel,
            self.geometry.block_size,
        )

    def _factor(self):
        raw = self.ffi.new("unsigned char[]", self.width)
        status = self.lib.polynomial_factor(self.context, raw, self.width)
        if status:
            raise ValueError("native POLYNOMIAL factor export failed")
        factor = int.from_bytes(bytes(self.ffi.buffer(raw, self.width)), "big")
        self._settle()
        if not factor:
            return None
        if not 1 < factor < self.n or self.n % factor:
            raise ArithmeticError(
                "native POLYNOMIAL returned an invalid proper divisor"
            )
        return factor

    def _event(self):
        event = self.ffi.new("unsigned *")
        left, right = self.ffi.new("uint64_t *"), self.ffi.new("uint64_t *")
        if self.lib.polynomial_event(self.context, event, left, right):
            raise ValueError("native POLYNOMIAL event export failed")
        code, a, b = int(event[0]), int(left[0]), int(right[0])
        if code == 0:
            return None
        if code == 1:
            return ["discriminant"]
        if code == 2:
            return "singular curve"
        if code == 10:
            return ["denominator-batch"]
        if code == 11:
            a = {
                2**64 - 1: "handoff",
                2**64 - 2: "baby-difference-2",
                2**64 - 3: "giant-difference",
            }.get(a, a)
            return ["denominator", a]
        if code == 12:
            return "saturated denominator batch"
        if code == 20:
            return ["evaluation-product"]
        if code == 21:
            return ["baby-evaluation", a]
        if code == 22:
            return ["leaf", a, b]
        if code == 23:
            return "all ambiguous leaf events replayed"
        raise ValueError("invalid native POLYNOMIAL event code")

    @exclusive
    def run(self, *, blocks=None):
        if blocks is not None and (type(blocks) is not int or blocks < 0):
            raise ValueError("invalid native block prefix")
        code, reason = 0, None
        try:
            if blocks == 0:
                code = self._call(self.lib.polynomial_advance, 0, 1)
            else:
                done = 0
                while blocks is None or done < blocks:
                    code = self._call(self.lib.polynomial_advance, 1, 1)
                    done += 1
                    if code:
                        break
            status = {
                0: "paused",
                1: "factor",
                2: "complete",
                3: "saturated",
            }.get(code)
            if status is None:
                raise ValueError("invalid native POLYNOMIAL terminal status")
            self._terminal = status if status != "paused" else None
        except (BudgetExhaustedError, MemoryError) as error:
            status, reason = "refused", str(error)
        checkpoint = self._checkpoint()
        factor = self._factor() if status == "factor" else None
        result = dict(
            status=status,
            factor=factor,
            event=reason if reason is not None else self._event(),
            unresolved=self.n if factor is None else self.n // factor,
            checkpoint=checkpoint,
            backend=self.identity,
            options=asdict(self.options),
            counts=self._counts(),
        )
        try:
            if status != "refused":
                self._publication()
        except BudgetExhaustedError as error:
            self._terminal = None
            checkpoint["terminal"] = None
            result.update(
                status="refused",
                factor=None,
                unresolved=self.n,
                event=str(error),
            )
        # Encoding and proper-divisor validation are paid even if the last
        # publication poll stops. Saved history excludes only later idle time.
        checkpoint["charges"] = self.root.charges()
        checkpoint["counts"] = self._counts()
        result["counts"] = dict(checkpoint["counts"])
        checkpoint["digest"] = digest(
            {k: v for k, v in checkpoint.items() if k != "digest"}
        )
        return result

    @exclusive
    def restore(self, saved):
        """Validate canonical state through paid native replay."""
        require_resource_version(saved)
        expected = {
            "version",
            "resource_version",
            "identity",
            "backend",
            "next_giant",
            "ready",
            "h",
            "charges",
            "counts",
            "terminal",
            "digest",
        }
        if set(saved) != expected or saved["version"] != NATIVE_VERSION:
            raise ValueError("invalid native POLYNOMIAL checkpoint schema")
        if (
            saved["identity"] != self._identity
            or saved["backend"] != self.identity
            or saved["digest"]
            != digest({k: v for k, v in saved.items() if k != "digest"})
            or saved["terminal"] is not None
        ):
            raise ValueError(
                "incompatible, terminal or corrupt native checkpoint"
            )
        target, geom = saved["next_giant"], self.geometry
        if (
            type(target) is not int
            or not geom.first <= target <= geom.last + 1
            or (
                target != geom.last + 1
                and (target - geom.first) % geom.block_size
            )
            or type(saved["ready"]) is not bool
            or (target > geom.first and not saved["ready"])
        ):
            raise ValueError("native checkpoint is not a block boundary")
        self._encode(saved["h"])
        if len(saved["h"]) > self.degree:
            raise ValueError("invalid native checkpoint remainder")
        charges, counts = saved["charges"], saved["counts"]
        require_resource_version(charges)
        if (
            set(charges) != {"resource_version", "work", "wall", "cpu"}
            or type(charges["work"]) is not int
            or charges["work"] < 0
            or any(
                type(charges[key]) not in (int, float)
                or not math.isfinite(charges[key])
                or charges[key] < 0
                for key in ("wall", "cpu")
            )
            or set(counts) != set(COUNTERS)
            or any(
                type(value) is not int or not 0 <= value < 2**64
                for value in counts.values()
            )
            or counts["work"] > charges["work"]
        ):
            raise ValueError("invalid native checkpoint accounting")
        current = self._checkpoint()
        if (
            current["ready"]
            or current["next_giant"] != geom.first
            or current["h"] != [1]
        ):
            raise ValueError("native restore requires a fresh continuation")
        self.root.restore_charges(
            work=charges["work"], wall=charges["wall"], cpu=charges["cpu"]
        )
        if saved["ready"]:
            if self._call(self.lib.polynomial_advance, 0, 0):
                raise ValueError(
                    "native preparation replay found a terminal event"
                )
        blocks = (target - geom.first + geom.block_size - 1) // geom.block_size
        while blocks:
            count = min(64, blocks)
            if self._call(self.lib.polynomial_advance, count, 0):
                raise ValueError(
                    "native checkpoint replay found a terminal event"
                )
            blocks -= count
        actual = self._checkpoint()
        if actual["next_giant"] != target or actual["h"] != saved["h"]:
            raise ValueError("native checkpoint remainder failed replay")
        self._prior_counts = dict(counts)
