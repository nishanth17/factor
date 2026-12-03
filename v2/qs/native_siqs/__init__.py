"""Explicit native SIQS engine, separate from the retained Python backend."""

import json
import sys
import threading
from dataclasses import asdict, dataclass
from pathlib import Path

from ._identity_digest import sha256_hex
from .parameters import NativeSIQSConfig

SOURCE = Path(__file__).resolve().parents[1] / "native"


def _sha(path):
    return sha256_hex(path.read_bytes())


@dataclass(frozen=True)
class NativeSIQSResult:
    """Verified factors with explicitly labelled unresolved cofactors."""

    status: str
    factors: tuple
    certainty: tuple
    stats: dict


class NativeSIQS:
    """Own one native computation; close releases all native state.

    Library admission is separate from mathematical setup. Automatic callers
    may fall back before setup; failures after admission remain errors.
    """

    def __init__(self, n, config=None, *, build_directory=None):
        self._load(n, config, build_directory=build_directory)
        self.prepare()

    @classmethod
    def load(cls, n, config, *, build_directory):
        """Load an optional build without starting mathematical work."""
        owner = cls.__new__(cls)
        owner._load(n, config, build_directory=build_directory)
        return owner

    def _load(self, n, config, *, build_directory):
        self._busy = threading.Lock()
        self._lifecycle = threading.RLock()
        if sys.implementation.name != "pypy" or sys.version_info[:2] != (
            3,
            11,
        ):
            raise RuntimeError("native SIQS requires PyPy Python 3.11")
        self.config = config or NativeSIQSConfig.for_input(n)
        if type(self.config) is not NativeSIQSConfig:
            raise TypeError("config must be NativeSIQSConfig")
        if type(n) is not int or not 120 <= n.bit_length() <= 299:
            raise ValueError("native SIQS supports 120..299 input bits")
        directory = Path(build_directory or SOURCE / "build" / "siqs")
        library, manifest = (
            directory / "libfactor_siqs.dylib",
            directory / "manifest.json",
        )
        if not library.is_file() or not manifest.is_file():
            raise RuntimeError("explicit native SIQS build is missing")
        if manifest.stat().st_size > 65536 or library.stat().st_size > 2**24:
            raise ValueError("native SIQS build exceeds its load envelope")
        data = json.loads(manifest.read_text())
        expected = {
            str(p.relative_to(SOURCE))
            for pattern in ("*.c", "*.h")
            for p in (SOURCE / "siqs").glob(pattern)
        } | {"matrix.c", "matrix.h"}
        if data.get("matrix_lanczos") is True:
            expected |= {
                str(p.relative_to(SOURCE))
                for pattern in ("*.c", "*.h")
                for p in (SOURCE / "siqs/lanczos").glob(pattern)
            }
        if (
            data.get("abi") != 1
            or set(data.get("source", {})) != expected
            or any(_sha(SOURCE / p) != h for p, h in data["source"].items())
            or data.get("build_adapter_sha256")
            != _sha(SOURCE / "siqs_build.py")
            or data.get("build_driver_sha256")
            != _sha(Path(__file__).with_name("build.py"))
            or data.get("recipes_sha256")
            != _sha(Path(__file__).with_name("recipes.py"))
            or data.get("library_sha256") != _sha(library)
        ):
            raise ValueError("native SIQS source/build identity mismatch")
        dependency = data.get("dependency", {})
        image = Path(dependency.get("image", ""))
        if not image.is_file() or _sha(image) != dependency.get(
            "image_sha256"
        ):
            raise ValueError("native SIQS GMP image changed or is missing")
        self.n, self.manifest = n, data
        binding = data.get("abi_binding")
        if binding is None:
            import cffi

            self.ffi = cffi.FFI()
            self.ffi.cdef(
                "\n".join(
                    line
                    for line in (SOURCE / "siqs/siqs.h")
                    .read_text()
                    .splitlines()
                    if not line.startswith("#")
                )
            )
        else:
            if (
                type(binding) is not dict
                or binding.get("file") != "_factor_siqs_abi.abi"
            ):
                raise ValueError("native SIQS binding name mismatch")
            path = directory / binding["file"]
            if not path.is_file() or path.stat().st_size > 128 * 1024:
                raise ValueError("native SIQS binding missing or oversized")
            raw = path.read_bytes()
            if sha256_hex(raw) != binding.get("sha256"):
                raise ValueError("native SIQS binding identity mismatch")
            # Execute the checked bytes, without a second path lookup. A
            # fresh FFI per owner preserves independent library lifetimes.
            namespace = {}
            exec(compile(raw, str(path), "exec"), namespace)
            self.ffi = namespace["ffi"]
        self.lib = self.ffi.dlopen(str(library))
        self.context = self.ffi.NULL
        try:
            if self.lib.nqs_abi() != 1:
                raise ValueError("native SIQS ABI mismatch")
        except BaseException:
            self.close()
            raise

    def prepare(self):
        """Create the search after admission; setup errors remain errors."""
        try:
            if self.lib is None or self.context != self.ffi.NULL:
                raise RuntimeError("native SIQS owner cannot prepare twice")
            native_config = self.ffi.new("nqs_config *", asdict(self.config))
            self.context = self.lib.nqs_create(
                str(self.n).encode(), native_config
            )
            if self.context == self.ffi.NULL:
                raise RuntimeError("native SIQS setup failed")
        except BaseException:
            self.close()
            raise

    def _check(self):
        if self.context == self.ffi.NULL:
            raise RuntimeError("native SIQS owner is closed")

    def debug_polynomial(self, family, gray):
        """Copy exact coefficients/roots from a private diagnostic owner."""
        if not self._busy.acquire(blocking=False):
            raise RuntimeError("native SIQS owner is already running")
        try:
            with self._lifecycle:
                return self._debug_polynomial(family, gray)
        finally:
            self._busy.release()

    def _debug_polynomial(self, family, gray):
        self._check()
        for name, value in (("family", family), ("gray", gray)):
            if type(value) is not int or not 0 <= value < 2**32:
                raise ValueError(name + " is outside the diagnostic domain")
        count = self.config.factor_base_size
        buffers = [self.ffi.new("char[192]") for _ in range(3)]
        roots = self.ffi.new("uint32_t[]", count * 2)
        if not self.lib.nqs_debug_polynomial(
            self.context, family, gray, *buffers, 192, roots, count * 2
        ):
            raise ValueError("polynomial is outside this family's Gray range")
        coefficients = tuple(int(self.ffi.string(b)) for b in buffers)
        return coefficients, tuple(
            (
                self.lib.nqs_prime(self.context, i),
                roots[2 * i],
                roots[2 * i + 1],
            )
            for i in range(count)
        )

    def snapshot(self):
        """Copy cumulative counters; no retained buffers or borrowed views."""
        with self._lifecycle:
            self._check()
            stats = self.ffi.new("nqs_stats *")
            self.lib.nqs_snapshot(self.context, stats)
            return {
                name: int(getattr(stats, name))
                for name, _ in self.ffi.typeof("nqs_stats").fields
            }

    def cancel(self):
        """Request a monotonic native stop without waiting for the team."""
        with self._lifecycle:
            self._check()
            self.lib.nqs_cancel(self.context)

    def run(self, *, budget=None):
        """Run the native computation with coarse observed-resource control.

        The default call has a 60-second wall allowance. Supplied budgets
        retain their wall/aggregate CPU/RSS/callback behavior at 2 ms waits.
        Stops are cooperative: a native block/recovery operation may finish
        before every worker observes the flag. No partial result is published
        after a refused final poll. All threads join before returning/raising.
        Cancelled collections are not legacy checkpoints and cannot resume.
        """
        from ...execution.budget import Budget

        if not self._busy.acquire(blocking=False):
            raise RuntimeError("native SIQS owner is already running")
        owned = budget is None
        started = False
        try:
            if owned:
                budget = Budget(seconds=60)
            with self._lifecycle:
                self._check()
                budget.consume(0)
                if not self.lib.nqs_start(self.context):
                    raise RuntimeError("native SIQS owner cannot start twice")
                started = True
            while True:
                complete = self.lib.nqs_wait(self.context, 2)
                if complete < 0:
                    raise RuntimeError("native SIQS completion wait failed")
                budget.consume(0)
                if complete:
                    break
            stats = self.snapshot()
            if stats["status"] == 5:
                message = self.ffi.string(self.lib.nqs_error(self.context))
                raise RuntimeError(message.decode())
            factors, certainty = (), ()
            if stats["status"] == 2:
                buffers = [self.ffi.new("char[192]") for _ in range(2)]
                if not self.lib.nqs_result(self.context, *buffers, 192):
                    raise ValueError("native factor reconstruction failed")
                factors = tuple(int(self.ffi.string(b)) for b in buffers)
                if factors[0] * factors[1] != self.n or not all(
                    1 < f < self.n for f in factors
                ):
                    raise ValueError(
                        "native result is not a proper factor pair"
                    )
                labels = ("unresolved", "probable-prime", "proven-prime")
                certainty = tuple(
                    labels[self.lib.nqs_certainty(self.context, i)]
                    for i in range(2)
                )
            budget.consume(0)
            status = {2: "factored", 3: "exhausted", 4: "cancelled"}
            return NativeSIQSResult(
                status[stats["status"]], factors, certainty, stats
            )
        except BaseException:
            if started:
                self.lib.nqs_cancel(self.context)
                while self.lib.nqs_wait(self.context, 2) == 0:
                    pass
            raise
        finally:
            try:
                if owned and budget is not None:
                    budget.close()
            finally:
                self._busy.release()

    def close(self):
        if not self._busy.acquire(blocking=False):
            raise RuntimeError(
                "cancel and finish the active call before close"
            )
        try:
            with self._lifecycle:
                if self.context != self.ffi.NULL:
                    self.lib.nqs_destroy(self.context)
                    self.context = self.ffi.NULL
                if self.lib is not None:
                    self.ffi.dlclose(self.lib)
                    self.lib = None
        finally:
            self._busy.release()

    def __enter__(self):
        self._check()
        return self

    def __exit__(self, *exception):
        self.close()


# Preserve the established public names, including serialized result types.
NativeSIQS.__module__ = "v2.qs.native_siqs"
NativeSIQSResult.__module__ = "v2.qs.native_siqs"
