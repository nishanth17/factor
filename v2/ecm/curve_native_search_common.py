"""Shared bounded metadata and actual-setup bindings for native curve-package
owners.
"""

from . import curve_optimized_setup as construction
from .curve_native import PROGRAM_CACHE_BYTES
from .curve_native_setup import NativeCurveSetup


def admit_components(checks, n, budget, capabilities):
    """Refuse unavailable/stale execution before committing a curve draw."""
    budget.consume(len(capabilities))
    checks._ensure_loaded(n, budget)
    for name, function, version in capabilities:
        if (
            checks.packet.manifest.get(name) != version
            or getattr(checks.lib, function)() != version
        ):
            raise ValueError("native search capability refused: " + name)


class NativeSetupArithmetic:
    SUYAMA = construction.SUYAMA
    GKL = construction.GKL

    def __init__(self, checks):
        self.stream = self.package = None
        self.inverse = checks.inverse
        self.AuxiliaryStream = self._new_stream

    def _new_stream(self, n, seed, curve, config):
        expected = self.SUYAMA if config.family == "suyama11" else self.GKL
        if curve != expected:
            raise ValueError("native setup family identity changed")
        self.stream = NativeCurveSetup(n, seed, config)
        return self.stream

    def setup(self, n, index, stream, config, budget):
        if (
            stream is not self.stream
            or n != stream.n
            or config != stream.config
        ):
            raise ValueError("native setup owner identity changed")
        result = stream.setup(index, budget)
        self.package = result[0].package
        return result

    def edwards_point(self, package, d, budget, *, inverse_first=True):
        if (
            package != self.package
            or self.stream is None
            or inverse_first != self.stream.config.inverse_first
        ):
            raise ValueError("native setup map identity changed")
        return self.stream.edwards_point(budget)


def cached_program(owner, key, build, *, retain):
    """Retain exact immutable certificates without refusing oversized work."""
    owner.budget.consume(1)
    if retain and key in owner._compiled:
        owner._compiled.move_to_end(key)
        return owner._compiled[key][0]
    program, size = build()
    if retain and size <= PROGRAM_CACHE_BYTES:
        while (
            owner._compiled
            and owner._compiled_bytes + size > PROGRAM_CACHE_BYTES
        ):
            _, (_, prior) = owner._compiled.popitem(last=False)
            owner._compiled_bytes -= prior
        owner._compiled[key] = program, size
        owner._compiled_bytes += size
    return program


def discard_programs(owner):
    """Release idle registrations after reuse-off execution has returned."""
    for pointer, _ in owner._programs.values():
        if owner._destroy_program(pointer):
            raise RuntimeError("native search program is still borrowed")
    owner._programs.clear()
    owner._cache_bytes = 0
