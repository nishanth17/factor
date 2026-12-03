"""Experimental degree-one polynomial ECM; no automatic dispatch integration.

The wheel rectangle covers (B1, B2] and extra events. Durable checkpoints
commit complete giant blocks only. Restoration verifies progress by replay.
"""

import hashlib
import json
import math
from dataclasses import asdict, dataclass
from math import gcd

from ..common.utils import modular_inverse
from ..execution.budget import BudgetExhaustedError
from ..execution.resources import (
    RESOURCE_VERSION,
    RemovedResourceLimitError,
    require_resource_version,
)
from . import core
from .chains import point_add
from .polynomial_arithmetic import PolynomialKernel
from .polynomial_options import checked_options

VERSION = "f3-degree-one-v5"


class _FactorError(Exception):
    def __init__(self, factor, event):
        self.factor, self.event = factor, event


class _SaturatedError(Exception):
    pass


@dataclass(frozen=True)
class Geometry:
    b1: int
    b2: int
    wheel: int
    block_size: int

    def __post_init__(self):
        if any(type(x) is not int for x in asdict(self).values()):
            raise ValueError("geometry requires integer bounds")
        if not 6 <= self.wheel <= min(self.b1, 100000):
            raise ValueError("wheel must be between 6 and min(B1,100000)")
        if self.wheel % 2 or not self.b1 <= 2000000:
            raise ValueError("even wheel and B1 <= 2000000 required")
        if not self.b1 < self.b2 <= 10**9:
            raise ValueError("require B1 < B2 <= 10**9")
        if not 1 <= self.block_size <= 8192:
            raise ValueError("block size must be in 1..8192")

    @property
    def first(self):
        return (self.b1 + 1 + self.wheel // 2) // self.wheel

    @property
    def last(self):
        return (self.b2 + self.wheel // 2) // self.wheel


def _digest(value):
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def storage_envelope(n, degree, block, options=None):
    """Conservative logical ownership, excluding interpreter/JIT/GC heap."""
    options = checked_options(options)
    slot = ((max(degree, block) * (n - 1) ** 2).bit_length() + 7) // 8
    retained = 2**20 + 512 * (degree + block + 2) * (degree.bit_length() + 8)
    if options.evaluation_block_size:
        group = min(degree, options.evaluation_block_size)
        retained = 2**20 + 512 * (
            8 * (degree + block + 2) + (group + 1) * (group.bit_length() + 3)
        )
    scratch = 128 * (4 * max(degree, block) + 8) * (slot + 64)
    return retained + options.packed_cache_bytes, scratch


class Continuation:
    """One curve, one fixed geometry, finite grant and coefficient backend.

    Input must be a valid stage-one Montgomery point on a nonsingular curve
    or its quadratic twist. The caller owns proof of its stage-one history.
    This boundary checks canonical data, discriminant and projective units.
    """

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
        backend="P",
        options=None,
        **removed,
    ):
        if removed:
            name = next(iter(removed))
            if name in ("memory_bytes", "recovery_limit"):
                raise RemovedResourceLimitError(name)
            raise TypeError("unexpected Continuation argument: " + name)
        if not isinstance(geometry, Geometry):
            raise TypeError("expected Geometry")
        self.options = checked_options(options)
        if type(n) is not int or n < 3 or n % 2 == 0 or n.bit_length() > 512:
            raise ValueError("odd 3..512-bit modulus required")
        if (
            not isinstance(point, (tuple, list))
            or len(point) != 2
            or any(type(x) is not int or not 0 <= x < n for x in point)
            or tuple(point) == (0, 0)
        ):
            raise ValueError("invalid canonical projective point")
        if type(a24) is not int or not 0 <= a24 < n:
            raise ValueError("invalid a24")
        if not isinstance(source_id, str) or not 1 <= len(source_id) <= 128:
            raise ValueError(
                "an explicit implementation source identity is required"
            )
        if not isinstance(search_id, str) or not 1 <= len(search_id) <= 128:
            raise ValueError(
                "an explicit stage-one search identity is required"
            )
        # Bound-only construction shares the same observed root owner.
        budget.consume(geometry.wheel)
        babies = tuple(
            j
            for j in range(1, geometry.wheel // 2)
            if gcd(j, geometry.wheel) == 1
        )
        degree = len(babies)
        if degree > 8192 or geometry.block_size > degree:
            raise ValueError(
                "unsupported degree or block larger than baby degree"
            )
        retained, scratch = storage_envelope(
            n, degree, geometry.block_size, self.options
        )
        self.kernel = PolynomialKernel(
            n,
            budget,
            backend=backend,
            max_length=2 * degree + 3,
            retained_bytes=retained - self.options.packed_cache_bytes,
            options=self.options,
        )
        self.point, self.n, self.a24 = tuple(point), n, a24
        self.geometry, self.babies = geometry, babies
        self.source_id, self.budget = source_id, budget
        self.recovery_used = 0
        self.owned_envelope = retained + scratch
        self.h, self.next_giant, self.ready = [1], geometry.first, False
        self.tree, self.roots, self.inverse = None, None, None
        self.giant_cursor = None
        self.identity = _digest(
            {
                "version": VERSION,
                "source": source_id,
                "search": search_id,
                "n": n,
                "point": point,
                "a24": a24,
                "geometry": asdict(geometry),
                "backend": self.kernel.identity,
                "options": asdict(self.options),
            }
        )

    def _gcd(self, value):
        self.kernel.charge("gcd", 1)
        return gcd(value, self.n)

    def _found(self, divisor, event):
        if not 1 < divisor < self.n or self.n % divisor:
            raise ArithmeticError("invalid polynomial continuation divisor")
        raise _FactorError(divisor, event)

    def _recover_charge(self):
        self.kernel.charge("recovery", 1)
        self.recovery_used += 1

    def _normalize(self, points, labels, selected=None):
        """Invert units together; replay denominators on saturation."""
        if self.options.selective_normalization:
            return self._normalize_selected(points, labels, selected)
        n, product, prefixes = self.n, 1, []
        self.kernel.charge("normalization_products", 4 * len(points))
        for _, z in points:
            prefixes.append(product)
            product = product * z % n
        self._check_denominators(product, points, labels)
        self.kernel.charge("inversion_bits", n.bit_length())
        inverse = modular_inverse(product, n)
        result = [0] * len(points)
        for i in range(len(points) - 1, -1, -1):
            x, z = points[i]
            result[i] = x * (inverse * prefixes[i] % n) % n
            inverse = inverse * z % n
        return result

    def _check_denominators(self, product, points, labels):
        """Retain the original batch event and ordered nonunit recovery."""
        n = self.n
        divisor = self._gcd(product)
        if 1 < divisor < n:
            self._found(divisor, ["denominator-batch", labels[0], labels[-1]])
        if divisor == n:
            for (_, z), label in zip(points, labels):
                self._recover_charge()
                divisor = self._gcd(z)
                if 1 < divisor < n:
                    self._found(divisor, ["denominator", label])
            raise _SaturatedError(
                "nonunit denominator with no recoverable proper factor"
            )

    def _normalize_selected(self, points, labels, selected):
        """Check every denominator, invert only the requested coordinates.

        Partitioned products preserve the batch GCD even when a discarded
        point is a nonunit. Inclusive selected prefixes remove multiplications
        by one at both ends; n points and k outputs need n+3*k-3 products.
        """
        n = self.n
        count = len(points) if selected is None else sum(selected)
        self.kernel.charge("normalization_slots", len(points) + 2 * count)
        self.kernel.charge(
            "normalization_products",
            len(points) + 3 * count - 3 if count else max(0, len(points) - 1),
        )
        chosen, discarded, prefixes, indices = None, None, [], []
        for i, (_, z) in enumerate(points):
            if selected is None or selected[i]:
                chosen = z if chosen is None else chosen * z % n
                prefixes.append(chosen)
                indices.append(i)
            else:
                discarded = z if discarded is None else discarded * z % n
        product = chosen if chosen is not None else 1
        if discarded is not None:
            product = discarded if chosen is None else product * discarded % n
        self._check_denominators(product, points, labels)
        if not count:
            return []

        self.kernel.charge("inversion_bits", n.bit_length())
        inverse = modular_inverse(chosen, n)
        result = [0] * count
        for j in range(count - 1, 0, -1):
            x, z = points[indices[j]]
            result[j] = x * (inverse * prefixes[j - 1] % n) % n
            inverse = inverse * z % n
        result[0] = points[indices[0]][0] * inverse % n
        return result

    def _scalar(self, index):
        self.kernel.charge("point_units", 20 * max(1, index.bit_length()))
        return core.scalar_multiply(index, *self.point, self.n, self.a24)

    def _add(self, point, step, previous):
        self.kernel.charge("point_units", 12)
        return point_add(*point, *step, *previous, self.n)

    def _prepare(self):
        n, geom = self.n, self.geometry
        curve_a = (4 * self.a24 - 2) % n
        divisor = self._gcd(curve_a * curve_a - 4)
        if 1 < divisor < n:
            self._found(divisor, ["discriminant"])
        if divisor == n:
            raise _SaturatedError("singular curve")
        self._normalize([self.point], ["handoff"], [False])
        step = self._scalar(2)
        self._normalize([step], ["baby-difference-2"], [False])
        previous, current = self.point, self._scalar(3)
        wanted, roots = set(self.babies), []
        points, labels = [], []
        for index in range(1, geom.wheel // 2, 2):
            point = self.point if index == 1 else current
            points.append(point)
            labels.append(index)
            # Check all recurrence points, including discarded wheel entries,
            # before accepting any batch as a valid projective computation.
            if len(points) == 64 or index + 2 >= geom.wheel // 2:
                if self.options.selective_normalization:
                    roots.extend(
                        self._normalize(
                            points, labels, [j in wanted for j in labels]
                        )
                    )
                else:
                    affine = self._normalize(points, labels)
                    roots.extend(
                        x for x, j in zip(affine, labels) if j in wanted
                    )
                points, labels = [], []
            if index >= 3 and index + 2 < geom.wheel // 2:
                previous, current = current, self._add(current, step, previous)
        self.roots = roots
        self.tree = self.kernel.root_tree(
            roots, retain=not self.options.evaluation_block_size
        )
        self.inverse = self.kernel.inverse_series(
            list(reversed(self.kernel.root_polynomial(self.tree))),
            len(roots) if self.options.tight_inverse else len(roots) + 1,
        )
        self.ready = True

    def _giants(self, start, stop):
        """Recreate one block; no B2-sized point or prime materialization."""
        wheel = self.geometry.wheel
        step = self._scalar(wheel)
        current = self._scalar(start * wheel)
        previous = self._scalar((start - 1) * wheel) if start > 1 else None
        points, labels = [step], ["giant-difference"]
        if previous is not None:
            points.append(previous)
            labels.append((start - 1) * wheel)
        offset = len(points)
        for k in range(start, stop):
            points.append(current)
            labels.append(k * wheel)
            if k + 1 < stop:
                if k == 1:
                    following = self._scalar(2 * wheel)
                else:
                    following = self._add(current, step, previous)
                previous, current = current, following
        if self.options.selective_normalization:
            return self._normalize(
                points,
                labels,
                [False] * offset + [True] * (len(points) - offset),
            )
        return self._normalize(points, labels)[offset:]

    def _stream_giants(self, start, stop):
        """Prepare roots and a prospective cursor; caller commits atomically.

        Projective state is derived, never trusted from a checkpoint. Resume
        rebuilds it through funded block replay. Recovery uses _giants instead.
        """
        wheel = self.geometry.wheel
        if self.giant_cursor is None:
            step = self._scalar(wheel)
            current = self._scalar(start * wheel)
            previous = self._scalar((start - 1) * wheel) if start > 1 else None
        else:
            index, step, previous, current = self.giant_cursor
            if index != start:
                raise ArithmeticError(
                    "giant cursor is not at the block boundary"
                )
            self.kernel.charge("giant_reuse_hits", 1)
        points, labels = [step], ["giant-difference"]
        if previous is not None:
            points.append(previous)
            labels.append((start - 1) * wheel)
        offset = len(points)
        for k in range(start, stop):
            points.append(current)
            labels.append(k * wheel)
            # The next block needs its first point; never advance beyond the
            # final required giant. A refusal leaves the durable cursor alone.
            if k < self.geometry.last:
                following = (
                    self._scalar(2 * wheel)
                    if k == 1
                    else self._add(current, step, previous)
                )
                previous, current = current, following
        if self.options.selective_normalization:
            roots = self._normalize(
                points,
                labels,
                [False] * offset + [True] * (len(points) - offset),
            )
        else:
            roots = self._normalize(points, labels)[offset:]
        return roots, (stop, step, previous, current)

    def _block(self):
        stop = min(
            self.geometry.last + 1, self.next_giant + self.geometry.block_size
        )
        cursor = None
        if self.options.giant_reuse:
            giants, cursor = self._stream_giants(self.next_giant, stop)
        else:
            giants = self._giants(self.next_giant, stop)
        polynomial = self.kernel.root_polynomial(
            self.kernel.root_tree(giants, retain=False)
        )
        baby = self.kernel.root_polynomial(self.tree)
        reduced = self.kernel.remainder(polynomial, baby, self.inverse)
        if self.options.small_kernels and self.h == [1]:
            self.kernel.charge("identity_copies", len(reduced))
            updated = list(reduced)
        else:
            product = self.kernel.multiply(self.h, reduced)
            updated = self.kernel.remainder(product, baby, self.inverse)
        # A block is durable only after all arithmetic succeeds. Failed work
        # remains charged, but h/next_giant never expose a partial update.
        self.h, self.next_giant = updated, stop
        self.giant_cursor = cursor

    def _finish(self):
        if self.options.evaluation_block_size:
            values = self.kernel.evaluate_roots(self.h, self.roots)
        else:
            values = self.kernel.evaluate_tree(self.h, self.tree, self.inverse)
        product = 1
        self.kernel.charge("evaluation_products", len(values))
        for value in values:
            product = product * value % self.n
        divisor = self._gcd(product)
        if 1 < divisor < self.n:
            self._found(divisor, ["evaluation-product"])
        if divisor == 1:
            return
        # Mixed-factor products may saturate even when no individual event
        # does. Inspect evaluations, then regenerate exact leaves in order.
        saturated = []
        for i, value in enumerate(values):
            self._recover_charge()
            divisor = self._gcd(value)
            if 1 < divisor < self.n:
                self._found(divisor, ["baby-evaluation", self.babies[i]])
            if divisor == self.n:
                saturated.append(i)
        geom = self.geometry
        for start in range(geom.first, geom.last + 1, geom.block_size):
            stop = min(start + geom.block_size, geom.last + 1)
            giants = self._giants(start, stop)
            for k, giant in enumerate(giants, start):
                for i in saturated:
                    self._recover_charge()
                    divisor = self._gcd((self.roots[i] - giant) % self.n)
                    if 1 < divisor < self.n:
                        self._found(
                            divisor, ["leaf", k * geom.wheel, self.babies[i]]
                        )
        raise _SaturatedError("all ambiguous leaf events replayed")

    def checkpoint(self):
        """Capture durable progress and cumulative charges; no point tables."""
        saved = {
            "version": VERSION,
            "resource_version": RESOURCE_VERSION,
            "identity": self.identity,
            "next_giant": self.next_giant,
            "h": list(self.h),
            "used": self.budget.used,
            "wall": self.budget.wall_used,
            "cpu": self.budget.cpu_used,
            "recovery_used": self.recovery_used,
            "counts": dict(self.kernel.counts),
        }
        saved["digest"] = _digest(saved)
        self.budget.record_charges(
            work=saved["used"], wall=saved["wall"], cpu=saved["cpu"]
        )
        return saved

    def restore(self, saved):
        """Verify a checkpoint by funded replay, retaining prior charges.

        Restore saved history through the root owner, preserving unsaved
        charges on a retained owner. Replay, not the checksum, proves h.
        """
        expected_keys = {
            "version",
            "resource_version",
            "identity",
            "next_giant",
            "h",
            "used",
            "wall",
            "cpu",
            "recovery_used",
            "counts",
            "digest",
        }
        require_resource_version(saved)
        if set(saved) != expected_keys:
            raise ValueError("invalid POLYNOMIAL checkpoint schema")
        content = {k: v for k, v in saved.items() if k != "digest"}
        if (
            saved["version"] != VERSION
            or saved["identity"] != self.identity
            or saved["digest"] != _digest(content)
        ):
            raise ValueError("incompatible or corrupt POLYNOMIAL checkpoint")
        geom, target = self.geometry, saved["next_giant"]
        if any(
            type(saved[key]) not in (int, float)
            or not math.isfinite(saved[key])
            or saved[key] < 0
            for key in ("wall", "cpu")
        ):
            raise ValueError("invalid checkpoint clocks")
        if (
            type(target) is not int
            or not geom.first <= target <= geom.last + 1
            or (
                target != geom.last + 1
                and (target - geom.first) % geom.block_size
            )
        ):
            raise ValueError("checkpoint is not a block boundary")
        if (
            type(saved["used"]) is not int
            or saved["used"] < 0
            or type(saved["recovery_used"]) is not int
            or saved["recovery_used"] < 0
        ):
            raise ValueError("checkpoint charges were not retained")
        if self.ready or self.next_giant != geom.first:
            raise ValueError("restore requires a fresh continuation")
        if (
            not isinstance(saved["counts"], dict)
            or len(saved["counts"]) > 64
            or any(
                not isinstance(k, str)
                or len(k) > 40
                or type(v) is not int
                or v < 0
                for k, v in saved["counts"].items()
            )
            or sum(saved["counts"].values()) > saved["used"]
        ):
            raise ValueError("invalid checkpoint accounting")
        self.budget.restore_charges(
            work=saved["used"], wall=saved["wall"], cpu=saved["cpu"]
        )
        self.kernel.validate(saved["h"])
        if len(saved["h"]) > len(self.babies):
            raise ValueError("checkpoint remainder exceeds degree")
        for kind, amount in saved["counts"].items():
            self.kernel.counts[kind] = self.kernel.counts.get(kind, 0) + amount
        self.recovery_used = saved["recovery_used"]
        self._prepare()
        while self.next_giant < target:
            self._block()
        if self.h != saved["h"]:
            raise ValueError("checkpoint polynomial failed independent replay")

    def run(self, *, blocks=None):
        """Return a proper split, completion, saturation or resumable stop."""
        if blocks is not None and (type(blocks) is not int or blocks < 0):
            raise ValueError("invalid block allowance")
        status, factor, event = "complete", None, None
        try:
            if not self.ready:
                self._prepare()
            done = 0
            while self.next_giant <= self.geometry.last:
                if blocks is not None and done == blocks:
                    status = "paused"
                    break
                self._block()
                done += 1
            if status == "complete":
                self._finish()
        except _FactorError as found:
            status, factor, event = "factor", found.factor, found.event
        except _SaturatedError as error:
            status, event = "saturated", str(error)
        except (BudgetExhaustedError, MemoryError) as error:
            status, event = "refused", str(error)
        return {
            "status": status,
            "factor": factor,
            "event": event,
            "unresolved": self.n if factor is None else self.n // factor,
            "checkpoint": self.checkpoint(),
            "owned_bytes": self.owned_envelope,
            "backend": self.kernel.identity,
            "options": asdict(self.options),
        }
