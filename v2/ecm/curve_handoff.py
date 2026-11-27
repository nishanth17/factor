"""Checked identity map into the existing classical Montgomery continuation."""

from dataclasses import dataclass
from math import gcd

from ..common.utils import require_integer


@dataclass(frozen=True)
class Handoff:
    """A canonical handoff, a proper factor, or explicit saturation."""

    status: str
    n: int
    a24: int
    point: tuple | None
    search_identity: str
    factor: int | None = None


def montgomery_handoff(n, a24, point, search_identity, budget):
    """Check trusted stage-one output, without changing its scale or model.

    The caller owns the full starting-point proof and exact scalar execution.
    This is not an arbitrary-point membership verifier. A saturated Z must
    first pass through saved-chunk recovery; it is not a valid stage-two input.
    """
    require_integer(n, "n", 3)
    require_integer(a24, "a24", 0)
    if (
        not isinstance(search_identity, str)
        or len(search_identity) != 64
        or any(c not in "0123456789abcdef" for c in search_identity)
    ):
        raise ValueError("missing exact search identity")
    if type(n) is not int or type(a24) is not int or n.bit_length() > 384:
        raise ValueError("handoff exceeds the native integer domain")
    if len(point) != 2 or not 0 <= a24 < n:
        raise ValueError("invalid Montgomery handoff")
    for value in point:
        require_integer(value, "coordinate")
        if type(value) is not int:
            raise TypeError("handoff supports python-int only")
    budget.consume(6)
    x, z = (int(value) % n for value in point)
    # Never normalize using a merely nonzero scale: it must be a unit.
    for coordinate in (z, x):
        divisor = gcd(coordinate, n)
        if 1 < divisor < n:
            return Handoff("factor", n, a24, None, search_identity, divisor)
    if z == 0:
        return Handoff("saturated", n, a24, None, search_identity)
    for discriminant_part in (4 * a24, 4 * (a24 - 1)):
        divisor = gcd(discriminant_part, n)
        if 1 < divisor < n:
            return Handoff("factor", n, a24, None, search_identity, divisor)
        if divisor == n:
            raise ValueError("singular Montgomery handoff")
    if x == 0:
        return Handoff("low_order", n, a24, None, search_identity)
    return Handoff("ready", n, a24, (x, z), search_identity)
