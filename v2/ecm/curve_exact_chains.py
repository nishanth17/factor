"""Owner-cached full-point and differential scalar certificates for curve-
package.
"""

from dataclasses import dataclass
from math import gcd

from . import prac

MAX_BITS = 512
MAX_NODES = 2048
CACHE_BYTES = 1024**2


@dataclass(frozen=True)
class FullChain:
    scalar: int
    actions: tuple
    output: int
    table_end: int = 0


def verify(chain):
    """Prove every signed register value, not merely a claimed total cost."""
    if not isinstance(chain, FullChain) or type(chain.scalar) is not int:
        raise ValueError("invalid full-point certificate")
    if not 1 <= chain.scalar < 2**MAX_BITS or len(chain.actions) > MAX_NODES:
        raise ValueError("chain exceeds finite scalar/workspace domain")
    if (
        type(chain.actions) is not tuple
        or type(chain.table_end) is not int
        or not 0 <= chain.table_end <= len(chain.actions)
    ):
        raise ValueError("invalid chain structure")
    values = [1]
    for action in chain.actions:
        if (
            type(action) is not tuple
            or len(action) != 3
            or any(type(v) is not int for v in action)
        ):
            raise ValueError("invalid chain instruction")
        operation, left, right = action
        if type(left) is not int or not 0 <= left < len(values):
            raise ValueError("unavailable left register")
        if operation in (2, 3):
            if right != left:
                raise ValueError("invalid unary register")
            value = operation * values[left]
        elif operation in (4, 5):
            if type(right) is not int or not 0 <= right < len(values):
                raise ValueError("unavailable right register")
            value = (
                values[left] + (1 if operation == 4 else -1) * values[right]
            )
        else:
            raise ValueError("unknown chain operation")
        if not 0 < value <= 2 * chain.scalar + 2:
            raise ValueError("invalid signed intermediate")
        values.append(value)
    if type(chain.output) is not int or not 0 <= chain.output < len(values):
        raise ValueError("invalid output register")
    if values[chain.output] != chain.scalar:
        raise ValueError("incorrect scalar certificate")
    return True


def binary(scalar):
    actions, current = [], 0
    for bit in bin(scalar)[3:]:
        actions.append((2, current, current))
        current = len(actions)
        if bit == "1":
            actions.append((4, current, 0))
            current = len(actions)
    return FullChain(scalar, tuple(actions), current)


def window(scalar, width=4):
    """Exact signed-window graph, including charged odd-table construction."""
    if not 2 <= width <= 7:
        raise ValueError("invalid window width")
    digits, value = [], scalar
    while value:
        digit = value % (1 << width) if value & 1 else 0
        if digit >= 1 << (width - 1):
            digit -= 1 << width
        digits.append(digit)
        value = (value - digit) // 2
    actions, table = [], {1: 0}
    maximum = max(map(abs, digits))
    if maximum > 1:
        actions.append((2, 0, 0))
        twice = len(actions)
        for odd in range(3, maximum + 1, 2):
            actions.append((4, table[odd - 2], twice))
            table[odd] = len(actions)
    table_end = len(actions)
    current = table[digits[-1]]
    for digit in reversed(digits[:-1]):
        actions.append((2, current, current))
        current = len(actions)
        if digit:
            actions.append((4 if digit > 0 else 5, current, table[abs(digit)]))
            current = len(actions)
    result = FullChain(scalar, tuple(actions), current, table_end)
    verify(result)
    return result


def cost(chain, weights=(8, 14, 10)):
    """Frozen symbolic weights, independent of measured routing."""
    return sum(
        {2: weights[0], 3: weights[1], 4: weights[2], 5: weights[2]}[op]
        for op, _, _ in chain.actions
    )


def double_base(scalar, budget, weights=(8, 16, 9)):
    """Bounded DP over rounded /2 and /3 predecessors; binary is a candidate.

    The cap limits compilation rather than changing the requested scalar.
    Unexplored subproblems retain their exact binary fallback. Weights are
    explicit symbolic costs, not a host-specific performance prediction.
    """
    memo = {1: (0, None)}
    expanded = 0

    def solve(value):
        nonlocal expanded
        if value in memo:
            return memo[value]
        fallback = (value.bit_length() - 1) * weights[0] + (
            value.bit_count() - 1
        ) * weights[2]
        if expanded >= 256:
            return fallback, None
        expanded += 1
        budget.consume(16)
        best = fallback, None
        for base in (2, 3):
            for correction in (-1, 0, 1):
                if (value - correction) % base:
                    continue
                predecessor = (value - correction) // base
                if not 1 <= predecessor < value:
                    continue
                cost = (
                    solve(predecessor)[0]
                    + weights[base - 2]
                    + bool(correction) * weights[2]
                )
                if cost < best[0]:
                    best = cost, (predecessor, base, correction)
        memo[value] = best
        return best

    solve(scalar)
    actions = []

    def build(value):
        if value == 1:
            return 0
        choice = memo.get(value, (0, None))[1]
        if choice is None:
            for operation, left, right in binary(value).actions:
                # Fallback nodes form a local SSA graph with shared base P.
                offset = fallback_start
                actions.append(
                    (
                        operation,
                        left + offset if left else 0,
                        right + offset if right else 0,
                    )
                )
            return len(actions)
        predecessor, base, correction = choice
        index = build(predecessor)
        actions.append((base, index, index))
        index = len(actions)
        if correction:
            actions.append((4 if correction == 1 else 5, index, 0))
        return len(actions)

    # build descends before emitting, so its only binary fallback starts at 0.
    fallback_start = 0
    output = build(scalar)
    result = FullChain(scalar, tuple(actions), output)
    verify(result)
    return result


def worked_recipe():
    """ECM at Work's published six-prime low-storage mathematical example.

    Independently construct the register graph for 211*173*139*103*71*61.
    This is one certified block, not the authors' entire offline catalogue.
    """
    actions = []

    def scale(index, count):
        for _ in range(count):
            actions.append((2, index, index))
            index = len(actions)
        return index

    def combine(left, right, subtract=False):
        actions.append((5 if subtract else 4, left, right))
        return len(actions)

    a1 = combine(scale(0, 5), 0, True)
    a2 = combine(scale(a1, 13), 0, True)
    a3 = combine(scale(a2, 16), a1)
    a4 = combine(scale(a3, 4), a3)
    output = combine(scale(a4, 3), a1, True)
    result = FullChain(2263438856281, tuple(actions), output)
    verify(result)
    return result


def differential(scalar, budget, weights=(5, 0, 6)):
    """Compile exact PRAC candidates without the production global cache."""
    if not 1 <= scalar < 2**32:
        raise ValueError("PRAC block exceeds 32 bits")
    budget.consume(32 * 512)
    best = prac._binary_chain(scalar)
    odd = scalar >> ((scalar & -scalar).bit_length() - 1)
    if odd == 1:
        return best
    candidates = set()
    for ratio in prac.RATIO_NUMERATORS:
        middle = (
            odd * ratio + prac.RATIO_DENOMINATOR // 2
        ) // prac.RATIO_DENOMINATOR
        for split in (middle - 1, middle, middle + 1):
            if odd // 2 < split < odd and gcd(odd, split) == 1:
                candidates.add(split)
    for split in sorted(candidates):
        budget.consume(0)
        candidate = prac._prac_chain(scalar, split)
        if candidate.cost(weights[2], weights[0]) < best.cost(
            weights[2], weights[0]
        ):
            best = candidate
    prac.verify_chain(best)
    return best


class ChainStore:
    """Bounded owner store; compilation and failed retention count."""

    def __init__(self):
        self.records = {}
        self.bytes = 4096
        self.hits = self.misses = self.refusals = 0

    def get(
        self, scalar, strategy, budget, *, retain=True, weights=(8, 14, 10)
    ):
        if type(scalar) is not int or not 1 <= scalar < 2**MAX_BITS:
            raise ValueError("invalid scalar")
        if strategy not in ("binary", "window", "double_base", "prac"):
            raise ValueError("unknown chain strategy")
        budget.consume(1)
        key = scalar, strategy, weights
        if retain and key in self.records:
            self.hits += 1
            return self.records[key]
        self.misses += 1
        budget.consume(8 * scalar.bit_length() + 16)
        chain = (
            differential(scalar, budget, weights)
            if strategy == "prac"
            else min(
                (double_base(scalar, budget, weights), window(scalar)),
                key=lambda item: cost(item, weights),
            )
            if strategy == "double_base"
            else window(scalar)
            if strategy == "window"
            else binary(scalar)
        )
        if strategy != "prac":
            verify(chain)
        count = len(
            chain.instructions if strategy == "prac" else chain.actions
        )
        reservation = 1024 + 256 * count
        if retain and self.bytes + reservation <= CACHE_BYTES:
            self.bytes += reservation
            self.records[key] = chain
        else:
            self.refusals += 1
        return chain


def execute(
    chain,
    point,
    add,
    double,
    triple,
    negate,
    budget,
    *,
    normalize=None,
    action_hook=None,
):
    """Execute a certified full-point SSA graph, releasing dead registers."""
    budget.consume(len(chain.actions) + 1)
    verify(chain)
    uses = [0] * (len(chain.actions) + 1)
    for op, left, right in chain.actions:
        uses[left] += 1
        if op in (4, 5):
            uses[right] += 1
    uses[chain.output] += 1
    points = [point]
    table_registers = set()
    for op, left, right in chain.actions[chain.table_end :]:
        if op in (4, 5) and right <= chain.table_end:
            table_registers.add(right)
    for position, (op, left, right) in enumerate(chain.actions):
        budget.consume(32)
        if action_hook is not None:
            action_hook(position + 1)
        if normalize is not None and position == chain.table_end:
            indices = sorted(
                index for index in table_registers if points[index] is not None
            )
            for index, value in zip(
                indices, normalize([points[index] for index in indices])
            ):
                points[index] = value
        if op in (2, 3):
            result = (double if op == 2 else triple)(points[left])
        else:
            result = add(
                points[left],
                points[right] if op == 4 else negate(points[right]),
            )
        points.append(result)
        uses[left] -= 1
        if not uses[left]:
            points[left] = None
        if op in (4, 5):
            uses[right] -= 1
            if not uses[right]:
                points[right] = None
    return points[chain.output]


def smooth_blocks(powers, budget, weights=(8, 14, 10)):
    """Finite ECM-at-Work-style reverse construction and exact prime cover.

    Search 2^a*3^b +/- 1, a=2..12, b=0..6, plus the published worked block.
    Greedy savings select at most 16 compatible blocks; leftover valuations
    are retained exactly. This is a bounded heuristic, never an optimality
    claim or an unbounded offline chain catalogue search.
    """
    remaining = dict(powers)
    candidates = []
    from .curve_chain_data import ROWS

    published = {
        scalar: FullChain(scalar, actions, output)
        for scalar, actions, output in ROWS
    }
    for chain in published.values():
        budget.consume(len(chain.actions) + 1)
        verify(chain)
    values = {
        2**a * 3**b + sign
        for a in range(2, 13)
        for b in range(7)
        for sign in (-1, 1)
    }
    recipe = worked_recipe()
    values.add(recipe.scalar)
    values.update(published)
    for scalar in sorted(values):
        residue, factors = scalar, {}
        for prime, available in powers:
            budget.consume(1)
            if prime * prime > residue:
                break
            part = 1
            while residue % prime == 0:
                residue //= prime
                part *= prime
            if part > available:
                break
            if part > 1:
                factors[prime] = part
        else:
            prime = None
        # Any remaining prime must belong to the declared bound and its full
        # valuation must fit. Reconstruct to reject partially factored values.
        if residue > 1:
            if residue not in remaining or residue > remaining[residue]:
                continue
            factors[residue] = factors.get(residue, 1) * residue
        product = 1
        for part in factors.values():
            product *= part
        if product != scalar or any(
            part > remaining[p] for p, part in factors.items()
        ):
            continue
        chain = published.get(scalar)
        if chain is None:
            chain = (
                recipe
                if scalar == recipe.scalar
                else double_base(scalar, budget, weights)
            )
        saving = sum(
            10 * part.bit_length() for part in factors.values()
        ) - cost(chain, weights)
        if saving > 0:
            candidates.append((saving, scalar, chain, factors))
    selected, used = [], dict.fromkeys(remaining, 1)
    for _, _, chain, factors in sorted(
        candidates, key=lambda row: (-row[0], row[1])
    ):
        if len(selected) == 64:
            break
        if any(remaining[p] % part for p, part in factors.items()):
            continue
        for prime, part in factors.items():
            remaining[prime] //= part
            used[prime] *= part
        selected.append(chain)
    # Integer product equality is the exact action certificate; no torsion
    # factors or supposedly redundant prime powers are silently removed.
    for prime, power in powers:
        budget.consume(1)
        if used[prime] * remaining[prime] != power:
            raise ArithmeticError("incorrect prime-block recombination")
    return tuple(selected), tuple((p, remaining[p]) for p, _ in powers)
