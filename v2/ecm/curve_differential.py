"""curve-package reuse of production compact certificates, batch guards and
recovery.
"""

from math import gcd
from types import SimpleNamespace

from . import chain_records as records
from . import prac


def compact(chain):
    """Last-use allocation, then independent scalar/frontier verification."""
    prac.verify_chain(chain)
    uses = [0] * (len(chain.instructions) + 1)
    uses[chain.output] += 1
    for operands in chain.instructions:
        for node in operands:
            if node >= 0:
                uses[node] += 1
    slots, free, code, count = {0: 0}, [], bytearray(), 1
    for index, operands in enumerate(chain.instructions, 1):
        encoded = [
            slots[node] if node >= 0 else records.DOUBLE for node in operands
        ]
        for node in operands:
            if node >= 0:
                uses[node] -= 1
                if not uses[node]:
                    free.append(slots.pop(node))
        if free:
            dest = free.pop()
        else:
            dest, count = count, count + 1
        if count > records.MAX_POINTS:
            raise ValueError("differential live-register cap exceeded")
        slots[index] = dest
        code.extend((dest, *encoded))
    record = records.Record(
        chain.scalar, bytes(code), slots[chain.output], count
    )
    records.verify(record)
    versions, propagated = [None] * count, set()
    versions[0] = (0, 1)
    for index, (dest, left, _, difference) in enumerate(
        records.instructions(record), 1
    ):
        propagated.update(
            versions[left if difference == records.DOUBLE else difference]
        )
        versions[dest] = 2 * index, 2 * index + 1
    propagated.update(versions[record.output])
    masks = bytes(
        int(2 * i not in propagated) | (int(2 * i + 1 not in propagated) << 1)
        for i in range(len(chain.instructions) + 1)
    )
    records.verify_frontier(record, masks)
    return record, masks


class Plans:
    """One MiB of compact actions; no point or curve constants retained."""

    def __init__(self, store, weights=(5, 0, 6)):
        self.store, self.cache, self.used = store, {}, 4096
        self.weights = weights

    def get(self, scalar, family, budget, retain=True):
        budget.consume(1)
        key = scalar, family
        if retain and key in self.cache:
            return self.cache[key]
        row = None
        if family in ("lucas", "cf"):
            from . import cf_data, chain_data

            rows = cf_data.CF if family == "cf" else chain_data.LUCAS
            budget.consume(len(rows))
            row = next((item for item in rows if item[0] == scalar), None)
        if row is None:
            chain = self.store.get(
                scalar, "prac", budget, retain=retain, weights=self.weights
            )
            budget.consume(8 * len(chain.instructions) + 1)
            result = compact(chain)
        else:
            scalar, code, masks, output, slots = row
            budget.consume(4 * len(code) + slots + 1)
            record = records.Record(scalar, code, output, slots)
            records.verify_frontier(record, masks)
            result = record, masks
        record, masks = result
        reserve = 1024 + 128 * len(record.code)
        if retain and self.used + reserve <= 1024**2:
            self.cache[key] = result
            self.used += reserve
        return result


def batch(
    powers,
    point,
    n,
    coefficient,
    budget,
    plans,
    add,
    double,
    *,
    family="prac",
    retain=True,
    pooled=True,
):
    """Batch <=16 exact prime powers; retain failed work and unit replay.

    The frontier proof applies to both canonical Montgomery and the translated
    cubic: doubling propagates X*Z into Z; addition propagates the known
    difference's Z into X and X into Z. No curve-specific proof is elided.
    """
    if not 1 <= len(powers) <= 16:
        raise ValueError("differential chunk exceeds batch16")
    engine = SimpleNamespace(
        ecm=SimpleNamespace(point_add=add, point_double=double),
        prac=prac,
        gcd=gcd,
    )
    original, product = point, 1
    if pooled:
        for _, power in powers:
            record, masks = plans.get(power, family, budget, retain)
            points = [None] * record.slots
            points[0] = point
            product = records._factor(product, point, masks[0]) % n
            for index, (dest, left, right, difference) in enumerate(
                records.instructions(record), 1
            ):
                budget.consume(16)
                result = (
                    double(*points[left], n, coefficient)
                    if difference == records.DOUBLE
                    else add(
                        *points[left], *points[right], *points[difference], n
                    )
                )
                product = records._factor(product, result, masks[index]) % n
                points[dest] = result
            point = points[record.output]
        budget.consume(2)
        if gcd(product * point[0] * point[1], n) == 1:
            return point, None, False
    # Prime-unit replay inspects every X/Z before overwriting and can expose
    # split factors even when a whole power or the aggregate saturated.
    point = original
    for prime, power in powers:
        if not pooled:
            record, _ = plans.get(power, family, budget, retain)
            budget.consume(8 * len(record.code) + 32 * power.bit_length() + 16)
            saved = point
            try:
                point = records.Executor(record, engine)(point, n, coefficient)
                if gcd(point[1], n) == 1:
                    continue
            except prac.NonunitPointError as error:
                if error.factor:
                    return None, error.factor, True
            point = saved
        record, _ = plans.get(prime, family, budget, retain)
        strict = records.Executor(record, engine)
        while power > 1:
            budget.consume(8 * len(record.code) + 32 * prime.bit_length() + 16)
            try:
                point = strict(point, n, coefficient)
            except prac.NonunitPointError as error:
                return None, error.factor, True
            divisor = gcd(point[1], n)
            if divisor != 1:
                return None, divisor if divisor < n else None, True
            power //= prime
    return point, None, True
