"""Generate exact paired continuation descriptors for the wheel-630 image."""

from collections import defaultdict
from itertools import count, islice
from math import gcd

from ...common.prime_sieve import prime_sieve

B1 = 10_000
STRICT_B2 = 554_000
EXTENDED_B2 = 618_000
WHEEL = 630
SPAN = 945


def _reference_orders(primes):
    """Enumerate the above-bound orders represented by the linear grid."""
    # The measured reference rectangle has 128 babies and four blocks
    # of 128 giants. Signs account for the even Montgomery x-coordinate.
    babies = tuple(
        islice((7 * j for j in count(1, 6) if gcd(j, 1020) == 1), 128)
    )
    giants = islice((1020 * i for i in count(3) if i % 7), 512)
    return {
        order
        for center in giants
        for baby in babies
        for order in (center + baby, abs(center - baby))
        if STRICT_B2 < order and order in primes
    }


def _paired_terms(primes):
    """Match compatible signs without increasing the maximum baby offset."""
    residues = defaultdict(list)
    for prime in sorted(primes):
        residues[prime % (2 * WHEEL)].append(prime)

    paired = set()
    terms = []
    for residue in range(1, WHEEL):
        left = iter(residues[residue])
        right = iter(residues[2 * WHEEL - residue])
        p, q = next(left, None), next(right, None)
        # Both lists are ordered. Pairing the earliest compatible entries
        # leaves every later compatible match available after uncrossing.
        while p is not None and q is not None:
            if p + 2 * SPAN < q:
                p = next(left, None)
            elif q + 2 * SPAN < p:
                q = next(right, None)
            else:
                terms.append(((p + q) // 2, abs(p - q) // 2, 3))
                paired.update((p, q))
                p, q = next(left, None), next(right, None)

    for p in primes - paired:
        center = (p + WHEEL // 2) // WHEEL * WHEEL
        terms.append((center, abs(p - center), 1 if p < center else 2))
    terms.sort()
    return terms


def _encode(terms, slots, expected):
    """Pack each term as signs and a slot delta within its center."""
    stream = bytearray()
    covered = []
    center, previous_slot = 0, 0
    for multiple, offset, signs in terms:
        index, remainder = divmod(multiple, WHEEL)
        slot = slots[offset]
        if index != center:
            delta = index - center
            if not 0 < delta <= 255:
                raise ValueError("paired center delta exceeds one byte")
            stream.extend((0, delta))
            center, previous_slot = index, 0

        gap = slot - previous_slot
        if remainder or gap <= 0:
            raise ValueError("invalid ordered paired descriptor")
        if gap < 64:
            stream.append((gap << 2) | signs)
        else:
            stream.extend((signs, slot))
        previous_slot = slot
        if signs & 1:
            covered.append(multiple - offset)
        if signs & 2:
            covered.append(multiple + offset)

    if len(covered) != len(expected) or set(covered) != expected:
        raise ValueError("paired descriptors changed their exact prime set")
    return stream


def _array(stream, name, ctype, values):
    stream.write(f"static const {ctype} {name}[] = {{\n")
    for first in range(0, len(values), 18):
        stream.write(
            "    " + ", ".join(map(str, values[first : first + 18])) + ",\n"
        )
    stream.write("};\n")


def write_header(stream):
    """Write the checked handoff tables without invoking a factorer."""
    primes = set(prime_sieve(EXTENDED_B2))
    strict = {prime for prime in primes if B1 < prime <= STRICT_B2}
    extra = _reference_orders(primes)
    if len(extra) != 4350 or max(extra) != 617_959:
        raise ValueError("the measured linear coverage grid changed")

    offsets = [0] + [j for j in range(1, SPAN + 1) if gcd(j, WHEEL) == 1]
    slots = [0] * (SPAN + 1)
    for index, offset in enumerate(offsets):
        slots[offset] = index

    stream.write("/* Generated from the checked wheel-630 geometry. */\n")
    stream.write("#ifdef REF_REPACKED_TERM_STREAMS\n")
    _array(stream, "ref_repacked_offsets", "uint16_t", offsets)
    for bound, orders in ((STRICT_B2, strict), (EXTENDED_B2, strict | extra)):
        terms = _paired_terms(orders)
        stream.write(f"#define REF_REPACKED_{bound}_COUNT {len(terms)}u\n")
        _array(
            stream,
            f"ref_repacked_{bound}",
            "uint8_t",
            _encode(terms, slots, orders),
        )
    stream.write("#else\n")
    _array(stream, "ref_repacked_slots", "uint8_t", slots)
    stream.write("#endif\n")
