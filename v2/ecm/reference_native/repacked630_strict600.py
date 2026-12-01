"""Generate ready-to-copy descriptors for strict 10K/600K pairing."""

from math import gcd

from ...common.prime_sieve import prime_sieve
from .repacked630 import B1, SPAN, WHEEL, _array, _paired_terms

B2 = 600_000


def write_header(stream):
    """Pack each ordered comparison into the native wheel-630 record."""
    expected = {prime for prime in prime_sieve(B2) if prime > B1}
    records, orders = [], []
    previous = (0, 0)
    for center, offset, signs in _paired_terms(expected):
        index, remainder = divmod(center, WHEEL)
        if (
            remainder
            or not 0 < index <= 65535
            or not 0 < offset <= SPAN
            or gcd(offset, WHEEL) != 1
            or not 1 <= signs <= 3
            or (center, offset) <= previous
        ):
            raise ValueError("invalid strict 600K paired descriptor")
        previous = center, offset
        # The low bits hold a baby offset and the top two hold its signs.
        # The center counts wheel periods so the layout tag stays free.
        records.append((signs << 30) | (index << 12) | offset)
        if signs & 1:
            orders.append(center - offset)
        if signs & 2:
            orders.append(center + offset)

    if len(orders) != len(expected) or set(orders) != expected:
        raise ValueError("strict 600K descriptors changed their prime set")

    stream.write("/* Generated strict 10K/600K wheel-630 descriptors. */\n")
    _array(stream, "ref_repacked_strict600", "uint32_t", records)
