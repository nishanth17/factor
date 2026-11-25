"""Explicit starting parameters for the separate native SIQS engine."""

from dataclasses import dataclass
from math import gcd

# Starting SIQS parameter rows through 90 digits. These are starting points
# for this engine, not tuned Factor defaults. The byte
# reporting heuristic changes discovery, never exact relation validation.
_ROWS = (
    (120, 375, 50, 1, 0, 0),
    (140, 828, 50, 1, 0, 0),
    (148, 1028, 60, 1, 0, 0),
    (165, 1472, 300, 1, 55, 0),
    (181, 3136, 300, 1, 62, 0),
    (198, 5872, 300, 1, 69, 0),
    (215, 6512, 300, 1, 73, 162),
    (232, 8000, 300, 1, 71, 162),
    (248, 14944, 300, 2, 76, 172),
    (265, 19842, 300, 2, 80, 176),
    (281, 26746, 300, 3, 85, 174),
    (298, 35232, 350, 3, 89, 174),
    (310, 56071, 350, 3, 94, 174),
)


@dataclass(frozen=True)
class NativeSIQSConfig:
    """Opt-in search limits; no existing SIQS configuration is modified.

    A cancelled native collection is discarded after all threads join. This
    initial engine deliberately does not claim checkpoint compatibility with
    the retained Python/packet backend.
    """

    factor_base_size: int
    blocks: int
    large_prime_multiplier: int
    threshold: int
    dlp_exponent100: int
    small_prime_cutoff: int = 256
    dlp_denominator: int = 1
    dlp_min_digits: int = 70
    threads: int = 4
    seed: int = 104729
    multiplier: int = 0
    max_polynomials: int = 2_000_000
    max_relations: int = 1_000_000
    row_excess: int = 64

    def __post_init__(self):
        limits = {
            "factor_base_size": (128, 60000),
            "blocks": (1, 8),
            "large_prime_multiplier": (1, 1000),
            "threshold": (1, 127),
            "dlp_exponent100": (0, 3400),
            "dlp_denominator": (1, 17),
            "dlp_min_digits": (0, 90),
            "small_prime_cutoff": (2, 1024),
            "threads": (1, 64),
            "seed": (0, 2**64 - 1),
            "multiplier": (0, 255),
            "max_polynomials": (1, 2**32 - 1),
            "max_relations": (128, 2**24),
            "row_excess": (1, 4096),
        }
        for name, (low, high) in limits.items():
            value = getattr(self, name)
            if type(value) is not int or not low <= value <= high:
                raise ValueError(f"{name} must be an integer in {low}..{high}")
        if self.max_relations < self.factor_base_size + 1 + self.row_excess:
            raise ValueError("relation capacity is below the row target")
        if self.dlp_exponent100 and not (
            100 * self.dlp_denominator
            <= self.dlp_exponent100
            <= 200 * self.dlp_denominator
        ):
            raise ValueError("DLP exponent must be zero or between 1 and 2")

    @classmethod
    def for_input(cls, n, **overrides):
        """Interpolate by input bit length, without consulting its factors."""
        if type(n) is not int or n < 2 or not 120 <= n.bit_length() <= 299:
            raise ValueError("native SIQS table covers 120..299 input bits")
        bits = n.bit_length()
        upper = next(i for i, row in enumerate(_ROWS) if row[0] >= bits)
        a, b = _ROWS[max(0, upper - 1)], _ROWS[upper]
        distance = b[0] - a[0]

        def ratio(column):
            if not distance:
                return b[column], 1
            numerator = a[column] * (b[0] - bits)
            numerator += b[column] * (bits - a[0])
            return numerator, distance

        def interpolate(column, *, nearest=False):
            numerator, denominator = ratio(column)
            if nearest:
                return (2 * numerator + denominator) // (2 * denominator)
            return numerator // denominator

        # get_params rounds B up to 16; siqs_static_init adds another 16
        # even when aligned. B includes a sign entry; this engine's FB does
        # not, so the real-prime count is one less than that final dimension.
        size = (interpolate(1) + 15) // 16 * 16 + 15
        # Interval/LP multipliers use the bracketing mean. TF
        # interpolation is used only when both endpoints specify a value.
        threshold = (
            interpolate(4, nearest=True) if a[4] and b[4] else 0
        ) or max(24, (bits - 1) // 2 + 14 - 25 - 21)
        exponent, denominator = ratio(5) if a[5] and b[5] else (0, 1)
        common = gcd(exponent, denominator)
        values = dict(
            factor_base_size=size,
            blocks=(a[3] + b[3] + 1) // 2,
            large_prime_multiplier=(a[2] + b[2] + 1) // 2,
            threshold=threshold,
            dlp_exponent100=exponent // common,
            dlp_denominator=denominator // common,
        )
        values.update(overrides)
        return cls(**values)


# Existing pickles continue to resolve through the compatibility module.
NativeSIQSConfig.__module__ = "v2.qs.native_siqs_parameters"
