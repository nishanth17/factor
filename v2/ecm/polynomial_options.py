"""Explicit, serializable algorithm choices for the experimental polynomial
path.
"""

from dataclasses import asdict, dataclass


@dataclass(frozen=True)
class PolynomialOptions:
    """Defaults retain the original construction; cutoffs are uncalibrated."""

    evaluation: str = "remainder"
    evaluation_block_size: int = 0
    products: str = "full"
    packing: str = "single"
    monic_products: bool = False
    middle_cutoff: int = 32
    packed_cache_bytes: int = 0
    decode_window: bool = False
    giant_reuse: bool = False
    tree_layout: str = "nested"
    selective_normalization: bool = False
    tight_inverse: bool = False
    target_inverse: bool = False
    crop_windows: bool = False
    prune_clipped: bool = False
    monic_windows: bool = False
    small_kernels: bool = False

    def __post_init__(self):
        for value, choices in (
            (self.evaluation, ("remainder", "scaled")),
            (self.products, ("full", "windowed", "clipped")),
            (
                self.packing,
                ("single", "two_point", "reciprocal", "four_point"),
            ),
            (self.tree_layout, ("nested", "flat")),
        ):
            if type(value) is not str or value not in choices:
                raise ValueError("unknown POLYNOMIAL polynomial algorithm")
        if (
            type(self.evaluation_block_size) is not int
            or not 0 <= self.evaluation_block_size <= 8192
            or type(self.middle_cutoff) is not int
            or not 8 <= self.middle_cutoff <= 256
            or type(self.monic_products) is not bool
            or type(self.decode_window) is not bool
            or type(self.giant_reuse) is not bool
            or type(self.packed_cache_bytes) is not int
            or not 0 <= self.packed_cache_bytes <= 64 * 2**20
        ):
            raise ValueError("invalid POLYNOMIAL polynomial option")
        if self.products == "full" and self.middle_cutoff != 32:
            raise ValueError(
                "middle cutoff requires windowed/clipped products"
            )
        if any(
            type(value) is not bool
            for value in (
                self.selective_normalization,
                self.tight_inverse,
                self.target_inverse,
                self.crop_windows,
                self.prune_clipped,
                self.monic_windows,
                self.small_kernels,
            )
        ):
            raise ValueError("invalid POLYNOMIAL redundant-work option")

    @classmethod
    def from_dict(cls, value):
        """Reject partial or misspelled frozen configurations."""
        if not isinstance(value, dict) or set(value) != set(asdict(cls())):
            raise ValueError("freeze must contain every polynomial option")
        return cls(**value)


def checked_options(options):
    if options is None:
        return PolynomialOptions()
    if not isinstance(options, PolynomialOptions):
        raise TypeError("expected PolynomialOptions")
    return options
