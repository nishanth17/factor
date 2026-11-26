"""Exact QS contracts, with engines imported only when requested."""

from importlib import import_module

_EXPORTS = {
    "BoundedYieldSieveConfig": "extended_policy",
    "ExtendedYieldSieveConfig": "extended_policy",
    "default_siqs_config": "defaults",
    "AtomicRelation": "relations",
    "DoubleLargeSieveConfig": "sieve_collector",
    "GrowingDoubleLargeSieveConfig": "sieve_collector",
    "YieldSieveConfig": "sieve_collector",
    "CombinedYieldSieveConfig": "sieve_collector",
    "CollectionResult": "reference_collector",
    "CombinationResult": "relations",
    "CombinedRelation": "relations",
    "CongruenceResult": "extraction",
    "DependencyExtractor": "extraction",
    "DependencySolver": "linear_algebra",
    "FactorBase": "factor_base",
    "FactorBaseBuild": "factor_base",
    "FactorBaseEntry": "factor_base",
    "FamilyStep": "families",
    "FilteredMatrix": "linear_algebra",
    "Polynomial": "polynomial",
    "PolynomialFamily": "families",
    "PolynomialRoots": "polynomial",
    "PreparedRelations": "extraction",
    "QSJob": "pipeline",
    "QSResult": "pipeline",
    "CountedSIQSConfig": "siqs",
    "SIQSConfig": "siqs",
    "SIQSJob": "siqs",
    "SieveCollector": "sieve_collector",
    "SieveConfig": "sieve_collector",
    "SieveResult": "sieve_collector",
    "a_target": "polynomial",
    "build_factor_base": "factor_base",
    "collect_block": "reference_collector",
    "combine_relations": "relations",
    "extract_dependency": "extraction",
    "family_assignments": "families",
    "filter_matrix": "linear_algebra",
    "modular_square_roots": "factor_base",
    "mpqs_polynomial": "polynomial",
    "parity_bits": "relations",
    "polynomial_roots": "polynomial",
    "prepare_relations": "extraction",
    "qs_polynomial": "polynomial",
    "verify_atomic": "relations",
    "verify_combined": "relations",
    "verify_dependency": "linear_algebra",
}

__all__ = list(_EXPORTS)


def __getattr__(name):
    module = _EXPORTS.get(name)
    if module is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    value = getattr(import_module(f".{module}", __name__), name)
    globals()[name] = value
    return value


def __dir__():
    return sorted(set(globals()) | set(__all__))
