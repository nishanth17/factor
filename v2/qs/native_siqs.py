"""Compatibility import for the explicitly selected native SIQS engine."""

import sys

from .. import native_siqs as _native_siqs

# Share the module as well as its classes, preserving patched load paths and
# one class identity regardless of which public import name is used first.
sys.modules[__name__] = _native_siqs
