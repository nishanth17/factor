"""Compatibility import for explicitly selected native SIQS parameters."""

import sys

from ..native_siqs import parameters as _parameters

sys.modules[__name__] = _parameters
