"""Compatibility name; the complete implementation lives under v2.qs."""

import sys

from .qs import native_siqs
from .qs.native_siqs._compat import install

install(__name__)
sys.modules[__name__] = native_siqs
