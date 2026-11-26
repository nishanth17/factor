"""Lazy aliases for the former top-level package and build command."""

import sys
from importlib import import_module
from importlib.util import spec_from_loader


class _Alias:
    def __init__(self, old):
        self.old = old
        self._specs = {}

    def find_spec(self, fullname, path=None, target=None):
        if fullname.removeprefix(self.old + ".") in (
            "parameters",
            "recipes",
            "execution",
            "build",
            "_identity_digest",
            "_identity_digest_abi",
        ) and fullname.startswith(self.old + "."):
            return spec_from_loader(fullname, self, origin=__file__)
        return None

    def create_module(self, spec):
        module = import_module(__package__ + spec.name.removeprefix(self.old))
        self._specs[spec.name] = module.__spec__
        return module

    def exec_module(self, module):
        # Import machinery assigns the alias spec to the shared object.
        # Restore its canonical spec for subsequent imports and runpy.
        module.__spec__ = self._specs.pop(module.__spec__.name)

    def get_code(self, fullname):
        if fullname != self.old + ".build":
            raise ImportError("only the SIQS builder is executable")
        return compile(
            "from v2.qs.native_siqs.build import main\nmain()\n",
            "<native-siqs compatibility command>",
            "exec",
        )


def install(old):
    """Install once, only for callers importing the former package name."""
    if not any(isinstance(finder, _Alias) for finder in sys.meta_path):
        sys.meta_path.insert(0, _Alias(old))
    for name in ("parameters", "_identity_digest", "_identity_digest_abi"):
        current = __package__ + "." + name
        if current in sys.modules:
            sys.modules[old + "." + name] = sys.modules[current]
