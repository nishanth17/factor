"""Cold import isolation and compatibility for the explicit native backend."""

import subprocess
import sys
import unittest


class NativeImportTests(unittest.TestCase):
    def test_build_commands_keep_both_import_paths(self):
        for module in ("v2.native_siqs.build", "v2.qs.native_siqs.build"):
            result = subprocess.run(
                [sys.executable, "-B", "-m", module, "--help"],
                capture_output=True,
                text=True,
                timeout=10,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("--gmp-prefix", result.stdout)

    def test_old_submodule_import_preserves_canonical_loader(self):
        self.run_fresh(
            "import v2.native_siqs.build as old\n"
            "import v2.qs.native_siqs.build as current\n"
            "assert old is current\n"
            "assert current.__spec__.name == 'v2.qs.native_siqs.build'\n"
            "import sys, runpy\n"
            "sys.argv = ['builder', '--help']\n"
            "runpy.run_module('v2.qs.native_siqs.build', "
            "run_name='__main__')\n"
        )

    def test_lazy_qs_exports_preserve_object_identity(self):
        self.run_fresh(
            "from importlib import import_module\n"
            "import v2.qs as qs\n"
            "for name, module in qs._EXPORTS.items():\n"
            "    assert getattr(qs, name) is getattr(\n"
            "        import_module('v2.qs.' + module), name)\n"
            "assert set(qs.__all__) <= set(dir(qs))\n"
        )

    def run_fresh(self, program):
        result = subprocess.run(
            [sys.executable, "-B", "-c", program],
            capture_output=True,
            text=True,
            timeout=10,
        )
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_direct_import_avoids_legacy_qs_and_cffi_parser(self):
        self.run_fresh(
            "import sys\n"
            "before = set(sys.modules)\n"
            "from v2.native_siqs import NativeSIQS, NativeSIQSConfig\n"
            "assert 'v2.qs' in sys.modules\n"
            "engines = ('siqs', 'sieve_collector', 'linear_algebra', "
            "'pipeline')\n"
            "assert not any('v2.qs.' + k in sys.modules for k in engines)\n"
            "added = set(sys.modules) - before\n"
            "assert 'cffi' not in added\n"
            "config = NativeSIQSConfig.for_input(10**69, threads=10)\n"
            "assert config.threads == 10\n"
        )

    @unittest.skipUnless(sys.platform == "darwin", "macOS digest fast path")
    def test_native_identity_does_not_import_ssl(self):
        self.run_fresh(
            "import sys\n"
            "from v2.execution.budget import Budget\n"
            "from v2.native_siqs import _identity_digest as digest\n"
            "assert digest._native_sha256 is not None\n"
            "assert digest.sha256_hex(b'abc') == "
            "'ba7816bf8f01cfea414140de5dae2223b0"
            "0361a396177a9cb410ff61f20015ad'\n"
            "assert 'hashlib' not in sys.modules\n"
            "assert 'cffi' not in sys.modules\n"
            "assert not any(k.startswith(('_cffi_ssl', '_hashlib')) "
            "for k in sys.modules)\n"
        )

    def test_native_first_preserves_aliases_pickles_and_load_path(self):
        self.check_compatibility(native_first=True)

    def test_compatibility_first_preserves_identity(self):
        self.check_compatibility(native_first=False)

    def check_compatibility(self, *, native_first):
        imports = [
            "import v2.native_siqs as direct\n",
            "import v2.qs.native_siqs as legacy\n",
        ]
        if not native_first:
            imports.reverse()
        self.run_fresh(
            "import pickle\n"
            + "".join(imports)
            + "import v2.qs.native_siqs_parameters as old_parameters\n"
            "from v2.native_siqs import parameters\n"
            "assert direct is legacy\n"
            "assert parameters is old_parameters\n"
            "assert direct.NativeSIQSConfig is parameters.NativeSIQSConfig\n"
            "config = parameters.NativeSIQSConfig.for_input(10**69)\n"
            "copy = pickle.loads(pickle.dumps(config))\n"
            "assert type(copy) is type(config) and copy == config\n"
            "assert type(config).__module__ == "
            "'v2.qs.native_siqs_parameters'\n"
            "result = direct.NativeSIQSResult('exhausted', (), (), {})\n"
            "assert pickle.loads(pickle.dumps(result)) == result\n"
            "original = direct.SOURCE\n"
            "legacy.SOURCE = None\n"
            "assert direct.SOURCE is None\n"
            "legacy.SOURCE = original\n"
            "assert (original / 'siqs/siqs.h').is_file()\n"
        )
