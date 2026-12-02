"""Heuristic DLP rejection with exact publication safeguards."""

import hashlib
import json
import math
import os
import random
import subprocess
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from v2.qs.native_siqs import NativeSIQS, NativeSIQSConfig


def strong_witnesses(value, bases):
    """Independent integer predicate with the native small-prime prefilter."""
    if value < 2:
        return False
    for prime in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if value % prime == 0:
            return value == prime

    odd, shifts = value - 1, 0
    while odd % 2 == 0:
        odd //= 2
        shifts += 1

    for base in bases:
        if base % value == 0:
            continue
        residue = pow(base, odd, value)
        if residue in (1, value - 1):
            continue
        for _ in range(shifts - 1):
            residue = residue * residue % value
            if residue == value - 1:
                break
        else:
            return False
    return True


@unittest.skipUnless(
    os.environ.get("FACTOR_NATIVE_SIQS_BUILD"),
    "explicit native SIQS build not selected",
)
class NativeDLPRejectionTests(unittest.TestCase):
    bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    number = (
        3769859261608038995436223980485720541822813250615483112470266436399997
    )

    @classmethod
    def setUpClass(cls):
        directory = Path(os.environ["FACTOR_NATIVE_SIQS_BUILD"])
        manifest = json.loads((directory / "manifest.json").read_text())
        cls.enabled = manifest.get("dlp_base2_reject", False)
        if not cls.enabled:
            return

        from cffi import FFI

        temporary = tempfile.TemporaryDirectory(prefix="factor-dlp-test-")
        cls.addClassCleanup(temporary.cleanup)
        cls.directory = Path(temporary.name)
        library = cls.directory / "libfactor_siqs.dylib"
        fixture = Path(__file__).resolve().parent / "native/dlp_base2_gate.c"
        command = list(manifest["command"])
        (sieve_index,) = (
            i
            for i, argument in enumerate(command)
            if Path(argument).parts[-2:] == ("siqs", "sieve.c")
        )
        original = Path(command[sieve_index]).parents[1]
        checkout = fixture.parents[2] / "qs/native"
        # A packaged recipe can record a different checkout. Match its sources
        # before replaying its flags against the fixture and the local C tree.
        for name, digest in manifest["source"].items():
            if (
                hashlib.sha256((checkout / name).read_bytes()).hexdigest()
                != digest
            ):
                raise ValueError(f"native SIQS fixture source differs: {name}")
        for i, argument in enumerate(command):
            path = Path(argument)
            if path.is_relative_to(original):
                command[i] = str(checkout / path.relative_to(original))

        command[sieve_index] = str(fixture)
        command[command.index("-o") + 1] = str(library)
        identity = "-Wl,-install_name,@rpath/" + cls.directory.name
        existing = next(
            (
                i
                for i, arg in enumerate(command)
                if arg.startswith("-Wl,-install_name,")
            ),
            None,
        )
        if existing is None:
            command.insert(1, identity)
        else:
            command[existing] = identity
        subprocess.run(command, check=True, capture_output=True, timeout=15)

        fixture_manifest = dict(
            manifest,
            command=command,
            library_sha256=hashlib.sha256(library.read_bytes()).hexdigest(),
        )
        binding = fixture_manifest.get("abi_binding")
        if binding is not None:
            name = binding["file"]
            (cls.directory / name).write_bytes((directory / name).read_bytes())
        (cls.directory / "manifest.json").write_text(
            json.dumps(fixture_manifest)
        )
        cls.ffi = FFI()
        cls.ffi.cdef("""
            int nqs_test_dlp_gate(void *, uint64_t);
            int nqs_test_dlp_predicate(uint64_t);
            int nqs_test_dlp_prime(uint64_t);
        """)
        cls.lib = cls.ffi.dlopen(str(library))
        cls.addClassCleanup(cls.ffi.dlclose, cls.lib)

    def setUp(self):
        if not self.enabled:
            self.skipTest("probable-prime DLP rejection not selected")

    def gate(self, owner, value):
        address = int(owner.ffi.cast("uint64_t", owner.context))
        return self.lib.nqs_test_dlp_gate(
            self.ffi.cast("void *", address), value
        )

    def test_first_witness_is_not_a_primality_certificate(self):
        rng = random.Random(1655)
        values = list(range(2001)) + [rng.getrandbits(64) for _ in range(600)]
        values += [
            1373653,
            25326001,
            3215031751,
            341550071728321,
            3825123056546413051,
            2**32 - 1,
            2**32 + 1,
            2**63 - 1,
            2**63,
            2**63 + 1,
            2**64 - 59,
            2**64 - 1,
        ]
        for value in values:
            probable = strong_witnesses(value, (2,))
            exact = strong_witnesses(value, self.bases)
            if value <= 2000:
                self.assertEqual(
                    exact,
                    value >= 2
                    and all(
                        value % d for d in range(2, math.isqrt(value) + 1)
                    ),
                )
            self.assertEqual(self.lib.nqs_test_dlp_predicate(value), probable)
            self.assertEqual(self.lib.nqs_test_dlp_prime(value), exact)
            self.assertTrue(not exact or probable)

        pseudo = 10670053 * 32010157
        self.assertEqual(pseudo, 341550071728321)
        self.assertEqual(self.lib.nqs_test_dlp_predicate(pseudo), 1)
        self.assertEqual(self.lib.nqs_test_dlp_prime(pseudo), 0)
        with ThreadPoolExecutor(max_workers=4) as pool:
            results = list(
                pool.map(self.lib.nqs_test_dlp_predicate, values[-12:] * 4)
            )
        self.assertEqual(
            results,
            [int(strong_witnesses(value, (2,))) for value in values[-12:] * 4],
        )

    def test_bounded_skip_exact_fallback_and_cancellation(self):
        config = NativeSIQSConfig.for_input(
            self.number,
            threads=1,
            factor_base_size=9007,
            threshold=73,
            dlp_exponent100=200,
            dlp_denominator=1,
            dlp_min_digits=0,
        )
        with NativeSIQS(
            self.number, config, build_directory=self.directory
        ) as owner:
            pmax = owner.snapshot()["pmax"]
            bound = pmax * config.large_prime_multiplier
            pseudo = 341550071728321
            self.assertTrue(pmax < 10670053 <= 32010157 <= bound)
            self.assertTrue(pmax**2 < pseudo <= bound**2)
            self.assertEqual(self.gate(owner, pseudo), 0)

            self.assertTrue(
                owner.lib.nqs_debug_audit_recovery(owner.context, 1)
            )
            self.assertEqual(self.gate(owner, pseudo), 1)
            counts = owner.ffi.new("uint64_t[4]")
            self.assertTrue(
                owner.lib.nqs_debug_recovery_counts(owner.context, counts, 4)
            )
            self.assertEqual(list(map(int, counts)), [0, 0, 0, 1])
            self.assertTrue(
                owner.lib.nqs_debug_audit_recovery(owner.context, 0)
            )
            self.assertEqual(self.gate(owner, pseudo), 0)
            for invalid in (0, 1, pmax**2, bound**2 + 1):
                self.assertEqual(self.gate(owner, invalid), -1)
            owner.cancel()
            self.assertEqual(self.gate(owner, pseudo), -1)

        number = (2**61 - 1) ** 2
        config = NativeSIQSConfig.for_input(
            number,
            threads=1,
            multiplier=1,
            factor_base_size=128,
            large_prime_multiplier=1000,
            dlp_exponent100=200,
            dlp_min_digits=0,
        )
        with NativeSIQS(
            number, config, build_directory=self.directory
        ) as owner:
            pmax = owner.snapshot()["pmax"]
            prime = pmax + 1
            while not strong_witnesses(prime, self.bases):
                prime += 1
            value = prime**2
            self.assertTrue(pmax**2 < value <= pmax * 1000)
            self.assertEqual(self.gate(owner, value), 1)
            self.assertTrue(
                owner.lib.nqs_debug_audit_recovery(owner.context, 1)
            )
            self.assertEqual(self.gate(owner, value), 1)
        self.assertEqual(
            self.lib.nqs_test_dlp_gate(self.ffi.NULL, 341550071728321), -1
        )
