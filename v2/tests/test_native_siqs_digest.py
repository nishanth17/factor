"""Exact build identities and ownership at the system digest boundary."""

import hashlib
import sys
import unittest
from concurrent.futures import ThreadPoolExecutor
from unittest.mock import patch

from v2.qs.native_siqs import _identity_digest as digest


class IdentityDigestTests(unittest.TestCase):
    def test_standard_vectors_and_binary_boundaries(self):
        vectors = [b"", b"abc", b"a" * 1_000_000]
        for size in (1, 31, 32, 55, 56, 63, 64, 65, 127, 128, 129, 4096):
            vectors.append(bytes((i * 73 + 19) & 255 for i in range(size)))

        for data in vectors:
            with self.subTest(size=len(data)):
                self.assertEqual(
                    digest.sha256_hex(data), hashlib.sha256(data).hexdigest()
                )

    def test_unavailable_system_keeps_exact_identity(self):
        with patch.object(digest, "_native_sha256", None):
            self.assertEqual(
                digest.sha256_hex(b"fallback\0bytes"),
                hashlib.sha256(b"fallback\0bytes").hexdigest(),
            )

    def test_length_is_checked_before_narrowing_to_cc_long(self):
        class WiderThanCCLong:
            def __len__(self):
                return 1 << 32

        data = WiderThanCCLong()
        with (
            patch.object(digest, "_native_sha256") as native,
            patch.object(digest, "_fallback", return_value="wide") as fallback,
        ):
            self.assertEqual(digest.sha256_hex(data), "wide")
            native.assert_not_called()
            fallback.assert_called_once_with(data)

    @unittest.skipUnless(
        sys.platform == "darwin" and digest._native_sha256 is not None,
        "macOS system digest unavailable",
    )
    def test_system_failure_is_not_accepted_as_an_identity(self):
        with patch.object(digest, "_native_sha256", return_value=None):
            with self.assertRaisesRegex(RuntimeError, "system SHA-256 failed"):
                digest.sha256_hex(b"failure")

        self.assertEqual(
            digest.sha256_hex(b"healthy"),
            hashlib.sha256(b"healthy").hexdigest(),
        )

    def test_concurrent_calls_have_independent_outputs(self):
        inputs = [bytes([i]) * (4093 + i) for i in range(32)]
        expected = [hashlib.sha256(data).hexdigest() for data in inputs]

        with ThreadPoolExecutor(max_workers=4) as executor:
            actual = list(executor.map(digest.sha256_hex, inputs))

        self.assertEqual(actual, expected)
