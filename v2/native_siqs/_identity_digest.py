"""SHA-256 identities through a registered macOS ABI and readonly bytes."""

import sys

_MAX_SYSTEM_LENGTH = (1 << 32) - 1
_native_sha256 = None
_system = None

if sys.platform == "darwin":
    try:
        from ._identity_digest_abi import ffi as _ffi

        _system = _ffi.dlopen("/usr/lib/system/libcommonCrypto.dylib")
        _native_sha256 = _system.CC_SHA256
    except (ImportError, OSError, AttributeError):
        _native_sha256 = None


def _fallback(data):
    from hashlib import sha256

    return sha256(data).hexdigest()


def sha256_hex(data):
    """Hash bytes exactly, with a standard fallback for unavailable APIs."""
    # CommonDigest.h gives CC_LONG exactly 32 bits. Never narrow an unchecked
    # Python length. The registered ABI avoids a runtime declaration parser.
    if _native_sha256 is None or len(data) > _MAX_SYSTEM_LENGTH:
        return _fallback(data)

    # A readonly view retains the input through this synchronous call without
    # copying large source/dependency images through ctypes.c_char_p.
    view = _ffi.from_buffer("const unsigned char[]", data)
    output = _ffi.new("unsigned char[32]")
    if _native_sha256(view, len(data), output) != output:
        raise RuntimeError("system SHA-256 failed")
    return _ffi.buffer(output, 32)[:].hex()
