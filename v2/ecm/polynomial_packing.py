"""Exact experimental integer packing; no field operations or factorers."""


class PackingMixin:
    """Private helpers owned and charged by PolynomialKernel."""

    def _init_packing(self):
        self.cache_bytes = 0
        self.pack_cache = None
        if self.options.packed_cache_bytes:
            from collections import OrderedDict

            self.pack_cache = OrderedDict()

    def _pack(self, values, slot):
        """Cache by immutable content and radix, never by mutable list id."""
        size = 512 + len(values) * (2 * slot + 128 + self.n.bit_length() // 8)
        cache = self.pack_cache
        key = None
        if cache is not None and size <= self.options.packed_cache_bytes:
            self.charge("cache_coefficients", len(values))
            key = (slot, tuple(values))
            if key in cache:
                self.charge("cache_hits", 1)
                cache.move_to_end(key)
                return cache[key][0]

        self.charge("packing_bytes", slot * len(values))
        raw = b"".join(x.to_bytes(slot, "little") for x in values)
        integer = int if self.mpz is None else self.mpz
        packed = integer.from_bytes(raw, "little")
        if key is not None:
            while self.cache_bytes + size > self.options.packed_cache_bytes:
                self.charge("cache_evictions", 1)
                _, (_, old_size) = cache.popitem(last=False)
                self.cache_bytes -= old_size
            cache[key] = packed, size
            self.cache_bytes += size
        return packed

    def _packed_product(self, x, y):
        self.charge(
            "packed_limb_pairs",
            max(1, (x.bit_length() + 63) // 64)
            * max(1, (y.bit_length() + 63) // 64),
        )
        return x * y

    def _digits(self, value, slot, count):
        self.charge("unpacking_bytes", slot * count)
        raw = value.to_bytes(slot * count, "little")
        return [
            int.from_bytes(raw[i * slot : (i + 1) * slot], "little")
            for i in range(count)
        ]

    def _parity_products(self, a, b, slot):
        """Return even/odd evaluations at B**2 from the products at +/-B."""
        shift = 8 * slot
        ae, ao = self._pack(a[::2], 2 * slot), self._pack(a[1::2], 2 * slot)
        be, bo = self._pack(b[::2], 2 * slot), self._pack(b[1::2], 2 * slot)
        self.charge("reconstruction_bytes", 8 * slot * (len(a) + len(b)))
        ao, bo = ao << shift, bo << shift
        positive = self._packed_product(ae + ao, be + bo)
        negative = self._packed_product(ae - ao, be - bo)
        return (positive + negative) // 2, (positive - negative) // (
            2 << shift
        )

    def _reciprocal_coefficients(self, forward, reverse, slot, count):
        """Recover overlapping coefficients bounded strictly below R*(R-1).

        Each h_i=alpha_i+R*beta_i has beta_i<R-1. Forward and reversed
        base-R digits determine the two carries (0 or 1). The strict bound
        makes the comparison deciding the reverse carry unambiguous.
        This is integer reconstruction, including for even composite n.
        """
        if count == 0:
            return []
        u = self._digits(forward, slot, count + 1)
        w = self._digits(reverse, slot, count + 1)[::-1]
        self.charge("reconstruction_bytes", 8 * slot * count)
        radix = 1 << (8 * slot)
        mask = radix - 1
        previous, alpha, carry = 0, u[0], 0
        result = []
        for j in range(count):
            reverse_carry = int(alpha > w[j + 1]) if j + 1 < count else 0
            beta = (w[j] - previous - reverse_carry) & mask
            result.append(alpha + radix * beta)
            if j + 1 < count:
                following = (u[j + 1] - beta - carry) & mask
                carry = (beta + following + carry - u[j + 1]) // radix
                previous, alpha = alpha, following
        return result

    def _packed_window(self, a, b, bound, start, stop):
        """Full integer products, reducing only the requested coefficients.

        Export still owns the whole packed result. Reciprocal reconstruction
        visits all digits because carries couple them; window decoding is
        therefore a reduction saving there, not a truncated integer product.
        """
        length = len(a) + len(b) - 1
        stop_in_product = min(stop, length)
        if start >= stop_in_product:
            return [0] * (stop - start)
        packing = self.options.packing
        if packing == "single":
            slot = (bound.bit_length() + 7) // 8
            product = self._packed_product(
                self._pack(a, slot), self._pack(b, slot)
            )
            self.charge("unpacking_bytes", length * slot)
            raw = product.to_bytes(length * slot, "little")
            values = [
                int.from_bytes(raw[i * slot : (i + 1) * slot], "little")
                for i in range(start, stop_in_product)
            ]
        elif packing == "two_point":
            slot = (bound.bit_length() + 15) // 16
            even, odd = self._parity_products(a, b, slot)
            self.charge("unpacking_bytes", 2 * slot * length)
            raw = (
                even.to_bytes(2 * slot * ((length + 1) // 2), "little"),
                odd.to_bytes(2 * slot * (length // 2), "little"),
            )
            values = [
                int.from_bytes(
                    raw[i % 2][2 * slot * (i // 2) : 2 * slot * (i // 2 + 1)],
                    "little",
                )
                for i in range(start, stop_in_product)
            ]
        else:
            # Choose the smallest byte-aligned radix satisfying the strict
            # carry bound. R is B for reciprocal packing, B**2 for four-point.
            divisor = 16 if packing == "reciprocal" else 32
            slot = (bound.bit_length() + divisor - 1) // divisor
            radix = 1 << (divisor // 2 * slot)
            if bound >= radix * (radix - 1):
                slot += 1
            if packing == "reciprocal":
                forward = self._packed_product(
                    self._pack(a, slot), self._pack(b, slot)
                )
                reverse = self._packed_product(
                    self._pack(a[::-1], slot), self._pack(b[::-1], slot)
                )
                coefficients = self._reciprocal_coefficients(
                    forward, reverse, slot, length
                )
            else:
                even, odd = self._parity_products(a, b, slot)
                reverse_even, reverse_odd = self._parity_products(
                    a[::-1], b[::-1], slot
                )
                # Reversal of an odd-degree product exchanges even and odd.
                if length % 2 == 0:
                    reverse_even, reverse_odd = reverse_odd, reverse_even
                coefficients = [0] * length
                coefficients[::2] = self._reciprocal_coefficients(
                    even, reverse_even, 2 * slot, (length + 1) // 2
                )
                coefficients[1::2] = self._reciprocal_coefficients(
                    odd, reverse_odd, 2 * slot, length // 2
                )
            values = coefficients[start:stop_in_product]
        self.charge("coefficient_reductions", len(values))
        result = [x % self.n for x in values]
        return result + [0] * (stop - start - len(result))
