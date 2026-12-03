"""Bounded exact polynomial primitives for the opt-in polynomial experiment.

Coefficients are ascending and canonical modulo n. Only monic divisors and
series with constant coefficient one are supported. No field assumption.
"""

from ..execution.budget import Budget
from ..execution.resources import RemovedResourceLimitError
from .polynomial_options import checked_options
from .polynomial_packing import PackingMixin
from .polynomial_trees import FlatTree, TreeMixin


class PolynomialKernel(PackingMixin, TreeMixin):
    """Share the root resource owner; G accelerates packed products only."""

    def __init__(
        self,
        n,
        budget,
        *,
        backend="P",
        max_length=16385,
        retained_bytes=0,
        options=None,
        **removed,
    ):
        if removed:
            name = next(iter(removed))
            if name == "memory_bytes":
                raise RemovedResourceLimitError(name)
            raise TypeError("unexpected PolynomialKernel argument: " + name)
        if type(n) is not int or not 2 <= n or n.bit_length() > 512:
            raise ValueError(
                "POLYNOMIAL modulus must be a 2..512-bit Python integer"
            )
        if not isinstance(budget, Budget):
            raise TypeError("POLYNOMIAL requires an explicit Budget")
        for value in (max_length, retained_bytes):
            if type(value) is not int or value < 0:
                raise ValueError("invalid polynomial resource allowance")
        if not 1 <= max_length <= 32769:
            raise ValueError("unsupported polynomial length")
        if backend not in ("P", "G"):
            raise ValueError("coefficient backend must be P or G")
        self.options = checked_options(options)
        self.n, self.budget, self.backend = n, budget, backend
        self.max_length = max_length
        self.retained_bytes = retained_bytes
        self.counts = {}
        self._init_packing()
        self.mpz = None
        self.identity = "P/python-int"
        if backend == "G":
            # Optional dependency is resolved once, before arithmetic. It
            # never silently substitutes another interpreter or backend.
            from ..common.arithmetic import get_backend

            engine = get_backend("gmpy2-mpz")
            self.mpz = type(engine.integer(0))
            self.identity = "G/" + engine.identity
        self.check_storage(0)

    def charge(self, kind, amount):
        self.budget.consume(amount)
        self.counts[kind] = self.counts.get(kind, 0) + amount

    def check_storage(self, scratch):
        """Poll root resources without refusing on logical byte estimates."""
        self.budget.consume(0)

    def validate(self, coefficients):
        if not isinstance(coefficients, (list, tuple)):
            raise TypeError("polynomial must be a list or tuple")
        if not 1 <= len(coefficients) <= self.max_length:
            raise ValueError("polynomial length exceeds the finite envelope")
        self.charge("validation", len(coefficients))
        if any(
            type(c) is not int or not 0 <= c < self.n for c in coefficients
        ):
            raise ValueError("noncanonical polynomial coefficient")

    @staticmethod
    def trim(values):
        while len(values) > 1 and values[-1] == 0:
            values.pop()
        return values

    def multiply(self, a, b):
        self.validate(a)
        self.validate(b)
        length = len(a) + len(b) - 1
        if length > self.max_length:
            raise ValueError("polynomial product exceeds length allowance")
        n = self.n
        bound = min(len(a), len(b)) * (n - 1) ** 2
        slot = (bound.bit_length() + 7) // 8
        # Includes input/output byte buffers, Python/GMP packed operands,
        # multiplication scratch, coefficient objects and temporary slices.
        self.check_storage(128 * (len(a) + len(b)) * (slot + 64))
        if self.options.small_kernels:
            if len(a) == len(b) == 2 and a[-1] == b[-1] == 1:
                return self._linear_product(a, b)
            if (len(a) == 1 and a[0] == 1) or (len(b) == 1 and b[0] == 1):
                source = b if len(a) == 1 and a[0] == 1 else a
                self.charge("identity_copies", len(source))
                return self.trim(list(source))
            if len(a) > len(b) and len(b) <= 8:
                a, b = b, a
        if min(len(a), len(b)) <= 8:
            self.charge("coefficient_products", len(a) * len(b))
            result = [0] * length
            for i, x in enumerate(a):
                self.budget.consume(0)
                for j, y in enumerate(b):
                    result[i + j] += x * y
            self.charge("coefficient_reductions", length)
            return self.trim([x % n for x in result])

        if self.pack_cache is not None or self.options.packing in (
            "reciprocal",
            "four_point",
        ):
            return self.trim(self._packed_window(a, b, bound, 0, length))
        if self.options.packing == "two_point":
            return self._multiply_two_point(a, b, bound)

        # Fixed-width bytes avoid quadratic repeated shifts of an ever
        # growing packed integer. 2**(8*slot) is strictly above bound.
        self.charge("packing_bytes", slot * (len(a) + len(b)))
        aa = b"".join(x.to_bytes(slot, "little") for x in a)
        bb = b"".join(x.to_bytes(slot, "little") for x in b)
        integer = int if self.mpz is None else self.mpz
        x, y = (
            integer.from_bytes(aa, "little"),
            integer.from_bytes(bb, "little"),
        )
        limbs_a = (8 * len(aa) + 63) // 64
        limbs_b = (8 * len(bb) + 63) // 64
        # A conservative logical limb-pair allowance, not a claim that
        # Karatsuba/GMP executes this many multiplications or mulmods.
        self.charge("packed_limb_pairs", limbs_a * limbs_b)
        product = x * y
        self.charge("unpacking_bytes", length * slot)
        raw = product.to_bytes(length * slot, "little")
        self.charge("coefficient_reductions", length)
        return self.trim(
            [
                int.from_bytes(raw[i * slot : (i + 1) * slot], "little") % n
                for i in range(length)
            ]
        )

    def _multiply_two_point(self, a, b, bound):
        """Evaluate at +/-B; separate parity before base-B**2 decoding."""
        slot = (bound.bit_length() + 15) // 16
        width, shift = 2 * slot, 8 * slot
        integer = int if self.mpz is None else self.mpz

        def pack(values):
            self.charge("packing_bytes", width * len(values))
            return integer.from_bytes(
                b"".join(x.to_bytes(width, "little") for x in values),
                "little",
            )

        ae, ao = pack(a[::2]), pack(a[1::2]) << shift
        be, bo = pack(b[::2]), pack(b[1::2]) << shift
        self.charge("reconstruction_bytes", 2 * width * (len(a) + len(b)))
        products = []
        for x, y in ((ae + ao, be + bo), (ae - ao, be - bo)):
            self.charge(
                "packed_limb_pairs",
                max(1, (x.bit_length() + 63) // 64)
                * max(1, (y.bit_length() + 63) // 64),
            )
            products.append(x * y)

        length = len(a) + len(b) - 1
        self.charge("reconstruction_bytes", 4 * width * length)
        # Exact integer divisions separate even and odd powers. Neither is
        # a division in Z/nZ; even moduli are supported as well.
        even = (products[0] + products[1]) // 2
        odd = (products[0] - products[1]) // (2 << shift)
        self.charge("unpacking_bytes", width * length)
        even_bytes = even.to_bytes(((length + 1) // 2) * width, "little")
        odd_bytes = odd.to_bytes((length // 2) * width, "little")
        self.charge("coefficient_reductions", length)
        result = [0] * length
        for parity, raw in enumerate((even_bytes, odd_bytes)):
            for j in range(len(raw) // width):
                result[2 * j + parity] = (
                    int.from_bytes(raw[j * width : (j + 1) * width], "little")
                    % self.n
                )
        return self.trim(result)

    def _linear_product(self, a, b):
        """Fuse two validated monic leaves without multiplying by one."""
        self.charge("coefficient_products", 1)
        self.charge("monic_additions", 1)
        self.charge("coefficient_reductions", 2)
        return [a[0] * b[0] % self.n, (a[0] + b[0]) % self.n, 1]

    def multiply_monic(self, a, b):
        """Multiply monic factors without multiplying their leading ones."""
        self.validate(a)
        self.validate(b)
        if a[-1] != 1 or b[-1] != 1:
            raise ValueError("monic product requires monic operands")
        if len(a) + len(b) - 1 > self.max_length:
            raise ValueError("polynomial product exceeds length allowance")
        self.check_storage(512 * (len(a) + len(b)))
        if len(a) == 1:
            return list(b)
        if len(b) == 1:
            return list(a)
        if self.options.small_kernels and len(a) == len(b) == 2:
            return self._linear_product(a, b)
        da, db = len(a) - 1, len(b) - 1
        result = self.multiply(a[:-1], b[:-1])
        result += [0] * (da + db + 1 - len(result))
        self.charge("monic_additions", da + db)
        for i, value in enumerate(a[:-1]):
            result[i + db] = (result[i + db] + value) % self.n
        for i, value in enumerate(b[:-1]):
            result[i + da] = (result[i + da] + value) % self.n
        result[-1] = 1
        return result

    def multiply_window(self, a, b, start, stop):
        """Return fixed-length coefficients [start, stop), with zero padding.

        The windowed option prunes disjoint convolution rectangles. Balanced
        middle windows use transposed Karatsuba; full rectangles use the
        selected packed multiplication. This does not promise a local win.
        """
        self.validate(a)
        self.validate(b)
        length = len(a) + len(b) - 1
        if (
            type(start) is not int
            or type(stop) is not int
            or not 0 <= start <= stop <= self.max_length
            or length > self.max_length
        ):
            raise ValueError("invalid polynomial product window")
        bound = min(len(a), len(b)) * (self.n - 1) ** 2
        slot = (bound.bit_length() + 7) // 8
        self.check_storage(
            128 * (len(a) + len(b) + stop - start) * (slot + 64)
        )
        self.charge("window_outputs", stop - start)
        if start == stop:
            return []
        if self.options.crop_windows:
            if start >= length:
                return [0] * (stop - start)
            # Only these input intervals can contribute to the requested
            # output. Keep the original validation/storage envelope above.
            alo, ahi = max(0, start - len(b) + 1), min(len(a), stop)
            blo, bhi = max(0, start - len(a) + 1), min(len(b), stop)
            if (alo, ahi, blo, bhi) != (0, len(a), 0, len(b)):
                self.charge("window_copies", ahi - alo + bhi - blo)
                a, b = a[alo:ahi], b[blo:bhi]
                start, stop = start - alo - blo, stop - alo - blo
                bound = min(len(a), len(b)) * (self.n - 1) ** 2
        if self.options.products == "full":
            if self.options.decode_window and min(len(a), len(b)) > 8:
                return self._packed_window(a, b, bound, start, stop)
            result = self.multiply(a, b)[start:stop]
            return result + [0] * (stop - start - len(result))

        if self.options.products == "clipped":
            return self._clipped(a, b, start, stop)

        if len(a) < len(b):
            a, b = b, a
        size = len(b)
        if len(a) == 2 * size - 1 and (start, stop) == (
            size - 1,
            2 * size - 1,
        ):
            return self._middle(list(a), list(reversed(b)))

        result = [0] * (stop - start)

        def accumulate(x, y, offset):
            self.charge("window_nodes", 1)
            end = offset + len(x) + len(y) - 1
            if offset >= stop or end <= start:
                return
            if start <= offset and end <= stop:
                product = self.multiply(x, y)
                self.charge("window_additions", len(product))
                for j, value in enumerate(product, offset - start):
                    result[j] += value
                return
            if min(len(x), len(y)) <= 8:
                for i, value in enumerate(x):
                    lo = max(0, start - offset - i)
                    hi = min(len(y), stop - offset - i)
                    self.charge("coefficient_products", max(0, hi - lo))
                    for j in range(lo, hi):
                        result[offset + i + j - start] += value * y[j]
                return
            if len(x) < len(y):
                x, y = y, x
            middle = len(x) // 2
            self.charge("window_copies", len(x))
            accumulate(x[:middle], y, offset)
            accumulate(x[middle:], y, offset + middle)

        accumulate(a, b, 0)
        self.charge("coefficient_reductions", len(result))
        return [value % self.n for value in result]

    def _clipped(self, a, b, start, stop):
        """Propagate coefficient intervals through Karatsuba's three products.

        z0 and z2 supply both their shifted output and the middle correction.
        Their requested intervals must include both uses before recursion.
        All sums stay canonical, so the ordinary packing bound still applies.
        """
        self.charge("clipped_nodes", 1)
        length = len(a) + len(b) - 1
        if start >= length or start == stop:
            return [0] * (stop - start)
        if min(len(a), len(b)) <= self.options.middle_cutoff or (
            start == 0 and stop >= length
        ):
            if self.options.decode_window and min(len(a), len(b)) > 8:
                bound = min(len(a), len(b)) * (self.n - 1) ** 2
                return self._packed_window(a, b, bound, start, stop)
            result = self.multiply(a, b)[start:stop]
            return result + [0] * (stop - start - len(result))

        half = (max(len(a), len(b)) + 1) // 2
        if self.options.prune_clipped and stop <= half:
            # No shifted term reaches this window, including the middle
            # correction. Do not allocate high halves or Karatsuba sums.
            self.charge("window_copies", min(half, len(a)) + min(half, len(b)))
            return self._clipped(a[:half], b[:half], start, stop)
        self.charge("window_copies", 2 * (len(a) + len(b)) + 2 * half)
        al, ah = a[:half], a[half:] or [0]
        bl, bh = b[:half], b[half:] or [0]

        def add_parts(low, high):
            return [
                (
                    (low[i] if i < len(low) else 0)
                    + (high[i] if i < len(high) else 0)
                )
                % self.n
                for i in range(max(len(low), len(high)))
            ]

        needs_middle = not self.options.prune_clipped or (
            stop > half
            and start
            < half + max(len(al), len(ah)) + max(len(bl), len(bh)) - 1
        )
        if needs_middle:
            self.charge("clipped_additions", 2 * half)
            am, bm = add_parts(al, ah), add_parts(bl, bh)

        def subproduct(x, y, shifts):
            size = len(x) + len(y) - 1
            intervals = [
                (max(0, start - shift), min(size, stop - shift))
                for shift in shifts
            ]
            intervals = [(lo, hi) for lo, hi in intervals if lo < hi]
            if not intervals:
                return 0, []
            lo = min(pair[0] for pair in intervals)
            hi = max(pair[1] for pair in intervals)
            return lo, self._clipped(x, y, lo, hi)

        low = subproduct(al, bl, (0, half))
        high = subproduct(ah, bh, (half, 2 * half))
        middle = subproduct(am, bm, (half,)) if needs_middle else (0, [])

        if self.options.prune_clipped:
            # Add only intersecting coefficients, instead of five indexed
            # helper calls for every output position, including zero terms.
            result = [0] * (stop - start)
            for (offset, values), shift, sign in (
                (low, 0, 1),
                (high, 2 * half, 1),
                (middle, half, 1),
                (low, half, -1),
                (high, half, -1),
            ):
                begin = offset + shift
                lo, hi = max(start, begin), min(stop, begin + len(values))
                self.charge("clipped_additions", max(0, hi - lo))
                for i in range(lo, hi):
                    result[i - start] += sign * values[i - begin]
            self.charge("coefficient_reductions", len(result))
            return [value % self.n for value in result]

        def coefficient(part, index):
            offset, values = part
            index -= offset
            return values[index] if 0 <= index < len(values) else 0

        self.charge("clipped_additions", 5 * (stop - start))
        return [
            (
                coefficient(low, i)
                + coefficient(high, i - 2 * half)
                + coefficient(middle, i - half)
                - coefficient(low, i - half)
                - coefficient(high, i - half)
            )
            % self.n
            for i in range(start, stop)
        ]

    def _middle(self, a, b):
        """Transpose Karatsuba: output i is sum_j a[i+j]*b[j]."""
        size, n = len(b), self.n
        self.charge("middle_nodes", 1)
        if size <= self.options.middle_cutoff:
            if self.options.decode_window and size > 8:
                bound = min(len(a), len(b)) * (n - 1) ** 2
                return self._packed_window(
                    a, list(reversed(b)), bound, size - 1, 2 * size - 1
                )
            product = self.multiply(a, list(reversed(b)))
            result = product[size - 1 : 2 * size - 1]
            return result + [0] * (size - len(result))

        half = (size + 1) // 2
        # Pad only to an even length at each level, preserving the dot
        # product. All temporary coefficients stay canonical in the ring.
        b = b + [0] * (2 * half - size)
        a = a + [0] * (4 * half - 1 - len(a))
        mid = a[half : 3 * half - 1]
        self.charge("middle_additions", 7 * half - 2)
        low = [(a[i] - mid[i]) % n for i in range(2 * half - 1)]
        high = [(a[2 * half + i] - mid[i]) % n for i in range(2 * half - 1)]
        both = [(b[i] + b[half + i]) % n for i in range(half)]
        u = self._middle(low, b[:half])
        v = self._middle(high, b[half:])
        w = self._middle(mid, both)
        return (
            [(u[i] + w[i]) % n for i in range(half)]
            + [(v[i] + w[i]) % n for i in range(half)]
        )[:size]

    def inverse_series(self, a, length):
        """Return 1/a modulo X**length when a[0] == 1."""
        self.validate(a)
        if (
            a[0] != 1
            or type(length) is not int
            or not 1 <= length <= (self.max_length + 1) // 2
        ):
            raise ValueError("invalid unit-series reciprocal request")
        inverse = [1]
        precision = 1
        targets = []
        if self.options.target_inverse:
            self.charge("inverse_schedule", length.bit_length())
            target = length
            while target > 1:
                targets.append(target)
                target = (target + 1) // 2
        while precision < length:
            previous = precision
            # Reverse ceil-halving avoids overshooting intermediate target
            # precisions; each step remains at most twice the previous one.
            precision = (
                targets.pop() if targets else min(2 * precision, length)
            )
            if self.options.products != "full":
                # a*g = 1 + X**previous * e to the new precision. Only e
                # and the new high coefficients -g*e are needed. Omitting
                # a[0] shifts the window into a balanced middle product
                # when precision doubles; a[0]*g has no high contribution.
                count = precision - previous
                error = self.multiply_window(
                    a[1:precision] or [0], inverse, previous - 1, precision - 1
                )
                correction = self.multiply_window(
                    inverse[:count], error, 0, count
                )
                self.charge("inverse_updates", count)
                inverse.extend((-c) % self.n for c in correction)
                continue

            product = (
                self.multiply_window(a[:precision], inverse, 0, precision)
                if self.options.decode_window
                else self.multiply(a[:precision], inverse)
            )
            correction = [(-c) % self.n for c in product[:precision]]
            correction += [0] * (precision - len(correction))
            correction[0] = (correction[0] + 2) % self.n
            inverse = (
                self.multiply_window(inverse, correction, 0, precision)
                if self.options.decode_window
                else self.multiply(inverse, correction)[:precision]
            )
            inverse += [0] * (precision - len(inverse))
        return inverse

    def remainder(self, a, monic, inverse=None):
        """Reduce modulo a monic polynomial; an optional inverse is private."""
        self.validate(a)
        self.validate(monic)
        if monic[-1] != 1:
            raise ValueError("only monic polynomial division is supported")
        degree = len(monic) - 1
        if degree == 0:
            return [0]
        if len(a) < len(monic):
            return list(a)
        count = len(a) - degree
        self.check_storage(512 * (len(a) + len(monic)))
        if self.options.small_kernels:
            if count == 1 and a[-1] == 1:
                self.charge("remainder_subtractions", degree)
                return self.trim(
                    [(a[i] - monic[i]) % self.n for i in range(degree)]
                )
            if degree == 1:
                self.charge("division_products", len(a) - 1)
                self.charge("coefficient_reductions", len(a) - 1)
                value, root = a[-1], (-monic[0]) % self.n
                for i in range(len(a) - 2, -1, -1):
                    self.budget.consume(0)
                    value = (value * root + a[i]) % self.n
                return [value]
        if min(count, degree) <= 8:
            self.charge("division_products", count * degree)
            result = list(a)
            for k in range(count - 1, -1, -1):
                self.budget.consume(0)
                leading = result[k + degree]
                for j in range(degree):
                    result[k + j] = (
                        result[k + j] - leading * monic[j]
                    ) % self.n
            return self.trim(result[:degree])

        if inverse is None:
            inverse = self.inverse_series(list(reversed(monic)), count)
        elif len(inverse) < count:
            raise ValueError("insufficient reciprocal precision")
        if self.options.products != "full" or self.options.decode_window:
            quotient_rev = self.multiply_window(
                list(reversed(a))[:count], inverse[:count], 0, count
            )
        else:
            quotient_rev = self.multiply(
                list(reversed(a))[:count], inverse[:count]
            )
        quotient_rev = quotient_rev[:count]
        quotient_rev += [0] * (count - len(quotient_rev))
        if self.options.products != "full" or self.options.decode_window:
            product = self.multiply_window(
                list(reversed(quotient_rev)), monic, 0, degree
            )
        else:
            product = self.multiply(list(reversed(quotient_rev)), monic)
        self.charge("remainder_subtractions", degree)
        return self.trim(
            [
                (a[i] - (product[i] if i < len(product) else 0)) % self.n
                for i in range(degree)
            ]
        )

    def root_tree(self, roots, *, retain=True):
        """Build an uneven tree without padding in extra roots."""
        if not roots:
            return [[[1]]]
        self.validate(roots)
        count = len(roots)
        levels = count.bit_length() + 3 if retain else 4
        self.check_storage(512 * (count + 1) * levels)
        if self.options.tree_layout == "flat":
            return self._flat_root_tree(roots, retain)
        multiply = (
            self.multiply_monic
            if self.options.monic_products
            else self.multiply
        )
        layers = [[[(self.n - x) % self.n, 1] for x in roots]]
        while len(layers[-1]) > 1:
            previous = layers[-1]
            current = []
            for i in range(0, len(previous), 2):
                current.append(
                    multiply(previous[i], previous[i + 1])
                    if i + 1 < len(previous)
                    else previous[i]
                )
            if not retain:
                layers.clear()
            layers.append(current)
        return layers

    def evaluate_tree(self, polynomial, tree, inverse=None):
        """Evaluate by monic remainders, permitting repeated roots."""
        if isinstance(tree, FlatTree):
            return self._evaluate_flat(polynomial, tree, inverse)
        if tree == [[[1]]]:
            return []
        if self.options.evaluation == "scaled":
            return self._evaluate_scaled(polynomial, tree, inverse)
        values = [self.remainder(polynomial, tree[-1][0])]
        for layer in reversed(tree[:-1]):
            values = [
                self.remainder(values[i // 2], divisor)
                for i, divisor in enumerate(layer)
            ]
        return [value[0] for value in values]

    def _evaluate_scaled(self, polynomial, tree, inverse):
        """Descend with the negative Laurent coefficients of H/F."""
        root = tree[-1][0]
        degree = len(root) - 1
        if degree == 0:
            return []
        reduced = self.remainder(polynomial, root)
        reduced += [0] * (degree - len(reduced))
        if inverse is None:
            inverse = self.inverse_series(list(reversed(root)), degree)
        if len(inverse) < degree:
            raise ValueError("insufficient scaled reciprocal precision")
        values = [
            self.multiply_window(
                list(reversed(reduced)), inverse[:degree], 0, degree
            )
        ]
        for layer in reversed(tree[:-1]):
            children = []
            for i in range(0, len(layer), 2):
                if i + 1 == len(layer):
                    children.append(values[i // 2])
                    continue
                for child, sibling in (
                    (layer[i], layer[i + 1]),
                    (layer[i + 1], layer[i]),
                ):
                    children.append(
                        self._scaled_child(values[i // 2], child, sibling)
                    )
            values = children
        return [value[0] for value in values]

    def evaluate_roots(self, polynomial, roots):
        """Build and discard one evaluation subtree at a time."""
        if not roots:
            return []
        self.validate(polynomial)
        self.validate(roots)
        size = self.options.evaluation_block_size or len(roots)
        retained = self.retained_bytes
        extra = 512 * (len(roots) + min(size, len(roots)) + len(polynomial))
        self.check_storage(extra)
        self.retained_bytes += extra
        try:
            result = []
            for start in range(0, len(roots), size):
                tree = self.root_tree(roots[start : start + size])
                result.extend(self.evaluate_tree(polynomial, tree))
                # Release before allocating the next group. Unreachable
                # objects may still remain in PyPy's separately bounded heap.
                del tree
            return result
        finally:
            self.retained_bytes = retained
