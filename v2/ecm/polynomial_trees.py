"""Flat polynomial trees and bounded alternating evaluation buffers."""


class FlatTree:
    """Flat coefficients and node boundaries, including leading ones."""

    def __init__(self, levels):
        self.levels = levels


class TreeMixin:
    @staticmethod
    def root_polynomial(tree):
        if isinstance(tree, FlatTree):
            return tree.levels[-1][0]
        return tree[-1][0]

    def _flat_root_tree(self, roots, retain):
        self.charge("tree_copies", 2 * len(roots))
        coefficients = [c for x in roots for c in ((-x) % self.n, 1)]
        offsets = list(range(0, len(coefficients) + 1, 2))
        levels = [(coefficients, offsets)]
        multiply = (
            self.multiply_monic
            if self.options.monic_products
            else self.multiply
        )
        while len(offsets) > 2:
            self.charge("tree_copies", 3 * len(coefficients))
            following, boundaries = [], [0]
            for i in range(0, len(offsets) - 1, 2):
                left = coefficients[offsets[i] : offsets[i + 1]]
                if i + 2 < len(offsets):
                    right = coefficients[offsets[i + 1] : offsets[i + 2]]
                    left = multiply(left, right)
                following.extend(left)
                boundaries.append(len(following))
            coefficients, offsets = following, boundaries
            if not retain:
                levels.clear()
            levels.append((coefficients, offsets))
        return FlatTree(levels)

    def _evaluate_flat(self, polynomial, tree, inverse):
        root = self.root_polynomial(tree)
        degree = len(root) - 1
        if not degree:
            return []
        self.check_storage(1024 * (degree + 1))
        reduced = self.remainder(polynomial, root)
        reduced += [0] * (degree - len(reduced))
        scaled = self.options.evaluation == "scaled"
        if scaled:
            if inverse is None:
                inverse = self.inverse_series(root[::-1], degree)
            if len(inverse) < degree:
                raise ValueError("insufficient scaled reciprocal precision")
            reduced = self.multiply_window(
                reduced[::-1], inverse[:degree], 0, degree
            )

        self.charge("evaluation_buffer_slots", 2 * degree)
        values, scratch = reduced, [0] * degree
        # A node of degree d has d+1 stored coefficients. Subtracting its
        # node index from its polynomial offset locates its d value slots.
        for level in range(len(tree.levels) - 2, -1, -1):
            coefficients, offsets = tree.levels[level]
            _, parents = tree.levels[level + 1]
            self.charge("evaluation_copies", 4 * degree)
            for i in range(len(offsets) - 1):
                parent = i // 2
                begin = parents[parent] - parent
                end = parents[parent + 1] - parent - 1
                data = values[begin:end]
                child = coefficients[offsets[i] : offsets[i + 1]]
                size = len(child) - 1
                if scaled:
                    sibling = i ^ 1
                    if sibling < len(offsets) - 1:
                        other = coefficients[
                            offsets[sibling] : offsets[sibling + 1]
                        ]
                        data = self._scaled_child(data, child, other)
                else:
                    data = self.remainder(data, child)
                destination = offsets[i] - i
                for j in range(size):
                    scratch[destination + j] = data[j] if j < len(data) else 0
            values, scratch = scratch, values
        return values

    def _scaled_child(self, parent, child, sibling):
        size, other = len(child) - 1, len(sibling) - 1
        if self.options.small_kernels and size == other == 1:
            self.charge("coefficient_products", 1)
            self.charge("middle_additions", 1)
            return [(parent[0] * sibling[0] + parent[1]) % self.n]
        if self.options.monic_windows or (
            self.options.products == "windowed" and size == other
        ):
            # Removing the sibling's leading one shifts the convolution
            # window by one. Its omitted term is parent[other + j], even
            # when the sibling and child have unequal degrees.
            value = self.multiply_window(
                parent[:-1],
                list(reversed(sibling[:-1])),
                other - 1,
                other + size - 1,
            )
            self.charge("middle_additions", size)
            return [
                (value[j] + parent[other + j]) % self.n for j in range(size)
            ]
        return self.multiply_window(
            parent, list(reversed(sibling)), other, other + size
        )
