#include "internal.h"
#include <stdlib.h>
#include <string.h>

typedef struct {
    f3_poly coefficients, *nodes;
    size_t *offsets, node_capacity, offset_capacity, count;
    mpz_t *views;
    mp_limb_t *limbs;
    size_t view_capacity, limb_capacity;
} level;

struct f3_tree {
    level levels[15];
    size_t depth, degree;
    unsigned layout;
    int retained;
    f3_poly root_view;
};

static f3_poly view(f3_tree *tree, size_t height, size_t index)
{
    level *value = &tree->levels[height];
    f3_poly result;
    if (tree->layout == F3_TREE_NESTED) return value->nodes[index];
    mpz_t *coefficients = tree->layout == F3_TREE_COMPACT ?
        value->views : value->coefficients.v;
    result.v = coefficients + value->offsets[index];
    result.length = value->offsets[index + 1] - value->offsets[index];
    result.capacity = 0;
    return result;
}

static int prepare_compact(f3_context *c, level *value, size_t nodes,
                            size_t degree)
{
    /* One modulus bounds every coefficient's limb count. Each monic
     * node contributes one additional view for its leading one. */
    size_t terms = degree + nodes;
    size_t words = degree * mpz_size(c->n);
    if (terms <= value->view_capacity && words <= value->limb_capacity) {
        return F3_OK;
    }
    if (terms < value->view_capacity) terms = value->view_capacity;
    if (words < value->limb_capacity) words = value->limb_capacity;

    mpz_t *views = f3_allocate(c, terms, sizeof(*views));
    if (!views) return c->error;
    mp_limb_t *limbs = f3_allocate(c, words, sizeof(*limbs));
    if (!limbs) {
        free(views);
        return c->error;
    }

    /* This level is about to be rebuilt, with no reads from its old limbs. */
    free(value->views);
    free(value->limbs);
    value->views = views;
    value->limbs = limbs;
    value->view_capacity = terms;
    value->limb_capacity = words;
    return F3_OK;
}

static int prepare_level(f3_context *c, f3_tree *tree, size_t height,
                          size_t nodes, size_t degree)
{
    level *value = &tree->levels[height];
    f3_poly *polynomials;
    size_t *offsets;
    if (tree->layout != F3_TREE_NESTED) {
        if (value->offset_capacity < nodes + 1) {
            offsets = f3_allocate(c, nodes + 1, sizeof(size_t));
            if (!offsets) return c->error;
            free(value->offsets); value->offsets = offsets;
            value->offset_capacity = nodes + 1;
        }
        if (tree->layout == F3_TREE_COMPACT) {
            if (prepare_compact(c, value, nodes, degree)) return c->error;
        } else if (f3_resize(c, &value->coefficients, degree + nodes)) {
            return c->error;
        }
    } else if (value->node_capacity < nodes) {
        polynomials = f3_allocate(c, nodes, sizeof(f3_poly));
        if (!polynomials) return c->error;
        if (value->node_capacity) memcpy(polynomials, value->nodes, value->node_capacity * sizeof(f3_poly));
        free(value->nodes); value->nodes = polynomials;
        value->node_capacity = nodes;
    }
    value->count = nodes;
    return F3_OK;
}

static int store_compact(f3_context *c, level *value, size_t index,
                         const f3_poly *p, size_t offset)
{
    static const mp_limb_t one = 1;
    size_t width = mpz_size(c->n), length = p->length;
    if (!length || offset < index || offset > value->view_capacity ||
        length > value->view_capacity - offset ||
        offset - index + length - 1 > value->limb_capacity / width ||
        mpz_cmp_ui(p->v[length - 1], 1) != 0) {
        return c->error = F3_INVALID;
    }

    /* Earlier leading ones each consume one view and no limb slot.
     * The views are read-only inputs and borrow the enclosing level. */
    mp_limb_t *slot = value->limbs + (offset - index) * width;
    for (size_t j = 0; j + 1 < length; ++j, slot += width) {
        size_t used = mpz_size(p->v[j]);
        if (used > width || mpz_sgn(p->v[j]) < 0) {
            return c->error = F3_INVALID;
        }
        if (used) memcpy(slot, mpz_limbs_read(p->v[j]), used * sizeof(*slot));
        else *slot = 0;
        mpz_roinit_n(value->views[offset + j], slot, (mp_size_t)used);
    }
    mpz_roinit_n(value->views[offset + length - 1], &one, 1);
    c->counts[C_COPY] += length;
    c->counts[C_WORK] += length;
    return F3_OK;
}

static int store(f3_context *c, f3_tree *tree, size_t height,
                  size_t index, const f3_poly *p, size_t *offset)
{
    level *value = &tree->levels[height];
    size_t i;
    if (tree->layout == F3_TREE_NESTED) return f3_copy(c, &value->nodes[index], p);
    value->offsets[index] = *offset;
    if (tree->layout == F3_TREE_COMPACT) {
        if (store_compact(c, value, index, p, *offset)) return c->error;
    } else {
        for (i = 0; i < p->length; i++) {
            mpz_set(value->coefficients.v[*offset + i], p->v[i]);
        }
    }
    *offset += p->length;
    value->offsets[index + 1] = *offset;
    return F3_OK;
}

static void clear_nodes(level *value)
{
    size_t i;
    for (i = 0; i < value->node_capacity; i++) f3_clear(&value->nodes[i]);
    value->count = 0;
}

static void clear_level(level *value)
{
    clear_nodes(value);
    f3_clear(&value->coefficients);
    free(value->nodes);
    free(value->offsets);
    free(value->views);
    free(value->limbs);
    *value = (level){0};
}

/* Giant products need only the root. A rolling pair of levels discards
 * intermediate nodes once their parents have been formed. */
static int root_only(f3_context *c, f3_tree *tree, const f3_poly *roots,
                       const f3_poly *negated, f3_poly *product)
{
    size_t i, count = roots->length, offset = 0, source = 0, destination;
    f3_poly left, right;
    /* Root-only construction must not retain a hidden full tree. Flat
     * coefficient buffers alternate at O(degree) capacity. Nested nodes
     * release a consumed level, matching the existing rebuild alternative;
     * node descriptors and arithmetic scratch remain reusable. */
    for (i = 2; i < 15; i++) {
        clear_nodes(&tree->levels[i]);
        f3_clear(&tree->levels[i].coefficients);
    }
    if (tree->layout == F3_TREE_NESTED) {
        clear_nodes(&tree->levels[0]); clear_nodes(&tree->levels[1]);
    }
    if (prepare_level(c, tree, 0, count, roots->length)) return c->error;
    mpz_set_ui(product->v[1], 1);
    for (i = 0; i < count; i++) {
        if (negated) mpz_set(product->v[0], negated->v[i]);
        else {
            mpz_neg(product->v[0], roots->v[i]);
            mpz_mod(product->v[0], product->v[0], c->n);
        }
        if (store(c, tree, 0, i, product, &offset)) return c->error;
    }
    while (count > 1) {
        if (f3_check(c)) return c->error;
        destination = 1 - source;
        if (prepare_level(c, tree, destination, (count + 1) / 2, roots->length)) return c->error;
        offset = 0;
        for (i = 0; i < count; i += 2) {
            left = view(tree, source, i);
            if (i + 1 < count) {
                right = view(tree, source, i + 1);
                if (c->options.monic_products) f3_monic(c, product, &left, &right);
                else f3_multiply(c, product, &left, &right);
                if (c->error) return c->error;
            } else if (f3_copy(c, product, &left)) return c->error;
            if (store(c, tree, destination, i / 2, product, &offset)) return c->error;
            c->counts[C_TREE]++;
        }
        if (tree->layout == F3_TREE_NESTED) clear_nodes(&tree->levels[source]);
        source = destination; count = (count + 1) / 2;
    }
    tree->depth = source + 1;
    return F3_OK;
}

/* A balanced subproduct tree starts with X-root at each leaf. Pairing
 * similarly sized polynomials lets fast multiplication build the full
 * product. Keeping baby levels also makes them available for evaluation. */
static int f3_build_tree_body(f3_context *c, f3_tree **owner,
                    const f3_poly *roots, int retain)
{
    size_t mark = c->scratch.used, i, offset = 0, count, height = 0;
    f3_poly *product, *negated = NULL, left, right;
    f3_tree *tree = *owner;
    /* Retained trees preserve every level; root-only plans use two levels.
     * These are representation choices, never production resource quotas. */
    if (!roots->length || roots->length > 8192) return c->error = F3_INVALID;
    if (!tree) {
        tree = f3_allocate(c, 1, sizeof(*tree));
        if (!tree) return c->error;
        *owner = tree;
    }
    unsigned layout = c->options.tree_layout;
    if (!retain && layout == F3_TREE_COMPACT) layout = F3_TREE_NESTED;
    if (tree->layout != layout) {
        /* A standalone evaluator and continuation may reuse this owner
         * with different lifetime requirements for the working tree. */
        for (i = 0; i < 15; ++i) clear_level(&tree->levels[i]);
        tree->layout = layout;
    }
    tree->degree = roots->length;
    tree->retained = retain || roots->length == 1;
    if (!(product = f3_temp(c, 2))) goto done;
    if (f3_roots_enabled(c)) {
        if (!(negated = f3_temp(c, roots->length)) || f3_negate_roots(c, negated, roots)) goto done;
    }
    if (!retain) {
        root_only(c, tree, roots, negated, product);
        goto done;
    }
    if (prepare_level(c, tree, 0, roots->length, roots->length)) goto done;
    mpz_set_ui(product->v[1], 1);
    for (i = 0; i < roots->length; i++) {
        if (negated) mpz_set(product->v[0], negated->v[i]);
        else {
            mpz_neg(product->v[0], roots->v[i]);
            mpz_mod(product->v[0], product->v[0], c->n);
        }
        if (store(c, tree, 0, i, product, &offset)) goto done;
    }
    count = roots->length;
    while (count > 1) {
        if (f3_check(c)) goto done;
        if (height + 1 >= 15 || prepare_level(c, tree, height + 1, (count + 1) / 2, roots->length)) goto done;
        offset = 0;
        for (i = 0; i < count; i += 2) {
            left = view(tree, height, i);
            if (i + 1 < count) {
                right = view(tree, height, i + 1);
                if (c->options.monic_products) f3_monic(c, product, &left, &right);
                else f3_multiply(c, product, &left, &right);
                if (c->error) goto done;
            } else if (f3_copy(c, product, &left)) goto done;
            if (store(c, tree, height + 1, i / 2, product, &offset)) goto done;
            c->counts[C_TREE]++;
        }
        height++;
        count = (count + 1) / 2;
    }
    tree->depth = height + 1;
done:
    c->scratch.used = mark;
    return c->error;
}

const f3_poly *f3_tree_root(f3_tree *tree)
{
    tree->root_view = view(tree, tree->depth - 1, 0);
    return &tree->root_view;
}

uint64_t f3_tree_bytes(const f3_tree *tree)
{
    size_t i, j;
    uint64_t total = tree ? sizeof(*tree) : 0;
    if (!tree) return 0;
    for (i = 0; i < 15; i++) {
        const level *value = &tree->levels[i];
        total += value->node_capacity * sizeof(f3_poly) +
            value->offset_capacity * sizeof(size_t) +
            value->view_capacity * sizeof(*value->views) +
            value->limb_capacity * sizeof(*value->limbs) +
            f3_poly_bytes(&value->coefficients);
        for (j = 0; j < value->node_capacity; j++)
            total += f3_poly_bytes(&value->nodes[j]);
    }
    return total;
}

void f3_clear_tree(f3_tree *tree)
{
    if (!tree) return;
    for (size_t i = 0; i < 15; ++i) clear_level(&tree->levels[i]);
    free(tree);
}

/* Transposed descent projects a parent's scaled coefficient vector
 * onto one child by a middle product with the reversed sibling.
 * The monic leading coefficient contributes a known shift. */
static int scaled_child(f3_context *c, f3_poly *out,
                          const f3_poly *parent, const f3_poly *child,
                          const f3_poly *sibling)
{
    size_t mark = c->scratch.used, size = child->length - 1;
    size_t other = sibling->length - 1, i;
    f3_poly *p, *reverse;
    c->counts[C_SCALED]++;
    if (c->options.small_kernels && size == 1 && other == 1) {
        if (f3_resize(c, out, 1)) return c->error;
        mpz_mul(out->v[0], parent->v[0], sibling->v[0]);
        mpz_add(out->v[0], out->v[0], parent->v[1]);
        mpz_mod(out->v[0], out->v[0], c->n);
        return F3_OK;
    }
    if (!(p = f3_temp(c, 1)) || !(reverse = f3_temp(c, 1))) goto done;
    if (c->options.monic_windows || (c->options.products == 1 && size == other)) {
        if (f3_slice(c, p, parent, 0, parent->length - 1, 0) ||
            f3_slice(c, reverse, sibling, 0, other, 1) ||
            f3_window(c, out, p, reverse, other - 1, other + size - 1)) goto done;
        for (i = 0; i < size; i++) {
            mpz_add(out->v[i], out->v[i], parent->v[other + i]);
            mpz_mod(out->v[i], out->v[i], c->n);
        }
    } else {
        if (f3_slice(c, reverse, sibling, 0, sibling->length, 1)) goto done;
        f3_window(c, out, parent, reverse, other, other + size);
    }
done:
    c->scratch.used = mark;
    return c->error;
}

/* Ordinary descent takes remainders by child products, sharing work
 * among all roots below a node. Scaled descent starts with the reversed
 * root reciprocal, then propagates the same leaf values by transposed
 * products. Both return values in the original root order. */
static int f3_tree_evaluate_body(f3_context *c, f3_poly *out,
                       const f3_poly *polynomial, f3_tree *tree,
                       const f3_poly *inverse)
{
    size_t mark = c->scratch.used, height, i, j, begin, destination;
    size_t parent_index, child_degree, parent_degree, sibling_index;
    f3_poly *values, *scratch, *data, *next, *reverse, *reciprocal, *swap;
    f3_poly root, child, sibling, parent;
    if (!tree || !tree->retained || !tree->depth) return c->error = F3_INVALID;
    if (!(values = f3_temp(c, 1)) || !(scratch = f3_temp(c, tree->degree)) ||
        !(data = f3_temp(c, 1)) || !(next = f3_temp(c, 1)) ||
        !(reverse = f3_temp(c, 1)) || !(reciprocal = f3_temp(c, 1))) goto done;
    root = view(tree, tree->depth - 1, 0);
    if (f3_remainder(c, data, polynomial, &root, NULL) ||
        f3_slice(c, values, data, 0, tree->degree, 0)) goto done;
    if (c->options.evaluation) {
        if (!inverse) {
            if (f3_slice(c, reverse, &root, 0, root.length, 1) ||
                f3_inverse(c, reciprocal, reverse, tree->degree)) goto done;
            inverse = reciprocal;
        }
        if (inverse->length < tree->degree) { c->error = F3_INVALID; goto done; }
        if (f3_slice(c, reverse, values, 0, tree->degree, 1) ||
            f3_slice(c, data, inverse, 0, tree->degree, 0) ||
            f3_window(c, next, reverse, data, 0, tree->degree) || f3_copy(c, values, next)) goto done;
    }
    for (height = tree->depth - 1; height > 0; height--) {
        if (f3_check(c)) goto done;
        destination = begin = 0;
        for (i = 0; i < tree->levels[height - 1].count; i++) {
            parent_index = i / 2;
            parent = view(tree, height, parent_index);
            parent_degree = parent.length - 1;
            child = view(tree, height - 1, i);
            child_degree = child.length - 1;
            if (f3_slice(c, data, values, begin, parent_degree, 0)) goto done;
            if (c->options.evaluation) {
                sibling_index = i ^ 1;
                if (sibling_index < tree->levels[height - 1].count) {
                    sibling = view(tree, height - 1, sibling_index);
                    if (scaled_child(c, next, data, &child, &sibling)) goto done;
                } else if (f3_copy(c, next, data)) goto done;
            } else if (f3_remainder(c, next, data, &child, NULL)) goto done;
            for (j = 0; j < child_degree; j++) {
                if (j < next->length) mpz_set(scratch->v[destination + j], next->v[j]);
                else mpz_set_ui(scratch->v[destination + j], 0);
            }
            destination += child_degree;
            if ((i & 1) || i + 1 == tree->levels[height - 1].count) begin += parent_degree;
        }
        swap = values; values = scratch; scratch = swap;
    }
    f3_copy(c, out, values);
done:
    c->scratch.used = mark;
    return c->error;
}

static int f3_evaluate_body(f3_context *c, f3_poly *out,
                 const f3_poly *polynomial, const f3_poly *roots)
{
    size_t mark = c->scratch.used, start, count, i;
    size_t group = c->options.evaluation_block_size;
    f3_poly *part, *values;
    if (!roots->length) return f3_resize(c, out, 0);
    if (!group) {
        if (f3_build_tree(c, &c->working_tree, roots, 1)) return c->error;
        return f3_tree_evaluate(c, out, polynomial, c->working_tree, NULL);
    }
    if (f3_resize(c, out, roots->length) || !(part = f3_temp(c, 1)) || !(values = f3_temp(c, 1))) goto done;
    for (start = 0; start < roots->length; start += count) {
        count = roots->length - start < group ? roots->length - start : group;
        if (f3_slice(c, part, roots, start, count, 0) ||
            f3_build_tree(c, &c->working_tree, part, 1) ||
            f3_tree_evaluate(c, values, polynomial, c->working_tree, NULL)) goto done;
        for (i = 0; i < count; i++) mpz_set(out->v[start + i], values->v[i]);
    }
done:
    c->scratch.used = mark;
    return c->error;
}

int f3_build_tree(f3_context *c, f3_tree **owner,
                    const f3_poly *roots, int retain)
{
    unsigned trace = c->observed ? f3_trace_enter(c, P_TREES) : 0;
    int status = f3_build_tree_body(c, owner, roots, retain);
    f3_trace_leave(c, trace);
    return c->error ? c->error : status;
}

int f3_tree_evaluate(f3_context *c, f3_poly *out,
                       const f3_poly *polynomial, f3_tree *tree,
                       const f3_poly *inverse)
{
    unsigned trace = c->observed ? f3_trace_enter(c, P_TREES) : 0;
    int status = f3_tree_evaluate_body(c, out, polynomial, tree, inverse);
    f3_trace_leave(c, trace);
    return c->error ? c->error : status;
}

int f3_evaluate(f3_context *c, f3_poly *out,
                 const f3_poly *polynomial, const f3_poly *roots)
{
    unsigned trace = c->observed ? f3_trace_enter(c, P_TREES) : 0;
    int status = f3_evaluate_body(c, out, polynomial, roots);
    f3_trace_leave(c, trace);
    return c->error ? c->error : status;
}
