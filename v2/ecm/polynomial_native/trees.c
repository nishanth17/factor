#include "internal.h"
#include <stdlib.h>
#include <string.h>

typedef struct {
    polynomial_poly coefficients, *nodes;
    size_t *offsets, node_capacity, offset_capacity, count;
    mpz_t *views;
    unsigned char *sizes;
    mp_limb_t *limbs;
    size_t coefficient_capacity, limb_capacity;
} level;

struct polynomial_tree {
    level levels[15];
    size_t depth, degree;
    unsigned layout;
    int retained;
    polynomial_poly root_view;
    mpz_t *transient;
    size_t transient_capacity, limb_width;
};

static const mp_limb_t one = 1;

static size_t node_length(const polynomial_tree *tree, size_t height, size_t index)
{
    const level *value = &tree->levels[height];
    if (tree->layout == POLYNOMIAL_TREE_NESTED) return value->nodes[index].length;
    return value->offsets[index + 1] - value->offsets[index];
}

static polynomial_poly view(polynomial_tree *tree, size_t height, size_t index, unsigned slot)
{
    level *value = &tree->levels[height];
    if (tree->layout == POLYNOMIAL_TREE_NESTED) return value->nodes[index];
    size_t length = node_length(tree, height, index), offset = value->offsets[index];
    if (tree->layout == POLYNOMIAL_TREE_FLAT)
        return (polynomial_poly){.v = value->coefficients.v + offset, .length = length};
    if (value->views)
        return (polynomial_poly){.v = value->views + offset, .length = length};

    /* A lower node borrows its level's limbs only through the current
     * multiplication or remainder. The two slots can describe siblings
     * simultaneously. The root still has a persistent descriptor. */
    offset -= index;
    mpz_t *borrowed = tree->transient + slot * tree->transient_capacity;
    const mp_limb_t *words = value->limbs + offset * tree->limb_width;
    for (size_t j = 0; j + 1 < length; ++j, words += tree->limb_width) {
        mpz_roinit_n(borrowed[j], words, value->sizes[offset + j]);
    }
    mpz_roinit_n(borrowed[length - 1], &one, 1);
    return (polynomial_poly){.v = borrowed, .length = length};
}

static int prepare_transient(polynomial_context *c, polynomial_tree *tree, size_t degree)
{
    if (degree == 1) return POLYNOMIAL_OK;
    /* The largest node below the root has the largest power-of-two
     * degree strictly below the root degree. Include its leading one. */
    size_t max_child = 1;
    while (2 * max_child < degree) max_child *= 2;
    size_t requested = max_child + 1;
    if (requested > tree->transient_capacity) {
        mpz_t *transient = polynomial_allocate(c, 2 * requested, sizeof(*transient));
        if (!transient) return c->error;
        free(tree->transient);
        tree->transient = transient;
        tree->transient_capacity = requested;
    }
    return POLYNOMIAL_OK;
}

static int prepare_compact(polynomial_context *c, level *value, size_t nodes,
                            size_t degree)
{
    /* The root's view can escape across stage-two blocks. Other levels
     * retain only a byte per coefficient in addition to the limb slots. */
    size_t terms = nodes == 1 ? degree + 1 : degree;
    size_t words = degree * mpz_size(c->n);
    /* Rebuilding with a different degree can turn a former root level
     * into a lower level, or the reverse. */
    int same_kind = (nodes == 1) == (value->views != NULL);
    if (same_kind && terms <= value->coefficient_capacity && words <= value->limb_capacity)
        return POLYNOMIAL_OK;
    if (same_kind && terms < value->coefficient_capacity) terms = value->coefficient_capacity;
    if (words < value->limb_capacity) words = value->limb_capacity;

    mpz_t *views = NULL;
    unsigned char *sizes = NULL;
    if (nodes == 1) {
        views = polynomial_allocate(c, terms, sizeof(*views));
        if (!views) return c->error;
    } else {
        sizes = polynomial_allocate(c, terms, sizeof(*sizes));
        if (!sizes) return c->error;
    }
    mp_limb_t *limbs = polynomial_allocate(c, words, sizeof(*limbs));
    if (!limbs) {
        free(views);
        free(sizes);
        return c->error;
    }

    /* This level is about to be rebuilt, with no reads from its old limbs. */
    free(value->views);
    free(value->sizes);
    free(value->limbs);
    value->views = views;
    value->sizes = sizes;
    value->limbs = limbs;
    value->coefficient_capacity = terms;
    value->limb_capacity = words;
    return POLYNOMIAL_OK;
}

static int prepare_level(polynomial_context *c, polynomial_tree *tree, size_t height,
                          size_t nodes, size_t degree)
{
    level *value = &tree->levels[height];
    polynomial_poly *polynomials;
    size_t *offsets;
    if (tree->layout != POLYNOMIAL_TREE_NESTED) {
        if (value->offset_capacity < nodes + 1) {
            offsets = polynomial_allocate(c, nodes + 1, sizeof(size_t));
            if (!offsets) return c->error;
            free(value->offsets); value->offsets = offsets;
            value->offset_capacity = nodes + 1;
        }
        if (tree->layout == POLYNOMIAL_TREE_COMPACT) {
            if (prepare_compact(c, value, nodes, degree)) return c->error;
        } else if (polynomial_resize(c, &value->coefficients, degree + nodes)) {
            return c->error;
        }
    } else if (value->node_capacity < nodes) {
        polynomials = polynomial_allocate(c, nodes, sizeof(polynomial_poly));
        if (!polynomials) return c->error;
        if (value->node_capacity) memcpy(polynomials, value->nodes, value->node_capacity * sizeof(polynomial_poly));
        free(value->nodes); value->nodes = polynomials;
        value->node_capacity = nodes;
    }
    value->count = nodes;
    return POLYNOMIAL_OK;
}

static int store_compact(polynomial_context *c, level *value, size_t index,
                         const polynomial_poly *p, size_t offset)
{
    size_t width = mpz_size(c->n), length = p->length;
    if (!length || offset < index || mpz_cmp_ui(p->v[length - 1], 1) != 0)
        return c->error = POLYNOMIAL_INVALID;
    size_t first = offset - index, last = first + length - 1;
    if (last > value->limb_capacity / width ||
        (value->views ? offset + length : last) > value->coefficient_capacity)
        return c->error = POLYNOMIAL_INVALID;

    /* Earlier leading ones consume no limb slot. The root alone has
     * persistent mpz descriptors, all other views are made at the reader. */
    mp_limb_t *slot = value->limbs + first * width;
    for (size_t j = 0; j + 1 < length; ++j, slot += width) {
        size_t used = mpz_size(p->v[j]);
        if (used > width || mpz_sgn(p->v[j]) < 0) {
            return c->error = POLYNOMIAL_INVALID;
        }
        if (used) memcpy(slot, mpz_limbs_read(p->v[j]), used * sizeof(*slot));
        else *slot = 0;
        if (value->views) mpz_roinit_n(value->views[offset + j], slot, (mp_size_t)used);
        else value->sizes[first + j] = (unsigned char)used;
    }
    if (value->views) mpz_roinit_n(value->views[offset + length - 1], &one, 1);
    c->counts[C_COPY] += length;
    c->counts[C_WORK] += length;
    return POLYNOMIAL_OK;
}

static int store(polynomial_context *c, polynomial_tree *tree, size_t height,
                  size_t index, const polynomial_poly *p, size_t *offset)
{
    level *value = &tree->levels[height];
    size_t i;
    if (tree->layout == POLYNOMIAL_TREE_NESTED) return polynomial_copy(c, &value->nodes[index], p);
    value->offsets[index] = *offset;
    if (tree->layout == POLYNOMIAL_TREE_COMPACT) {
        if (store_compact(c, value, index, p, *offset)) return c->error;
    } else {
        for (i = 0; i < p->length; i++) {
            mpz_set(value->coefficients.v[*offset + i], p->v[i]);
        }
    }
    *offset += p->length;
    value->offsets[index + 1] = *offset;
    return POLYNOMIAL_OK;
}

static void clear_nodes(level *value)
{
    size_t i;
    for (i = 0; i < value->node_capacity; i++) polynomial_clear(&value->nodes[i]);
    value->count = 0;
}

static void clear_level(level *value)
{
    clear_nodes(value);
    polynomial_clear(&value->coefficients);
    free(value->nodes);
    free(value->offsets);
    free(value->sizes);
    free(value->views);
    free(value->limbs);
    *value = (level){0};
}

/* Giant products need only the root. A rolling pair of levels discards
 * intermediate nodes once their parents have been formed. */
static int root_only(polynomial_context *c, polynomial_tree *tree, const polynomial_poly *roots,
                       const polynomial_poly *negated, polynomial_poly *product)
{
    size_t i, count = roots->length, offset = 0, source = 0, destination;
    polynomial_poly left, right;
    /* Root-only construction must not retain a hidden full tree. Flat
     * coefficient buffers alternate at O(degree) capacity. Nested nodes
     * release a consumed level, matching the existing rebuild alternative;
     * node descriptors and arithmetic scratch remain reusable. */
    for (i = 2; i < 15; i++) {
        clear_nodes(&tree->levels[i]);
        polynomial_clear(&tree->levels[i].coefficients);
    }
    if (tree->layout == POLYNOMIAL_TREE_NESTED) {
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
        if (polynomial_check(c)) return c->error;
        destination = 1 - source;
        if (prepare_level(c, tree, destination, (count + 1) / 2, roots->length)) return c->error;
        offset = 0;
        for (i = 0; i < count; i += 2) {
            left = view(tree, source, i, 0);
            if (i + 1 < count) {
                right = view(tree, source, i + 1, 1);
                if (c->options.monic_products) polynomial_monic(c, product, &left, &right);
                else polynomial_multiply(c, product, &left, &right);
                if (c->error) return c->error;
            } else if (polynomial_copy(c, product, &left)) return c->error;
            if (store(c, tree, destination, i / 2, product, &offset)) return c->error;
            c->counts[C_TREE]++;
        }
        if (tree->layout == POLYNOMIAL_TREE_NESTED) clear_nodes(&tree->levels[source]);
        source = destination; count = (count + 1) / 2;
    }
    tree->depth = source + 1;
    return POLYNOMIAL_OK;
}

/* A balanced subproduct tree starts with X-root at each leaf. Pairing
 * similarly sized polynomials lets fast multiplication build the full
 * product. Keeping baby levels also makes them available for evaluation. */
static int polynomial_build_tree_body(polynomial_context *c, polynomial_tree **owner,
                    const polynomial_poly *roots, int retain)
{
    size_t mark = c->scratch.used, i, offset = 0, count, height = 0;
    polynomial_poly *product, *negated = NULL, left, right;
    polynomial_tree *tree = *owner;
    /* Retained trees preserve every level; root-only plans use two levels.
     * These are representation choices, never production resource quotas. */
    if (!roots->length || roots->length > 8192) return c->error = POLYNOMIAL_INVALID;
    if (!tree) {
        tree = polynomial_allocate(c, 1, sizeof(*tree));
        if (!tree) return c->error;
        *owner = tree;
    }
    unsigned layout = c->options.tree_layout;
    if (!retain && layout == POLYNOMIAL_TREE_COMPACT) layout = POLYNOMIAL_TREE_NESTED;
    if (tree->layout != layout) {
        /* A standalone evaluator and continuation may reuse this owner
         * with different lifetime requirements for the working tree. */
        for (i = 0; i < 15; ++i) clear_level(&tree->levels[i]);
        tree->layout = layout;
    }
    tree->degree = roots->length;
    if (layout == POLYNOMIAL_TREE_COMPACT) {
        tree->limb_width = mpz_size(c->n);
        if (prepare_transient(c, tree, tree->degree)) return c->error;
    } else if (tree->transient) {
        free(tree->transient);
        tree->transient = NULL;
        tree->transient_capacity = 0;
    }
    tree->retained = retain || roots->length == 1;
    if (!(product = polynomial_temp(c, 2))) goto done;
    if (polynomial_roots_enabled(c)) {
        if (!(negated = polynomial_temp(c, roots->length)) || polynomial_negate_roots(c, negated, roots)) goto done;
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
        if (polynomial_check(c)) goto done;
        if (height + 1 >= 15 || prepare_level(c, tree, height + 1, (count + 1) / 2, roots->length)) goto done;
        offset = 0;
        for (i = 0; i < count; i += 2) {
            left = view(tree, height, i, 0);
            if (i + 1 < count) {
                right = view(tree, height, i + 1, 1);
                if (c->options.monic_products) polynomial_monic(c, product, &left, &right);
                else polynomial_multiply(c, product, &left, &right);
                if (c->error) goto done;
            } else if (polynomial_copy(c, product, &left)) goto done;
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

const polynomial_poly *polynomial_tree_root(polynomial_tree *tree)
{
    tree->root_view = view(tree, tree->depth - 1, 0, 0);
    return &tree->root_view;
}

uint64_t polynomial_tree_bytes(const polynomial_tree *tree)
{
    size_t i, j;
    uint64_t total = tree ? sizeof(*tree) : 0;
    if (!tree) return 0;
    total += 2 * tree->transient_capacity * sizeof(*tree->transient);
    for (i = 0; i < 15; i++) {
        const level *value = &tree->levels[i];
        total += value->node_capacity * sizeof(polynomial_poly) +
            value->offset_capacity * sizeof(size_t) +
            value->coefficient_capacity *
                (value->views ? sizeof(*value->views) : sizeof(*value->sizes)) +
            value->limb_capacity * sizeof(*value->limbs) +
            polynomial_poly_bytes(&value->coefficients);
        for (j = 0; j < value->node_capacity; j++)
            total += polynomial_poly_bytes(&value->nodes[j]);
    }
    return total;
}

void polynomial_clear_tree(polynomial_tree *tree)
{
    if (!tree) return;
    for (size_t i = 0; i < 15; ++i) clear_level(&tree->levels[i]);
    free(tree->transient);
    free(tree);
}

/* Transposed descent projects a parent's scaled coefficient vector
 * onto one child by a middle product with the reversed sibling.
 * The monic leading coefficient contributes a known shift. */
static int scaled_child(polynomial_context *c, polynomial_poly *out,
                          const polynomial_poly *parent, size_t size,
                          const polynomial_poly *sibling)
{
    size_t mark = c->scratch.used;
    size_t other = sibling->length - 1, i;
    polynomial_poly *p, *reverse;
    c->counts[C_SCALED]++;
    if (c->options.small_kernels && size == 1 && other == 1) {
        if (polynomial_resize(c, out, 1)) return c->error;
        mpz_mul(out->v[0], parent->v[0], sibling->v[0]);
        mpz_add(out->v[0], out->v[0], parent->v[1]);
        mpz_mod(out->v[0], out->v[0], c->n);
        return POLYNOMIAL_OK;
    }
    if (!(p = polynomial_temp(c, 1)) || !(reverse = polynomial_temp(c, 1))) goto done;
    if (c->options.monic_windows || (c->options.products == 1 && size == other)) {
        if (polynomial_slice(c, p, parent, 0, parent->length - 1, 0) ||
            polynomial_slice(c, reverse, sibling, 0, other, 1) ||
            polynomial_window(c, out, p, reverse, other - 1, other + size - 1)) goto done;
        for (i = 0; i < size; i++) {
            mpz_add(out->v[i], out->v[i], parent->v[other + i]);
            mpz_mod(out->v[i], out->v[i], c->n);
        }
    } else {
        if (polynomial_slice(c, reverse, sibling, 0, sibling->length, 1)) goto done;
        polynomial_window(c, out, parent, reverse, other, other + size);
    }
done:
    c->scratch.used = mark;
    return c->error;
}

/* Ordinary descent takes remainders by child products, sharing work
 * among all roots below a node. Scaled descent starts with the reversed
 * root reciprocal, then propagates the same leaf values by transposed
 * products. Both return values in the original root order. */
static int polynomial_tree_evaluate_body(polynomial_context *c, polynomial_poly *out,
                       const polynomial_poly *polynomial, polynomial_tree *tree,
                       const polynomial_poly *inverse)
{
    size_t mark = c->scratch.used, height, i, j, begin, destination;
    size_t parent_index, child_degree, parent_degree, sibling_index;
    polynomial_poly *values, *scratch, *data, *next, *reverse, *reciprocal, *swap;
    polynomial_poly root, child, sibling;
    if (!tree || !tree->retained || !tree->depth) return c->error = POLYNOMIAL_INVALID;
    if (!(values = polynomial_temp(c, 1)) || !(scratch = polynomial_temp(c, tree->degree)) ||
        !(data = polynomial_temp(c, 1)) || !(next = polynomial_temp(c, 1)) ||
        !(reverse = polynomial_temp(c, 1)) || !(reciprocal = polynomial_temp(c, 1))) goto done;
    root = view(tree, tree->depth - 1, 0, 0);
    if (polynomial_remainder(c, data, polynomial, &root, NULL)) goto done;
    if (c->options.evaluation && inverse && inverse->length < tree->degree) {
        size_t span = data->length;
        if (c->execution != POLYNOMIAL_RNS_SHORT_ROOT_PROJECTION_MODE || span > inverse->length) {
            c->error = POLYNOMIAL_INVALID;
            goto done;
        }
        /* Restore the zero prefix after the low product. Each of the
         * alternating descent buffers must hold an entire tree level. */
        if (polynomial_slice(c, reverse, data, 0, span, 1) ||
            polynomial_slice(c, reciprocal, inverse, 0, span, 0) ||
            polynomial_window(c, next, reverse, reciprocal, 0, span) ||
            polynomial_resize(c, values, tree->degree)) goto done;
        size_t prefix = tree->degree - span;
        for (i = 0; i < prefix; ++i) mpz_set_ui(values->v[i], 0);
        for (i = 0; i < span; ++i) mpz_set(values->v[prefix + i], next->v[i]);
        c->counts[C_COPY] += tree->degree;
        c->counts[C_WORK] += tree->degree;
    } else {
        if (polynomial_slice(c, values, data, 0, tree->degree, 0)) goto done;
        if (c->options.evaluation) {
            if (!inverse) {
                if (polynomial_slice(c, reverse, &root, 0, root.length, 1) ||
                    polynomial_inverse(c, reciprocal, reverse, tree->degree)) goto done;
                inverse = reciprocal;
            }
            if (polynomial_slice(c, reverse, values, 0, tree->degree, 1) ||
                polynomial_slice(c, data, inverse, 0, tree->degree, 0) ||
                polynomial_window(c, next, reverse, data, 0, tree->degree) || polynomial_copy(c, values, next)) goto done;
        }
    }
    for (height = tree->depth - 1; height > 0; height--) {
        if (polynomial_check(c)) goto done;
        destination = begin = 0;
        for (i = 0; i < tree->levels[height - 1].count; i++) {
            parent_index = i / 2;
            parent_degree = node_length(tree, height, parent_index) - 1;
            child_degree = node_length(tree, height - 1, i) - 1;
            if (polynomial_slice(c, data, values, begin, parent_degree, 0)) goto done;
            if (c->options.evaluation) {
                sibling_index = i ^ 1;
                if (sibling_index < tree->levels[height - 1].count) {
                    sibling = view(tree, height - 1, sibling_index, 0);
                    if (scaled_child(c, next, data, child_degree, &sibling)) goto done;
                } else if (polynomial_copy(c, next, data)) goto done;
            } else {
                child = view(tree, height - 1, i, 0);
                if (polynomial_remainder(c, next, data, &child, NULL)) goto done;
            }
            for (j = 0; j < child_degree; j++) {
                if (j < next->length) mpz_set(scratch->v[destination + j], next->v[j]);
                else mpz_set_ui(scratch->v[destination + j], 0);
            }
            destination += child_degree;
            if ((i & 1) || i + 1 == tree->levels[height - 1].count) begin += parent_degree;
        }
        swap = values; values = scratch; scratch = swap;
    }
    polynomial_copy(c, out, values);
done:
    c->scratch.used = mark;
    return c->error;
}

static int polynomial_evaluate_body(polynomial_context *c, polynomial_poly *out,
                 const polynomial_poly *polynomial, const polynomial_poly *roots)
{
    size_t mark = c->scratch.used, start, count, i;
    size_t group = c->options.evaluation_block_size;
    polynomial_poly *part, *values;
    if (!roots->length) return polynomial_resize(c, out, 0);
    if (!group) {
        if (polynomial_build_tree(c, &c->working_tree, roots, 1)) return c->error;
        return polynomial_tree_evaluate(c, out, polynomial, c->working_tree, NULL);
    }
    if (polynomial_resize(c, out, roots->length) || !(part = polynomial_temp(c, 1)) || !(values = polynomial_temp(c, 1))) goto done;
    for (start = 0; start < roots->length; start += count) {
        count = roots->length - start < group ? roots->length - start : group;
        if (polynomial_slice(c, part, roots, start, count, 0) ||
            polynomial_build_tree(c, &c->working_tree, part, 1) ||
            polynomial_tree_evaluate(c, values, polynomial, c->working_tree, NULL)) goto done;
        for (i = 0; i < count; i++) mpz_set(out->v[start + i], values->v[i]);
    }
done:
    c->scratch.used = mark;
    return c->error;
}

int polynomial_build_tree(polynomial_context *c, polynomial_tree **owner,
                    const polynomial_poly *roots, int retain)
{
    unsigned trace = c->observed ? polynomial_trace_enter(c, P_TREES) : 0;
    int status = polynomial_build_tree_body(c, owner, roots, retain);
    polynomial_trace_leave(c, trace);
    return c->error ? c->error : status;
}

int polynomial_tree_evaluate(polynomial_context *c, polynomial_poly *out,
                       const polynomial_poly *polynomial, polynomial_tree *tree,
                       const polynomial_poly *inverse)
{
    unsigned trace = c->observed ? polynomial_trace_enter(c, P_TREES) : 0;
    int status = polynomial_tree_evaluate_body(c, out, polynomial, tree, inverse);
    polynomial_trace_leave(c, trace);
    return c->error ? c->error : status;
}

int polynomial_evaluate(polynomial_context *c, polynomial_poly *out,
                 const polynomial_poly *polynomial, const polynomial_poly *roots)
{
    unsigned trace = c->observed ? polynomial_trace_enter(c, P_TREES) : 0;
    int status = polynomial_evaluate_body(c, out, polynomial, roots);
    polynomial_trace_leave(c, trace);
    return c->error ? c->error : status;
}
