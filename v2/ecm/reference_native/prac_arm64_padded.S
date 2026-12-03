// The opt-in image reuses the generated ordinary widths and first-row
// entry points. Only the five-word dispatch is replaced in this unit.
#define _ref_prac_mul5_arm64 _ref_prac_generic_mul5_arm64
#include "prac_arm64.S"
#undef _ref_prac_mul5_arm64

.macro padded_prac_save
    sub     sp, sp, #64
    .cfi_def_cfa_offset 64
    stp     x19, x20, [sp, #0]
    .cfi_offset 19, -64
    .cfi_offset 20, -56
    stp     x21, x22, [sp, #16]
    .cfi_offset 21, -48
    .cfi_offset 22, -40
    stp     x23, x24, [sp, #32]
    .cfi_offset 23, -32
    .cfi_offset 24, -24
    stp     x25, x26, [sp, #48]
    .cfi_offset 25, -16
    .cfi_offset 26, -8
.endm

.macro padded_prac_restore
    ldp     x19, x20, [sp, #0]
    .cfi_restore 19
    .cfi_restore 20
    ldp     x21, x22, [sp, #16]
    .cfi_restore 21
    .cfi_restore 22
    ldp     x23, x24, [sp, #32]
    .cfi_restore 23
    .cfi_restore 24
    ldp     x25, x26, [sp, #48]
    .cfi_restore 25
    .cfi_restore 26
    add     sp, sp, #64
    .cfi_def_cfa_offset 0
.endm

.p2align 4
.globl _ref_prac_mul5_arm64
.private_extern _ref_prac_mul5_arm64
_ref_prac_mul5_arm64:
    .cfi_startproc
    ldr     x10, [x3, #32]
    cbz     x10, L_padded_prac_entry
    b       _ref_prac_generic_mul5_arm64
    .cfi_endproc

// Five-word Montgomery radix with a four-word modulus. The redundant
// operands still use all five digits, including translated-point intermediates.
// The existing row bound T < a+N permits a sixth scratch word before shifting.

.macro padded_prac_cancel
    mul     x12, x5, x4
    umulh   x13, x24, x12
    // The canceled column carries into the next one iff x5 is nonzero.
    cmp     x5, #1
    adc     x13, x13, xzr
    accumulate x25, x12, x6, x5
    accumulate x26, x12, x7, x6
    accumulate x3, x12, x8, x7
    // The fifth modulus digit is zero. Only the two carries can reach it.
    adds    x8, x9, x13
    adc     x9, x10, xzr
.endm

.p2align 4
.globl _ref_prac_padded_mul5_arm64
.private_extern _ref_prac_padded_mul5_arm64
_ref_prac_padded_mul5_arm64:
L_padded_prac_entry:
    .cfi_startproc
    padded_prac_save
    ldp     x19, x20, [x1, #0]
    ldp     x21, x22, [x1, #16]
    ldr     x23, [x1, #32]
    ldp     x24, x25, [x3, #0]
    ldp     x26, x3, [x3, #16]
    add     x17, x2, #40

    // The first multiplication row has no previous accumulator to add.
    ldr     x11, [x2], #8
    mul     x5, x19, x11
    umulh   x13, x19, x11
    mul     x14, x20, x11
    umulh   x15, x20, x11
    adds    x6, x14, x13
    adc     x13, x15, xzr
    mul     x14, x21, x11
    umulh   x15, x21, x11
    adds    x7, x14, x13
    adc     x13, x15, xzr
    mul     x14, x22, x11
    umulh   x15, x22, x11
    adds    x8, x14, x13
    adc     x13, x15, xzr
    mul     x14, x23, x11
    umulh   x15, x23, x11
    adds    x9, x14, x13
    adc     x10, x15, xzr
    padded_prac_cancel

L_padded_prac_row5:
    ldr     x11, [x2], #8
    mul     x14, x19, x11
    umulh   x13, x19, x11
    adds    x5, x5, x14
    adc     x13, x13, xzr
    accumulate x20, x11, x6, x6
    accumulate x21, x11, x7, x7
    accumulate x22, x11, x8, x8
    accumulate x23, x11, x9, x9
    mov     x10, x13
    padded_prac_cancel
    cmp     x2, x17
    b.ne    L_padded_prac_row5

    // Store the unreduced representative after both inputs have been read.
    stp     x5, x6, [x0, #0]
    stp     x7, x8, [x0, #16]
    str     x9, [x0, #32]
    padded_prac_restore
    ret
    .cfi_endproc

// Montgomery radix R stays 2^320. Canonical a, b and N occupy four words.
// T < a+N, so the five accumulator words need one carry bit before shifting.
// Output is canonical even when the extra accumulator word is nonzero.

.macro padded_canonical_reduce
    mul     x12, x5, x4
    umulh   x13, x23, x12
    // x5 + (q*N mod 2^64) carries exactly when x5 is nonzero.
    cmp     x5, #1
    adc     x13, x13, xzr
    accumulate x24, x12, x6, x5
    accumulate x25, x12, x7, x6
    accumulate x26, x12, x8, x7
    adds    x8, x9, x13
    adc     x9, x16, xzr
.endm

.p2align 2
.globl _ref_padded_canonical4_arm64
.private_extern _ref_padded_canonical4_arm64
_ref_padded_canonical4_arm64:
    .cfi_startproc
    padded_prac_save
    ldp     x19, x20, [x1, #0]
    ldp     x21, x22, [x1, #16]
    ldp     x23, x24, [x3, #0]
    ldp     x25, x26, [x3, #16]
    add     x17, x2, #32
    mov     x5, xzr
    mov     x6, xzr
    mov     x7, xzr
    mov     x8, xzr
    mov     x9, xzr

L_padded_canonical_product_row:
    ldr     x11, [x2], #8
    mul     x14, x19, x11
    umulh   x13, x19, x11
    adds    x5, x5, x14
    adc     x13, x13, xzr
    accumulate x20, x11, x6, x6
    accumulate x21, x11, x7, x7
    accumulate x22, x11, x8, x8
    adds    x9, x9, x13
    adc     x16, xzr, xzr
    padded_canonical_reduce
    cmp     x2, x17
    b.ne    L_padded_canonical_product_row

    // The padded digit is zero, but its cancellation still changes R.
    mov     x16, xzr
    padded_canonical_reduce
    // One subtraction suffices. Include the fifth digit in the borrow test.
    subs    x11, x5, x23
    sbcs    x12, x6, x24
    sbcs    x13, x7, x25
    sbcs    x14, x8, x26
    sbcs    xzr, x9, xzr
    csel    x5, x11, x5, hs
    csel    x6, x12, x6, hs
    csel    x7, x13, x7, hs
    csel    x8, x14, x8, hs
    // Defer all stores so either input can alias the destination.
    stp     x5, x6, [x0, #0]
    stp     x7, x8, [x0, #16]
    str     xzr, [x0, #32]
    padded_prac_restore
    ret
    .cfi_endproc
