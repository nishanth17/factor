// Fused subtraction and Montgomery multiplication for affine ECM terms.
// The row scan and first-row contract follow the in-tree four-limb PRAC
// kernel. The saved difference and updated product are canonical modulo N.
.text

.macro accumulate multiplicand, digit, column, result
    mul     x14, \multiplicand, \digit
    umulh   x15, \multiplicand, \digit
    adds    x14, x14, \column
    adc     x15, x15, xzr
    adds    \result, x14, x13
    adc     x13, x15, xzr
.endm

.p2align 2
.globl _ref_paired_term4_arm64
.private_extern _ref_paired_term4_arm64
_ref_paired_term4_arm64:
    .cfi_startproc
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
    // x0 carries the running product, x1 the saved recovery term.
    // Inputs are canonical. Correct the subtraction before saving the
    // term and retain its limbs as the Montgomery multiplicand.
    ldp     x19, x20, [x2]
    ldp     x21, x22, [x2, #16]
    mov     x16, x5
    ldp     x5, x6, [x3]
    ldp     x7, x8, [x3, #16]
    ldp     x23, x24, [x4]
    ldp     x25, x26, [x4, #16]
    mov     x4, x16
    subs    x19, x19, x5
    sbcs    x20, x20, x6
    sbcs    x21, x21, x7
    sbcs    x22, x22, x8
    csetm   x9, lo
    and     x5, x23, x9
    and     x6, x24, x9
    and     x7, x25, x9
    and     x8, x26, x9
    adds    x19, x19, x5
    adcs    x20, x20, x6
    adcs    x21, x21, x7
    adc     x22, x22, x8
    stp     x19, x20, [x1]
    stp     x21, x22, [x1, #16]
    mov     x2, x0
    add     x17, x2, #32
    adr     x10, L_paired_term4
    b       _ref_prac_first_row4_arm64
    nop
    nop

L_paired_term4:
    ldr     x11, [x2], #8
    mul     x14, x19, x11
    umulh   x13, x19, x11
    adds    x5, x5, x14
    adc     x13, x13, xzr
    accumulate x20, x11, x6, x6
    accumulate x21, x11, x7, x7
    accumulate x22, x11, x8, x8
    mov     x16, x13

    mul     x12, x5, x4
    umulh   x13, x23, x12
    // The low product plus x5 is either zero or exactly 2^64.
    cmp     x5, #1
    adc     x13, x13, xzr
    accumulate x24, x12, x6, x5
    accumulate x25, x12, x7, x6
    accumulate x26, x12, x8, x7
    add     x8, x16, x13

    cmp     x2, x17
    b.ne    L_paired_term4
    // With N < R/16 the REDC output lies below 2*N.
    subs    x9, x5, x23
    sbcs    x10, x6, x24
    sbcs    x11, x7, x25
    sbcs    x12, x8, x26
    csel    x5, x9, x5, hs
    csel    x6, x10, x6, hs
    csel    x7, x11, x7, hs
    csel    x8, x12, x8, hs
    stp     x5, x6, [x0, #0]
    stp     x7, x8, [x0, #16]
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
    ret
    .cfi_endproc
