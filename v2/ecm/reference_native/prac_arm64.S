// Five-limb integrated operand scanning in the redundant PRAC domain.
// The caller supplies 0 <= a,b < 4N and N < R/16, R = 2^320.
// Before each row the accumulator is below a+N; the two added rows
// together stay below (a+N)*2^64. Six resident words hold the sum.
// The eliminated low word lets the reduction row shift at writeback.
.text
.p2align 2
.globl _ref_prac_mul5_arm64
.private_extern _ref_prac_mul5_arm64
_ref_prac_mul5_arm64:
    .cfi_startproc
    sub     sp, sp, #80
    .cfi_def_cfa_offset 80
    stp     x19, x20, [sp]
    .cfi_offset 19, -80
    .cfi_offset 20, -72
    stp     x21, x22, [sp, #16]
    .cfi_offset 21, -64
    .cfi_offset 22, -56
    stp     x23, x24, [sp, #32]
    .cfi_offset 23, -48
    .cfi_offset 24, -40
    stp     x25, x26, [sp, #48]
    .cfi_offset 25, -32
    .cfi_offset 26, -24
    stp     x27, x28, [sp, #64]
    .cfi_offset 27, -16
    .cfi_offset 28, -8
    ldp     x19, x20, [x1]
    ldp     x21, x22, [x1, #16]
    ldr     x23, [x1, #32]
    ldp     x24, x25, [x3]
    ldp     x26, x27, [x3, #16]
    ldr     x28, [x3, #32]
    add     x17, x2, #40
    mov     x5, xzr
    mov     x6, xzr
    mov     x7, xzr
    mov     x8, xzr
    mov     x9, xzr

// Feed x13 (the previous high word) into a product and accumulator
// column. A column can be written in place or one word down.
.macro accumulate multiplicand, digit, column, result
    mul     x14, \multiplicand, \digit
    umulh   x15, \multiplicand, \digit
    adds    x14, x14, \column
    adc     x15, x15, xzr
    adds    \result, x14, x13
    adc     x13, x15, xzr
.endm

L_prac_row:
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

    mul     x12, x5, x4
    umulh   x13, x24, x12
    // The low product plus x5 is either zero or exactly 2^64.
    cmp     x5, #1
    adc     x13, x13, xzr
    accumulate x25, x12, x6, x5
    accumulate x26, x12, x7, x6
    accumulate x27, x12, x8, x7
    accumulate x28, x12, x9, x8
    add     x9, x10, x13

    cmp     x2, x17
    b.ne    L_prac_row
    stp     x5, x6, [x0]
    stp     x7, x8, [x0, #16]
    str     x9, [x0, #32]
    ldp     x19, x20, [sp]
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
    ldp     x27, x28, [sp, #64]
    .cfi_restore 27
    .cfi_restore 28
    add     sp, sp, #80
    .cfi_def_cfa_offset 0
    ret
    .cfi_endproc
