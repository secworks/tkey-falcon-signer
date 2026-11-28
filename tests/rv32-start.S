// QEMU virt entry point and test finisher. The ELF loader zeroes BSS.
.section .text.init, "ax"
.globl _start
_start:
    li sp, 0x80040000
    call main
    li t0, 0x100000
    beqz a0, success
    slli a0, a0, 16
    li t1, 0x3333
    or a0, a0, t1
    j finish
success:
    li a0, 0x5555
finish:
    sw a0, 0(t0)
1:
    j 1b
