OUTPUT_ARCH(riscv)
ENTRY(_start)

MEMORY
{
    RAM (rwx) : ORIGIN = 0x40000000, LENGTH = 128K
}

SECTIONS
{
    .text : {
        KEEP(*(.text.init))
        *(EXCLUDE_FILE (*ng_*.o) .text .text.* .rodata .rodata.* .srodata .srodata.*)
    } > RAM

    .data : {
        *(.data .data.* .sdata .sdata.*)
    } > RAM

    .boot : ALIGN(16) {
        __signing_workspace = .;
        *ng_*.o(.text .text.* .rodata .rodata.* .srodata .srodata.*)
        . = ALIGN(16);
        __keygen_workspace = .;
    } > RAM

    __signing_end = __signing_workspace + 156 * 512 + 15;
    __keygen_end = __keygen_workspace + 52 * 512 + 7;

    .bss ALIGN(MAX(__signing_end, __keygen_end), 16) (NOLOAD) : {
        . = ALIGN(4);
        _sbss = .;
        *(.bss .bss.* .sbss .sbss.* COMMON)
        . = ALIGN(4);
        _ebss = .;
    } > RAM

    __stack_bottom = ORIGIN(RAM) + LENGTH(RAM) - 8K;
    ASSERT(_ebss <= __stack_bottom,
           "Falcon workspaces and static data leave less than 8 KiB for the stack")
}
