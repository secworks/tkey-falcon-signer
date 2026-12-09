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
        *(EXCLUDE_FILE (*kgen*.o) .text .text.*)
        *(EXCLUDE_FILE (*kgen*.o) .rodata .rodata.* .srodata .srodata.*)
    } > RAM

    .data : {
        *(.data .data.* .sdata .sdata.*)
    } > RAM

    .boot : ALIGN(32) {
        __boot_start = .;
        *kgen*.o(.text .text.* .rodata .rodata.* .srodata .srodata.*)
        . = ALIGN(32);
        __keygen_workspace = .;
    } > RAM

    /* Reuse the startup-only key generation region once it is data-only. */
    __message_buffer_size = DEFINED(__benchmark_device) ? 0 : 4096;
    __signing_workspace_size = 28 * 512 + 31;
    __keygen_workspace_size = 22 * 512 + 31;
    __message_buffer = __boot_start;
    __signing_workspace = __message_buffer + __message_buffer_size;
    __signing_end = __signing_workspace + __signing_workspace_size;
    __keygen_end = __keygen_workspace + __keygen_workspace_size;

    .bss ALIGN(MAX(__signing_end, __keygen_end), 16) (NOLOAD) : {
        . = ALIGN(4);
        _sbss = .;
        *(.bss .bss.* .sbss .sbss.* COMMON)
        . = ALIGN(4);
        _ebss = .;
    } > RAM

    __stack_bottom = ORIGIN(RAM) + LENGTH(RAM) - 8K;
    ASSERT(_ebss <= __stack_bottom,
           "Signing workspaces and static data leave less than 8 KiB for the stack")
}
