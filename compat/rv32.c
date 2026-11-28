// Compiler runtime operations emitted by Clang for freestanding RV32.
#include <stdint.h>

// Select second when flag is one. Both paths use the same operations.
static uint32_t select_word(uint32_t first, uint32_t second, uint32_t flag) {
    return first ^ ((first ^ second) & (0 - flag));
}

// Shift a two-word integer left. The compiler supplies a count below 64.
uint64_t __ashldi3(uint64_t value, int count) {
    uint32_t low = (uint32_t)value;
    uint32_t high = (uint32_t)(value >> 32);
    uint32_t shift = (uint32_t)count & 31;
    uint32_t wide = (uint32_t)count >> 5;
    uint32_t carry = (low >> ((32 - shift) & 31)) & (0 - (uint32_t)(shift != 0));
    uint32_t output_high = select_word((high << shift) | carry, low << shift, wide);
    uint32_t output_low = select_word(low << shift, 0, wide);
    return ((uint64_t)output_high << 32) | output_low;
}

// Shift a two-word integer right with the given high-word fill bits.
static uint64_t shift_right(uint64_t value, int count, uint32_t fill) {
    uint32_t low = (uint32_t)value;
    uint32_t high = (uint32_t)(value >> 32);
    uint32_t shift = (uint32_t)count & 31;
    uint32_t wide = (uint32_t)count >> 5;
    uint32_t nonzero = 0 - (uint32_t)(shift != 0);
    uint32_t reverse = (32 - shift) & 31;
    uint32_t shifted_high = (high >> shift) | ((fill << reverse) & nonzero);
    uint32_t shifted_low = (low >> shift) | ((high << reverse) & nonzero);
    uint32_t output_high = select_word(shifted_high, fill, wide);
    uint32_t output_low = select_word(shifted_low, shifted_high, wide);
    return ((uint64_t)output_high << 32) | output_low;
}

// Logical right shift of a two-word integer.
uint64_t __lshrdi3(uint64_t value, int count) { return shift_right(value, count, 0); }

// Arithmetic right shift of a two-word integer.
uint64_t __ashrdi3(uint64_t value, int count) {
    return shift_right(value, count, 0 - (uint32_t)(value >> 63));
}

// Compute the remainder without a hardware divide instruction.
uint32_t __umodsi3(uint32_t value, uint32_t divisor) {
    uint32_t remainder = 0;
    for (uint32_t i = 0; i < 32; i++) {
        uint32_t carry = remainder >> 31;
        remainder = (remainder << 1) | (value >> 31);
        value <<= 1;
        uint32_t subtract = carry | (uint32_t)(remainder >= divisor);
        remainder -= divisor & (0 - subtract);
    }
    return remainder;
}
