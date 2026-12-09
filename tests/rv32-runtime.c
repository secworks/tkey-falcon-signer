// Freestanding runtime routines for the standalone QEMU test.
#include <stdint.h>
#include <string.h>

// Copy bytes between nonoverlapping ranges.
void *memcpy(void *dest, const void *src, size_t len) {
    uint8_t *out = dest;
    const uint8_t *in = src;
    for (size_t i = 0; i < len; i++) {
        out[i] = in[i];
    }
    return dest;
}

// Fill a byte range.
void *memset(void *dest, int value, size_t len) {
    uint8_t *out = dest;
    for (size_t i = 0; i < len; i++) {
        out[i] = (uint8_t)value;
    }
    return dest;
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
