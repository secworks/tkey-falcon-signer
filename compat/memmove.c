// Overlap-safe byte copying for the freestanding Falcon build.
#include <stdint.h>
#include <string.h>

// Preserve the original bytes when the destination overlaps the source.
void *memmove(void *dest, const void *src, size_t len) {
    uint8_t *out = dest;
    const uint8_t *in = src;
    if ((uintptr_t)out <= (uintptr_t)in) {
        for (size_t i = 0; i < len; i++) {
            out[i] = in[i];
        }
    } else {
        while (len > 0) {
            len--;
            out[len] = in[len];
        }
    }
    return dest;
}
