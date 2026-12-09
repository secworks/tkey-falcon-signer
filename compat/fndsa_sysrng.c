// Fail closed if callers request OS randomness on a freestanding target.
#include <stddef.h>

// Device signing uses an explicit seed from its hardware random source.
int fndsa_sysrng(void *dst, size_t len) {
    (void)dst;
    (void)len;
    return 0;
}
