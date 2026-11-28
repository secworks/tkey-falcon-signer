// Freestanding declarations for the string functions used by Falcon.
#ifndef FALCON_DEVICE_STRING_H
#define FALCON_DEVICE_STRING_H

#include <stddef.h>

// Copy bytes between nonoverlapping ranges. Provided by tkey-libs.
void *memcpy(void *dest, const void *src, size_t len);
// Fill a byte range. Provided by tkey-libs.
void *memset(void *dest, int value, size_t len);
// Copy bytes between ranges that may overlap.
void *memmove(void *dest, const void *src, size_t len);

#endif
