// Falcon-512 signing and verification smoke test on a freestanding RV32 CPU.
#include "falcon.h"
#include <stdint.h>

#define LOGN 9

static uint8_t scratch[FALCON_TMPSIZE_SIGNDYN(LOGN)] __attribute__((aligned(16)));
static uint8_t secret[FALCON_PRIVKEY_SIZE(LOGN)];
static uint8_t public[FALCON_PUBKEY_SIZE(LOGN)];
static uint8_t signature[FALCON_SIG_PADDED_SIZE(LOGN)];

// Run the device's key generation and staged-message signing API on RV32.
static int test_signature(uint8_t seed_id, size_t message_length) {
    const uint8_t key_seed[32] = {seed_id};
    const uint8_t signing_seed[48] = {seed_id, 1};
    shake256_context rng;
    shake256_context hash;
    uint8_t nonce[40];
    size_t length = sizeof(signature);

    shake256_init_prng_from_seed(&rng, key_seed, sizeof(key_seed));
    if (falcon_keygen_make(&rng, LOGN, secret, sizeof(secret), public, sizeof(public),
                           scratch, FALCON_TMPSIZE_KEYGEN(LOGN)) != 0) {
        return 1;
    }

    // Stage the message in the same buffer used later as signing scratch.
    for (size_t i = 0; i < message_length; i++) {
        scratch[i] = (uint8_t)i;
    }
    shake256_init_prng_from_seed(&rng, signing_seed, sizeof(signing_seed));
    if (falcon_sign_start(&rng, nonce, &hash) != 0) {
        return 2;
    }
    shake256_inject(&hash, scratch, message_length);
    if (falcon_sign_dyn_finish(&rng, signature, &length, FALCON_SIG_PADDED, secret,
                               sizeof(secret), &hash, nonce, scratch,
                               sizeof(scratch)) != 0 ||
        length != sizeof(signature)) {
        return 3;
    }

    uint8_t *message = scratch + sizeof(scratch) - message_length;
    for (size_t i = 0; i < message_length; i++) {
        message[i] = (uint8_t)i;
    }
    if (falcon_verify(signature, length, FALCON_SIG_PADDED, public, sizeof(public),
                      message, message_length, scratch,
                      sizeof(scratch) - message_length) != 0) {
        return 4;
    }

    message[message_length - 1] ^= 1;
    if (falcon_verify(signature, length, FALCON_SIG_PADDED, public, sizeof(public),
                      message, message_length, scratch,
                      sizeof(scratch) - message_length) == 0) {
        return 5;
    }
    return 0;
}

// Run signing and tamper checks across three keys and message sizes.
int main(void) {
    const size_t sizes[] = {1, 128, 4096};
    for (size_t i = 0; i < sizeof(sizes) / sizeof(sizes[0]); i++) {
        int result = test_signature((uint8_t)(i + 1), sizes[i]);
        if (result != 0) {
            return result + (int)(10 * i);
        }
    }
    return 0;
}
