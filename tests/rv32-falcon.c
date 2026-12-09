// FN-DSA-512 signing and verification tests on a freestanding RV32 CPU.
#include "inner.h"

#define LOGN FNDSA_LOGN_512

static uint8_t scratch[FNDSA_SIGN_TMP_SIZE(LOGN)];
static uint8_t secret_key[FNDSA_SIGN_KEY_SIZE(LOGN)];
static uint8_t public_key[FNDSA_VRFY_KEY_SIZE(LOGN)];
static uint8_t signature[FNDSA_SIGNATURE_SIZE(LOGN)];
static uint8_t message[4096];

// Check the first upstream FN-DSA-512 known-answer vector.
static int test_known_answer(void) {
    const uint8_t seed[5] = {LOGN};
    const uint8_t expected[] = {
        0x5d, 0xe8, 0xcd, 0xc6, 0x9a, 0x20, 0x6f, 0x48,
        0x0d, 0x8c, 0x06, 0x3d, 0xdf, 0x59, 0x59, 0x36,
        0xc8, 0x98, 0x17, 0x16, 0x14, 0xd2, 0xe7, 0x14,
        0xdb, 0x53, 0x28, 0x0d, 0xac, 0xaa, 0xb7, 0x58,
    };
    uint8_t key_seed[32];
    uint8_t signing_seed[40];
    shake_context shake;
    shake_init(&shake, 256);
    shake_inject(&shake, seed, sizeof(seed));
    shake_flip(&shake);
    shake_extract(&shake, key_seed, sizeof(key_seed));
    shake_extract(&shake, signing_seed, sizeof(signing_seed));

    if (!fndsa_keygen_seeded_temp(LOGN, key_seed, sizeof(key_seed), secret_key,
                                 public_key, scratch, sizeof(scratch))) {
        return 1;
    }
    if (fndsa_sign_seeded_temp(secret_key, sizeof(secret_key), "domain", 6,
                              FNDSA_HASH_ID_RAW, "message", 7, signing_seed,
                              sizeof(signing_seed), signature, sizeof(signature),
                              scratch, sizeof(scratch)) != sizeof(signature)) {
        return 2;
    }

    sha3_context hash;
    uint8_t digest[sizeof(expected)];
    sha3_init(&hash, 256);
    sha3_update(&hash, secret_key, sizeof(secret_key));
    sha3_update(&hash, public_key, sizeof(public_key));
    sha3_update(&hash, signature, sizeof(signature));
    sha3_close(&hash, digest);
    for (size_t i = 0; i < sizeof(digest); i++) {
        if (digest[i] != expected[i]) {
            return 3;
        }
    }
    return 0;
}

// Exercise the device's raw-message API and reject a tampered message.
static int test_signature(uint8_t seed_id, size_t message_length) {
    const uint8_t key_seed[32] = {seed_id};
    const uint8_t signing_seed[48] = {seed_id, 1};

    if (!fndsa_keygen_seeded_temp(LOGN, key_seed, sizeof(key_seed), secret_key,
                                 public_key, scratch, sizeof(scratch))) {
        return 1;
    }

    for (size_t i = 0; i < message_length; i++) {
        message[i] = (uint8_t)i;
    }
    if (fndsa_sign_seeded_temp(secret_key, sizeof(secret_key), NULL, 0,
                              FNDSA_HASH_ID_RAW, message, message_length,
                              signing_seed, sizeof(signing_seed), signature,
                              sizeof(signature), scratch, sizeof(scratch)) !=
        sizeof(signature)) {
        return 2;
    }
    if (!fndsa_verify_temp(signature, sizeof(signature), public_key, sizeof(public_key),
                           NULL, 0, FNDSA_HASH_ID_RAW, message, message_length,
                           scratch, sizeof(scratch))) {
        return 3;
    }

    message[message_length - 1] ^= 1;
    if (fndsa_verify_temp(signature, sizeof(signature), public_key, sizeof(public_key),
                          NULL, 0, FNDSA_HASH_ID_RAW, message, message_length,
                          scratch, sizeof(scratch))) {
        return 4;
    }
    return 0;
}

// Run the upstream vector and three signing cases through the RV32 code.
int main(void) {
    int result = test_known_answer();
    if (result != 0) {
        return result;
    }

    // A degree beyond the compiled FFT table must fail without using scratch.
    const uint8_t seed[32] = {0};
    static uint8_t large_scratch[FNDSA_KEYGEN_TMP_SIZE(FNDSA_LOGN_1024)];
    if (fndsa_keygen_seeded_temp(FNDSA_LOGN_1024, seed, sizeof(seed),
                                NULL, NULL, large_scratch, sizeof(large_scratch))) {
        return 4;
    }

    const size_t sizes[] = {1, 128, sizeof(message)};
    for (size_t i = 0; i < sizeof(sizes) / sizeof(sizes[0]); i++) {
        result = test_signature((uint8_t)(i + 1), sizes[i]);
        if (result != 0) {
            return result + (int)(10 * (i + 1));
        }
    }
    return 0;
}
