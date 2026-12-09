// Verify signatures from the fixed-point Falcon-512 entry point with liboqs.
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include <oqs/common.h>
#include <oqs/sig.h>

#include "fndsa.h"

// Check padded signatures for short and multi-block messages, including
// rejection when a byte in the original message changes.
static int check_signatures(const OQS_SIG *verifier) {
    const uint8_t key_seed[32] = {1};
    uint8_t signing_seed[48] = {2};
    uint8_t secret_key[FNDSA_SIGN_KEY_SIZE(FNDSA_LOGN_512)];
    uint8_t public_key[FNDSA_VRFY_KEY_SIZE(FNDSA_LOGN_512)];
    uint8_t signature[FNDSA_SIGNATURE_SIZE(FNDSA_LOGN_512)];
    uint8_t scratch[FNDSA_SIGN_TMP_SIZE(FNDSA_LOGN_512)];
    uint16_t coefficients[512];
    uint8_t message[4096] = {0, 0x80, 0xff};
    const size_t lengths[] = {0, 1, 128, sizeof(message)};

    if (verifier->length_public_key != sizeof(public_key) ||
        verifier->length_signature != sizeof(signature)) {
        fputs("Unexpected Falcon-padded-512 key or signature size\n", stderr);
        return EXIT_FAILURE;
    }
    if (!fndsa_keygen_seeded_temp(FNDSA_LOGN_512, key_seed, sizeof(key_seed),
                                 secret_key, public_key, scratch,
                                 sizeof(scratch))) {
        fputs("Key generation failed\n", stderr);
        return EXIT_FAILURE;
    }

    if (!fndsa_export_falcon512_public_key(public_key, sizeof(public_key),
                                          public_key, sizeof(public_key),
                                          coefficients, 512)) {
        fputs("Falcon public-key export failed\n", stderr);
        return EXIT_FAILURE;
    }

    for (size_t i = 0; i < sizeof(lengths) / sizeof(lengths[0]); i++) {
        const size_t length = lengths[i];
        signing_seed[1] = (uint8_t)i;
        const size_t signature_len = fndsa_sign_falcon512_seeded_temp(
            secret_key, sizeof(secret_key), length == 0 ? NULL : message,
            length, signing_seed, sizeof(signing_seed), signature,
            sizeof(signature), scratch, sizeof(scratch));
        if (signature_len != sizeof(signature) || signature[0] != 0x39 ||
            OQS_SIG_verify(verifier, message, length, signature, signature_len,
                           public_key) != OQS_SUCCESS) {
            fprintf(stderr, "Falcon-padded-512 verification failed for %zu bytes\n",
                    length);
            return EXIT_FAILURE;
        }

        message[0] ^= 1;
        const size_t changed_length = length == 0 ? 1 : length;
        if (OQS_SIG_verify(verifier, message, changed_length, signature,
                           signature_len, public_key) == OQS_SUCCESS) {
            fprintf(stderr, "Verifier accepted a changed %zu-byte message\n",
                    length);
            return EXIT_FAILURE;
        }
        message[0] ^= 1;
        printf("Falcon-padded-512 verified for %zu bytes; modified message rejected\n",
               length);
    }

    return EXIT_SUCCESS;
}

// Select the legacy padded variant explicitly.
int main(void) {
    OQS_init();
    OQS_SIG *verifier = OQS_SIG_new(OQS_SIG_alg_falcon_padded_512);
    if (verifier == NULL) {
        fputs("liboqs was built without Falcon-padded-512\n", stderr);
        OQS_destroy();
        return EXIT_FAILURE;
    }

    const int result = check_signatures(verifier);
    OQS_SIG_free(verifier);
    OQS_destroy();
    return result;
}
