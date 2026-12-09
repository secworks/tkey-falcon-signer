// Verify a TKey signature independently with liboqs and reject a changed message.
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include <oqs/common.h>
#include <oqs/sig.h>

#define PUBLIC_KEY_SIZE 897
#define SIGNATURE_SIZE 666
#define MAX_MESSAGE_SIZE 4096

// Read raw Falcon public key, signature and message from standard input.
static int check_signature(const OQS_SIG *verifier) {
    uint8_t public_key[PUBLIC_KEY_SIZE];
    uint8_t signature[SIGNATURE_SIZE];
    uint8_t message[MAX_MESSAGE_SIZE + 1];

    if (verifier->length_public_key != sizeof(public_key) ||
        verifier->length_signature != sizeof(signature)) {
        fputs("Unexpected Falcon-padded-512 key or signature size\n", stderr);
        return EXIT_FAILURE;
    }
    if (fread(public_key, 1, sizeof(public_key), stdin) != sizeof(public_key) ||
        fread(signature, 1, sizeof(signature), stdin) != sizeof(signature)) {
        fputs("Missing Falcon-512 public key or signature\n", stderr);
        return EXIT_FAILURE;
    }
    size_t length = fread(message, 1, sizeof(message), stdin);
    if (ferror(stdin) || length == 0 || length > MAX_MESSAGE_SIZE) {
        fputs("Invalid message length\n", stderr);
        return EXIT_FAILURE;
    }
    if (OQS_SIG_verify(verifier, message, length, signature, sizeof(signature),
                       public_key) != OQS_SUCCESS) {
        fputs("Device signature did not verify\n", stderr);
        return EXIT_FAILURE;
    }

    message[length - 1] ^= 1;
    if (OQS_SIG_verify(verifier, message, length, signature, sizeof(signature),
                       public_key) == OQS_SUCCESS) {
        fputs("Expected signature rejection for modified message\n", stderr);
        return EXIT_FAILURE;
    }
    puts("Falcon-padded-512: liboqs verified the signature and rejected the modified message");
    return EXIT_SUCCESS;
}

// Select the padded Falcon-512 implementation.
int main(void) {
    OQS_init();
    OQS_SIG *verifier = OQS_SIG_new(OQS_SIG_alg_falcon_padded_512);
    if (verifier == NULL) {
        fputs("liboqs was built without Falcon-padded-512\n", stderr);
        OQS_destroy();
        return EXIT_FAILURE;
    }

    const int result = check_signature(verifier);
    OQS_SIG_free(verifier);
    OQS_destroy();
    return result;
}
