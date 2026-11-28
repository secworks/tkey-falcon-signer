// Verify a device signature and reject it against a modified message.
#include "falcon.h"

#include <stdint.h>
#include <stdio.h>

#define FALCON_LOGN 9
#define MAX_MESSAGE_SIZE 4096

// Read public key, padded signature, and original message from standard input.
int main(void) {
    uint8_t public_key[FALCON_PUBKEY_SIZE(FALCON_LOGN)];
    uint8_t signature[FALCON_SIG_PADDED_SIZE(FALCON_LOGN)];
    uint8_t message[MAX_MESSAGE_SIZE + 1];
    uint8_t workspace[FALCON_TMPSIZE_VERIFY(FALCON_LOGN)];

    if (fread(public_key, 1, sizeof(public_key), stdin) != sizeof(public_key) ||
        fread(signature, 1, sizeof(signature), stdin) != sizeof(signature)) {
        fputs("Missing Falcon public key or signature\n", stderr);
        return 1;
    }
    size_t length = fread(message, 1, sizeof(message), stdin);
    if (ferror(stdin) || length == 0 || length > MAX_MESSAGE_SIZE) {
        fputs("Invalid message length\n", stderr);
        return 1;
    }
    if (falcon_verify(signature, sizeof(signature), FALCON_SIG_PADDED, public_key,
                      sizeof(public_key), message, length, workspace,
                      sizeof(workspace)) != 0) {
        fputs("Device signature did not verify\n", stderr);
        return 1;
    }

    message[length - 1] ^= 1;
    if (falcon_verify(signature, sizeof(signature), FALCON_SIG_PADDED, public_key,
                      sizeof(public_key), message, length, workspace,
                      sizeof(workspace)) != FALCON_ERR_BADSIG) {
        fputs("Expected signature rejection for modified message\n", stderr);
        return 1;
    }
    puts("Falcon-512: signature verified and modified message rejected");
    return 0;
}
