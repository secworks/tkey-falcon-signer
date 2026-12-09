// Device benchmark for seven 128-byte signatures using a dedicated test key.
#include "app_proto.h"
#include "platform.h"

#include <stdint.h>
#include <string.h>
#include <tkey/debug.h>
#include <tkey/led.h>
#include <tkey/tk1_mem.h>

#include "fndsa.h"
#define LOGN FNDSA_LOGN_512
#define PRIVATE_KEY_SIZE FNDSA_SIGN_KEY_SIZE(LOGN)
#define PUBLIC_KEY_SIZE FNDSA_VRFY_KEY_SIZE(LOGN)
#define SIGNATURE_SIZE FNDSA_SIGNATURE_SIZE(LOGN)
#define KEYGEN_SIZE FNDSA_KEYGEN_TMP_SIZE(LOGN)
#define SIGNING_SIZE FNDSA_SIGN_TMP_SIZE(LOGN)
static const uint8_t app_name[] = "tk1 nbnc";

enum {
    TRIALS = 7,
    MESSAGE_SIZE = 128,
    RESPONSE_PREFIX_SIZE = 3,
};

static uint8_t private_key[PRIVATE_KEY_SIZE];
static uint8_t message[MESSAGE_SIZE];
extern uint8_t __keygen_workspace[KEYGEN_SIZE];
extern uint8_t __signing_workspace[SIGNING_SIZE];
extern const uint8_t __boot_start[];

static volatile const uint32_t *const version = (volatile const uint32_t *)TK1_MMIO_TK1_VERSION;
static volatile uint32_t *const timer = (volatile uint32_t *)TK1_MMIO_TIMER_TIMER;
static volatile uint32_t *const prescaler = (volatile uint32_t *)TK1_MMIO_TIMER_PRESCALER;
static volatile uint32_t *const timer_ctrl = (volatile uint32_t *)TK1_MMIO_TIMER_CTRL;
static volatile uint32_t *const monitor_first = (volatile uint32_t *)TK1_MMIO_TK1_CPU_MON_FIRST;
static volatile uint32_t *const monitor_last = (volatile uint32_t *)TK1_MMIO_TK1_CPU_MON_LAST;
static volatile uint32_t *const monitor_ctrl = (volatile uint32_t *)TK1_MMIO_TK1_CPU_MON_CTRL;

// Generate a fixed, benchmark-only key and release the startup RAM.
static int init_key(void) {
    const uint8_t seed[32] = {1};
    uint8_t public_key[PUBLIC_KEY_SIZE];
    int ok = fndsa_keygen_seeded_temp(LOGN, seed, sizeof(seed), private_key,
                                     public_key, __keygen_workspace,
                                     sizeof(__keygen_workspace));
    *monitor_first = (uintptr_t)__boot_start;
    *monitor_last = TK1_RAM_BASE + TK1_RAM_SIZE;
    *monitor_ctrl = 1;
    return ok;
}

// Sign the fixed message once with this trial's reproducible seed.
static int sign_trial(const uint8_t seed[48]) {
    uint8_t sig[SIGNATURE_SIZE];
    return fndsa_sign_seeded_temp(private_key, sizeof(private_key), NULL, 0,
                                  FNDSA_HASH_ID_RAW, message, sizeof(message), seed, 48,
                                  sig, sizeof(sig), __signing_workspace,
                                  sizeof(__signing_workspace)) == sizeof(sig);
}

// Encode each sample as milliseconds, little-endian, after a three-byte header.
static void measure_signatures(uint8_t reply[31]) {
    *prescaler = *version >= CASTORVERSION ? 24000 : 18000;
    for (uint8_t i = 0; i < TRIALS; i++) {
        const uint8_t seed[48] = {i, 1};
        *timer = UINT32_MAX;
        *timer_ctrl = 1u << TK1_MMIO_TIMER_CTRL_START_BIT;
        int ok = sign_trial(seed);
        uint32_t elapsed = UINT32_MAX - *timer;
        *timer_ctrl = 1u << TK1_MMIO_TIMER_CTRL_STOP_BIT;
        if (!ok) {
            reply[0] = STATUS_BAD;
            return;
        }

        size_t offset = RESPONSE_PREFIX_SIZE + (size_t)i * 4;
        for (size_t byte = 0; byte < 4; byte++) {
            reply[offset + byte] = (uint8_t)(elapsed >> (8 * byte));
        }
    }
    reply[1] = TRIALS;
    reply[2] = MESSAGE_SIZE;
}

// Initialize the test key and serve benchmark requests over TKey framing.
int main(void) {
#ifdef TKEY_DEBUG
    config_endpoints(IO_CDC | IO_DEBUG);
#endif

    led_set(LED_RED | LED_GREEN);
    int key_ready = init_key();
    for (size_t i = 0; i < sizeof(message); i++) {
        message[i] = (uint8_t)i;
    }
    led_set(key_ready ? LED_BLUE : LED_RED);

    for (;;) {
        struct frame_header hdr;
        uint8_t cmd[CMDLEN_MAXBYTES];
        uint8_t reply[31] = {0};
        if (read_command(&hdr, cmd) != 0 || cmd[0] == CMD_FW_PROBE) {
            continue;
        }
        if (hdr.len != 1) {
            appreply_nok(hdr);
        } else if (cmd[0] == CMD_GET_NAMEVERSION) {
            memcpy(reply, app_name, sizeof(app_name) - 1);
            reply[8] = 1;
            appreply(hdr, RSP_GET_NAMEVERSION, reply);
        } else if (cmd[0] == CMD_GET_TIMINGS) {
            if (key_ready) {
                measure_signatures(reply);
            } else {
                reply[0] = STATUS_BAD;
            }
            appreply(hdr, RSP_GET_TIMINGS, reply);
        } else {
            appreply_nok(hdr);
        }
    }
}
