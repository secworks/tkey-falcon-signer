// SPDX-FileCopyrightText: 2022 Tillitis AB <tillitis.se>
// SPDX-License-Identifier: BSD-2-Clause

// Padded Falcon-512 TKey device app and signing protocol.

#include "fndsa.h"
#include <monocypher/monocypher-ed25519.h>
#include <monocypher/monocypher.h>
#include <stdbool.h>
#include <string.h>
#include <tkey/assert.h>
#include <tkey/debug.h>
#include <tkey/io.h>
#include <tkey/led.h>
#include <tkey/proto.h>
#include <tkey/tk1_mem.h>
#include <tkey/touch.h>

#include "app_proto.h"
#include "platform.h"

static volatile const uint32_t *const cdi =
    (volatile const uint32_t *)TK1_MMIO_TK1_CDI_FIRST;
static volatile uint32_t *const cpu_mon_ctrl =
    (volatile uint32_t *)TK1_MMIO_TK1_CPU_MON_CTRL;
static volatile uint32_t *const cpu_mon_first =
    (volatile uint32_t *)TK1_MMIO_TK1_CPU_MON_FIRST;
static volatile uint32_t *const cpu_mon_last =
    (volatile uint32_t *)TK1_MMIO_TK1_CPU_MON_LAST;
static volatile const uint32_t *const ver =
    (volatile const uint32_t *)TK1_MMIO_TK1_VERSION;

// Touch timeout in seconds
#define TOUCH_TIMEOUT 30
#define MAX_SIGN_SIZE 4096
#define LOGN FNDSA_LOGN_512
#define SIGNING_SEED_WORDS 12

// The linker reuses the startup-only NTRU code region for signing.
extern uint8_t __keygen_workspace[FNDSA_KEYGEN_TMP_SIZE(LOGN)];
extern uint8_t __signing_workspace[FNDSA_SIGN_TMP_SIZE(LOGN)];
extern uint8_t __message_buffer[MAX_SIGN_SIZE];
extern const uint8_t __boot_start[];

static volatile const uint32_t *const trng_status =
    (volatile const uint32_t *)TK1_MMIO_TRNG_STATUS;
static volatile const uint32_t *const trng_entropy =
    (volatile const uint32_t *)TK1_MMIO_TRNG_ENTROPY;

static volatile uint32_t *const timer_value = (volatile uint32_t *)TK1_MMIO_TIMER_TIMER;
static volatile uint32_t *const timer_prescaler =
    (volatile uint32_t *)TK1_MMIO_TIMER_PRESCALER;
static volatile uint32_t *const timer_control =
    (volatile uint32_t *)TK1_MMIO_TIMER_CTRL;

// Start a millisecond countdown independently of the touch timer.
static void start_measurement(void) {
    *timer_prescaler = *ver >= CASTORVERSION ? 24000 : 18000;
    *timer_value = UINT32_MAX;
    *timer_control = 1u << TK1_MMIO_TIMER_CTRL_START_BIT;
}

// Snapshot while the hardware still exposes the running count.
static uint32_t stop_measurement(void) {
    uint32_t remaining = *timer_value;
    *timer_control = 1u << TK1_MMIO_TIMER_CTRL_STOP_BIT;
    return UINT32_MAX - remaining;
}

// Encode a 32-bit field for the application protocol.
static void store_le32(uint8_t *bytes, uint32_t value) {
    bytes[0] = (uint8_t)value;
    bytes[1] = (uint8_t)(value >> 8);
    bytes[2] = (uint8_t)(value >> 16);
    bytes[3] = (uint8_t)(value >> 24);
}

// Decode a 32-bit field from the application protocol.
static uint32_t load_le32(const uint8_t *bytes) {
    return (uint32_t)bytes[0] | ((uint32_t)bytes[1] << 8) | ((uint32_t)bytes[2] << 16) |
           ((uint32_t)bytes[3] << 24);
}

// Generate a fresh signing seed from the hardware TRNG.
static void seed_signing(uint32_t seed[SIGNING_SEED_WORDS]) {
    for (size_t i = 0; i < SIGNING_SEED_WORDS; i++) {
        while ((*trng_status & (1u << TK1_MMIO_TRNG_STATUS_READY_BIT)) == 0) {
        }
        seed[i] = *trng_entropy;
    }
}

const uint8_t app_name0[4] = "tk1 ";
const uint8_t app_name1[4] = "flcn";
const uint32_t app_version = 0x00000004;

enum state {
    STATE_STARTED,
    STATE_LOADING,
    STATE_SIGNING,
    STATE_FAILED,
};

// Signing key and state for a message staged in the message buffer.
struct context {
    uint8_t secret_key[FNDSA_SIGN_KEY_SIZE(LOGN)];
    uint8_t pubkey[FNDSA_VRFY_KEY_SIZE(LOGN)];
    uint32_t keygen_ms;
    uint32_t signing_ms;
    uint32_t left; // Bytes left to receive
    uint32_t message_size;
    uint16_t msg_idx; // Where we are currently loading a message
};

// Incoming packet from client
struct packet {
    struct frame_header hdr;      // Framing Protocol header
    uint8_t cmd[CMDLEN_MAXBYTES]; // Application level protocol
};

// Clear the staged message and return the transfer counters to zero.
static void wipe_context(struct context *ctx) {
    crypto_wipe(__message_buffer, sizeof(__message_buffer));
    ctx->left = 0;
    ctx->message_size = 0;
    ctx->msg_idx = 0;
}

// started_commands() allows only these commands:
//
// - CMD_GET_NAMEVERSION
// - CMD_GET_FIRMWARE_HASH
// - CMD_GET_TIMINGS
// - CMD_GET_PUBKEY
// - CMD_SET_SIZE
//
// Anything else sent leads to state 'failed'.
//
// Arguments: the current state, the context and the incoming command.
// Returns: The new state.
static enum state started_commands(enum state state, struct context *ctx,
                                   struct packet pkt) {
    uint8_t rsp[CMDLEN_MAXBYTES] = {0}; // Response
    size_t rsp_left = CMDLEN_MAXBYTES;  // How many bytes left in response buf

    debug_puts("started_commands, command: ");
    debug_putinthex(pkt.cmd[0]);
    debug_lf();

    // Smallest possible payload length (cmd) is 1 byte.
    switch (pkt.cmd[0]) {

    case CMD_GET_NAMEVERSION:
        debug_puts("CMD_GET_NAMEVERSION\n");
        if (pkt.hdr.len != 1) {
            // Bad length
            state = STATE_FAILED;
            break;
        }

        memcpy_s(rsp, rsp_left, app_name0, sizeof(app_name0));
        rsp_left -= sizeof(app_name0);

        memcpy_s(&rsp[4], rsp_left, app_name1, sizeof(app_name1));
        rsp_left -= sizeof(app_name1);

        memcpy_s(&rsp[8], rsp_left, &app_version, sizeof(app_version));

        appreply(pkt.hdr, RSP_GET_NAMEVERSION, rsp);

        // state unchanged
        break;

    case CMD_GET_TIMINGS:
        if (pkt.hdr.len != 1) {
            state = STATE_FAILED;
            break;
        }
        store_le32(rsp, ctx->keygen_ms);
        store_le32(rsp + 4, ctx->signing_ms);
        appreply(pkt.hdr, RSP_GET_TIMINGS, rsp);
        break;

    case CMD_GET_FIRMWARE_HASH: {
        uint32_t fw_len = 0;

        debug_puts("APP_CMD_GET_FIRMWARE_HASH\n");
        if (pkt.hdr.len != 32) {
            rsp[0] = STATUS_BAD;
            appreply(pkt.hdr, RSP_GET_FIRMWARE_HASH, rsp);

            state = STATE_FAILED;
            break;
        }

        fw_len = load_le32(&pkt.cmd[1]);

        if (fw_len == 0 || fw_len > 8192) {
            debug_puts("FW size must be > 0 and <= 8192\n");
            rsp[0] = STATUS_BAD;
            appreply(pkt.hdr, RSP_GET_FIRMWARE_HASH, rsp);

            state = STATE_FAILED;
            break;
        }

        rsp[0] = STATUS_OK;
        crypto_sha512(&rsp[1], (void *)TK1_ROM_BASE, fw_len);
        appreply(pkt.hdr, RSP_GET_FIRMWARE_HASH, rsp);

        // state unchanged
        break;
    }

    case CMD_GET_PUBKEY: {
        int pk_offset = 0;
        int pk_remaining = FNDSA_VRFY_KEY_SIZE(LOGN);

        debug_puts("CMD_GET_PUBKEY\n");
        if (pkt.hdr.len != 1) {
            // Bad length
            state = STATE_FAILED;
            break;
        }

        while (pk_remaining > 0) {
            int nbytes =
                pk_remaining > CMDLEN_MAXBYTES - 1 ? CMDLEN_MAXBYTES - 1 : pk_remaining;
            memset(rsp, 0, sizeof(rsp));
            memcpy_s(rsp, CMDLEN_MAXBYTES, ctx->pubkey + pk_offset, nbytes);
            appreply(pkt.hdr, RSP_GET_PUBKEY, rsp);
            pk_offset += nbytes;
            pk_remaining -= nbytes;
        }
        // state unchanged
        break;
    }

    case CMD_SET_SIZE: {
        uint32_t local_message_size = 0;

        debug_puts("CMD_SET_SIZE\n");
        // Bad length
        if (pkt.hdr.len != 32) {
            rsp[0] = STATUS_BAD;
            appreply(pkt.hdr, RSP_SET_SIZE, rsp);

            state = STATE_FAILED;
            break;
        }

        // cmd[1..4] contains the size.
        local_message_size = load_le32(&pkt.cmd[1]);

        if (local_message_size == 0 || local_message_size > MAX_SIGN_SIZE) {
            rsp[0] = STATUS_BAD;
            appreply(pkt.hdr, RSP_SET_SIZE, rsp);

            state = STATE_FAILED;
            break;
        }

        // Set the real message size used later and reset
        // where we load the data
        ctx->message_size = local_message_size;
        ctx->left = ctx->message_size;
        ctx->msg_idx = 0;

        rsp[0] = STATUS_OK;
        appreply(pkt.hdr, RSP_SET_SIZE, rsp);

        state = STATE_LOADING;
        break;
    }

    default:
        debug_puts("Got unknown initial command: 0x");
        debug_puthex(pkt.cmd[0]);
        debug_lf();

        state = STATE_FAILED;
        break;
    }

    return state;
}

// loading_commands() allows only these commands:
//
// - CMD_LOAD_DATA
//
// Anything else sent leads to state 'failed'.
//
// Arguments: the current state, the context and the incoming command.
// Returns: The new state.
static enum state loading_commands(enum state state, struct context *ctx,
                                   struct packet pkt) {
    uint8_t rsp[CMDLEN_MAXBYTES] = {0}; // Response
    int nbytes = 0;                     // Bytes to write to memory

    switch (pkt.cmd[0]) {
    case CMD_LOAD_DATA: {
        debug_puts("CMD_LOAD_DATA\n");

        // Bad length
        if (pkt.hdr.len != CMDLEN_MAXBYTES) {
            rsp[0] = STATUS_BAD;
            appreply(pkt.hdr, RSP_LOAD_DATA, rsp);

            state = STATE_FAILED;
            break;
        }

        if (ctx->left > CMDLEN_MAXBYTES - 1) {
            nbytes = CMDLEN_MAXBYTES - 1;
        } else {
            nbytes = ctx->left;
        }

        memcpy_s(&__message_buffer[ctx->msg_idx], MAX_SIGN_SIZE - ctx->msg_idx,
                 pkt.cmd + 1, nbytes);

        ctx->msg_idx += nbytes;
        ctx->left -= nbytes;

        rsp[0] = STATUS_OK;
        appreply(pkt.hdr, RSP_LOAD_DATA, rsp);

        if (ctx->left == 0) {

            state = STATE_SIGNING;
            break;
        }

        // state unchanged
        break;
    }

    default:
        debug_puts("Got unknown loading command: 0x");
        debug_puthex(pkt.cmd[0]);
        debug_lf();

        state = STATE_FAILED;
        break;
    }

    return state;
}

// signing_commands() allows only these commands:
//
// - CMD_GET_SIG
//
// Anything else sent leads to state 'failed'.
//
// Arguments: the current state, the context, the incoming command
// packet.
//
// Returns: The new state.
static enum state signing_commands(enum state state, struct context *ctx,
                                   struct packet pkt) {
    uint8_t rsp[CMDLEN_MAXBYTES] = {0}; // Response
    uint8_t signature[FNDSA_SIGNATURE_SIZE(LOGN)] = {0};

    switch (pkt.cmd[0]) {
    case CMD_GET_SIG:
        debug_puts("CMD_GET_SIG\n");
        if (pkt.hdr.len != 1) {
            // Bad length
            state = STATE_FAILED;
            break;
        }

        if (!touch_wait(LED_GREEN, TOUCH_TIMEOUT)) {
            rsp[0] = STATUS_BAD;
            appreply(pkt.hdr, RSP_GET_SIG, rsp);
            wipe_context(ctx);
            return STATE_STARTED;
        }

        uint32_t seed[SIGNING_SEED_WORDS];
        seed_signing(seed);
        start_measurement();
        size_t siglen = fndsa_sign_falcon512_seeded_temp(
            ctx->secret_key, sizeof(ctx->secret_key),
            __message_buffer, ctx->message_size, seed, sizeof(seed), signature,
            sizeof(signature), __signing_workspace, sizeof(__signing_workspace));
        uint32_t elapsed = stop_measurement();
        crypto_wipe(seed, sizeof(seed));
        crypto_wipe(__signing_workspace, sizeof(__signing_workspace));
        if (siglen != sizeof(signature)) {
            rsp[0] = STATUS_BAD;
            appreply(pkt.hdr, RSP_GET_SIG, rsp);
            crypto_wipe(signature, sizeof(signature));
            wipe_context(ctx);
            return STATE_STARTED;
        }
        ctx->signing_ms = elapsed;
        debug_puts("Sending signature!\n");
        {
            int sig_offset = 0;
            int sig_remaining = (int)siglen;

            while (sig_remaining > 0) {
                int nbytes = sig_remaining > CMDLEN_MAXBYTES - 2 ? CMDLEN_MAXBYTES - 2
                                                                 : sig_remaining;
                memset(rsp, 0, sizeof(rsp));
                rsp[0] = STATUS_OK;
                memcpy_s(rsp + 1, CMDLEN_MAXBYTES - 1, signature + sig_offset, nbytes);
                appreply(pkt.hdr, RSP_GET_SIG, rsp);
                sig_offset += nbytes;
                sig_remaining -= nbytes;
            }
        }

        // Forget signature and most of context
        crypto_wipe(signature, sizeof(signature));
        wipe_context(ctx);

        state = STATE_STARTED;
        break;

    default:
        debug_puts("Got unknown signing command: 0x");
        debug_puthex(pkt.cmd[0]);
        debug_lf();

        state = STATE_FAILED;
        break;
    }

    return state;
}

// Start the device app and dispatch TKey framing commands.
int main(void) {
    static struct context ctx;
    enum state state = STATE_STARTED;
    struct packet pkt = {0};

    led_set(LED_RED | LED_GREEN);

#ifdef TKEY_DEBUG
    config_endpoints(IO_CDC | IO_DEBUG);
#endif

    // The measured app's CDI determines its Falcon key pair.
    uint32_t seed[8];
    for (size_t i = 0; i < sizeof(seed) / sizeof(seed[0]); i++) {
        seed[i] = cdi[i];
    }
    start_measurement();
    int key_generated = fndsa_keygen_seeded_temp(
        LOGN, seed, sizeof(seed), ctx.secret_key, ctx.pubkey,
        __keygen_workspace, sizeof(__keygen_workspace));
    if (key_generated) {
        uint16_t coefficients[1u << LOGN];
        key_generated = fndsa_export_falcon512_public_key(
            ctx.pubkey, sizeof(ctx.pubkey), ctx.pubkey, sizeof(ctx.pubkey),
            coefficients, sizeof(coefficients) / sizeof(coefficients[0]));
    }
    ctx.keygen_ms = stop_measurement();
    crypto_wipe(seed, sizeof(seed));
    crypto_wipe(__keygen_workspace, sizeof(__keygen_workspace));
    if (!key_generated) {
        state = STATE_FAILED;
    }

    // Key generation has returned. Its code is now data-only scratch.
    *cpu_mon_first = (uintptr_t)__boot_start;
    *cpu_mon_last = TK1_RAM_BASE + TK1_RAM_SIZE;
    *cpu_mon_ctrl = 1;
    led_set(key_generated ? LED_BLUE : LED_RED);

    for (;;) {
        debug_puts("parser state: ");
        debug_putinthex(state);
        debug_lf();

        if (read_command(&pkt.hdr, pkt.cmd) != 0) {
            debug_puts("read_command returned != 0!\n");
            state = STATE_FAILED;
        }

        if (state != STATE_FAILED && pkt.cmd[0] == CMD_FW_PROBE &&
            pkt.hdr.endpoint == DST_FW) {
            continue;
        }
        switch (state) {
        case STATE_STARTED:
            state = started_commands(state, &ctx, pkt);
            break;

        case STATE_LOADING:
            state = loading_commands(state, &ctx, pkt);
            break;

        case STATE_SIGNING:
            state = signing_commands(state, &ctx, pkt);
            break;

        case STATE_FAILED:
            // fallthrough

        default:
            debug_puts("parser state 0x");
            debug_puthex(state);
            debug_lf();
            wipe_context(&ctx);
            crypto_wipe(&ctx, sizeof(ctx));
            assert(1 == 2);
            break; // Not reached
        }
    }
}
