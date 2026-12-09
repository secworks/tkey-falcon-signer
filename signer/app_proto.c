// SPDX-FileCopyrightText: 2022 Tillitis AB <tillitis.se>
// SPDX-License-Identifier: BSD-2-Clause

// Encodes application replies for UART and USB CDC.
#include <string.h>
#include <tkey/debug.h>
#include <tkey/tk1_mem.h>

#include "app_proto.h"
#include "platform.h"

// clang-format off
static volatile uint32_t *ver		= (volatile uint32_t *) TK1_MMIO_TK1_VERSION;
// clang-format on

// Send reply frame with response status Not OK (NOK==1), shortest length
void appreply_nok(struct frame_header hdr) {
    uint8_t buf[2];
    enum ioend dst = IO_CDC;

    buf[0] = genhdr(hdr.id, hdr.endpoint, 0x1, LEN_1);
    buf[1] = 0; // Not used, but smallest payload is 1 byte

    if (*ver < CASTORVERSION) {
        dst = IO_UART;
    }

    write(dst, buf, 2);
}

// Send app reply with frame header, response code, and LEN_X-1 bytes from buf
void appreply(struct frame_header hdr, enum appcmd rspcode, const uint8_t *buf) {
    size_t nbytes = 0; // Number of bytes in a reply frame
                       // (including rspcode).
    enum cmdlen len = LEN_1;
    uint8_t frame[1 + 128];  // Frame header + longest response
    enum ioend dst = IO_CDC; // I/O destination.

    switch (rspcode) {
    case RSP_GET_PUBKEY:
        len = LEN_128;
        nbytes = 128;
        break;

    case RSP_SET_SIZE:
        len = LEN_4;
        nbytes = 4;
        break;

    case RSP_LOAD_DATA:
        len = LEN_4;
        nbytes = 4;
        break;

    case RSP_GET_SIG:
        len = LEN_128;
        nbytes = 128;
        break;

    case RSP_GET_TIMINGS:
    case RSP_GET_NAMEVERSION:
        len = LEN_32;
        nbytes = 32;
        break;

    case RSP_GET_FIRMWARE_HASH:
        len = LEN_128;
        nbytes = 128;
        break;

    default:
        debug_puts("appreply(): Unknown response code: ");
        debug_puthex(rspcode);
        debug_puts("\n");

        return;
    }

    // Frame Protocol Header
    frame[0] = genhdr(hdr.id, hdr.endpoint, 0x0, len);
    // App protocol header
    frame[1] = rspcode;

    // Copy payload after app protocol header
    memcpy(&frame[2], buf, nbytes - 1);

    if (*ver < CASTORVERSION) {
        dst = IO_UART;
    }

    write(dst, frame, 1 + nbytes);
}

// read_command takes a frame header and a command to fill in after
// parsing. It returns 0 on success.
int read_command(struct frame_header *hdr, uint8_t *cmd) {
    uint8_t in = 0;
    uint8_t available = 0;
    enum ioend endpoint = IO_NONE;

    memset(hdr, 0, sizeof(struct frame_header));
    memset(cmd, 0, CMDLEN_MAXBYTES);

    if (*ver >= CASTORVERSION) {
        if (readselect(IO_CDC, &endpoint, &available) < 0) {
            debug_puts("readselect error");
            return -1;
        }

        if (read(IO_CDC, &in, 1, 1) < 0) {
            return -1;
        }
    } else {
        if (uart_read(&in, 1, 1) < 0) {
            return -1;
        }
    }

    if (parseframe(in, hdr) == -1) {
        debug_puts("Couldn't parse header\n");
        return -1;
    }

    if (*ver >= CASTORVERSION) {
        for (uint8_t n = 0; n < hdr->len;) {
            if (readselect(IO_CDC, &endpoint, &available) < 0) {
                debug_puts("readselect error");
                return -1;
            }

            // Read as much as is available of what we expect from
            // the frame.
            uint8_t remaining = hdr->len - n;
            available = available > remaining ? remaining : available;

            debug_puts("reading ");
            debug_putinthex(available);
            debug_lf();

            int nbytes = read(IO_CDC, &cmd[n], CMDLEN_MAXBYTES - n, available);
            if (nbytes < 0) {
                debug_puts("read: buffer overrun\n");

                return -1;
            }

            n += nbytes;
        }
    } else {
        if (uart_read(cmd, CMDLEN_MAXBYTES, hdr->len) < 0) {
            return -1;
        }
    }

    // Well-behaved apps are supposed to check for a client
    // attempting to probe for firmware. In that case destination
    // is firmware and we just reply NOK, discarding all bytes
    // already read.
    if (hdr->endpoint == DST_FW) {
        appreply_nok(*hdr);
        debug_puts("Responded NOK to message meant for fw\n");
        cmd[0] = CMD_FW_PROBE;

        return 0;
    }

    // Is it for us? If not, return error after having discarded
    // all bytes.
    if (hdr->endpoint != DST_SW) {
        debug_puts("Message not meant for app. endpoint was 0x");
        debug_puthex(hdr->endpoint);
        debug_lf();

        return -1;
    }

    return 0;
}
