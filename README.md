# Tkey Falcon Signer

The repo contains a Tillitis TKey device app that signs with
Falcon-512 from
[fixed-point-c](https://github.com/fixed-point-fndsa/fixed-point-c) by
Daniel De Almeida Braga.  The app derives its key pair from the TKey's
CDI at startup. Each signing operation requires a touch within 30
seconds and seeds SHAKE256 with fresh randomness from the device's
TRNG. The app signs messages of 1–4,096 bytes using the Falcon format
`FALCON_SIG_PADDED`.

The project takes its message limit and commands from
[tkey-device-signer](https://github.com/tillitis/tkey-device-signer), its device
app structure and multipart responses from
[tkey-pq-device-signer at 4c769aa](https://github.com/tillitis/tkey-pq-device-signer/tree/4c769aa51657ff824397f289c347ae5eebfb646f),
and its Falcon implementation from
[fixed-point-c at ad1e5bf](https://github.com/fixed-point-fndsa/fixed-point-c/tree/ad1e5bf7714d53230ad457364db8a46a1b459c94).

Falcon-512 is classified in **NIST post-quantum security category 1**,
which uses AES-128 key search as its reference. [NIST NCCoE comparison of post-quantum signature schemes](https://csrc.nist.gov/csrc/media/Presentations/2024/panel-nccoe-interoperability-and-performance/images-media/panel-nccoe-interoperability-and-performance-pqc2024.pdf)

The app uses the 64.64 fixed-point code with Clang's 128-bit integer type.
The compact FFT table reconstructs the original Falcon-512 root constants
exactly. Key generation uses NTRUGEN with separate space for the polynomial
`G`. After startup, the app reuses the RAM that held the NTRUGEN code for
messages and signing workspace. The Execution Monitor blocks instruction
fetches from that region once key generation finishes. The linker checks the
memory limit and reserves at least 8 KiB for the stack.

## Status

The Falcon-512 port runs on a physical TKey. The hardware test
verified a signature generated after touch and confirmed that changing
the message invalidated the signature. The port uses research
prototype code and should be considered experimental.

## Physical TKey results

The hardware test on November 28, 2026 used Falcon-512.

| Measurement | Value |
| --- | --- |
| Public key | 897 bytes |
| Signature (`FALCON_SIG_PADDED`) | 666 bytes |
| Key generation at app startup | 30,827 ms (about 30.8 s) |
| Signing on the TKey | 14,179 ms (about 14.2 s) |

The timings come from a single device measurement. Signing time includes
message hashing and Falcon computation after the touch.

## Usage

### Load the app onto a physical TKey

Connect the TKey in loader mode. The target detects a single connected TKey.
If multiple TKeys are connected, select the port explicitly with `PORT`:

```sh
make load-tkey
```

```sh
make load-tkey PORT=/dev/cu.usbmodem2101
```

### Sign messages on a physical TKey

Run the `sign` target from a terminal with access to the TKey serial port.
Pass one or more filenames to sign:

```sh
make sign message.txt another.txt
```

To sign text piped from a command such as `echo`, run:

```sh
echo "abc" | make sign
```

Piped input is saved with its signature in `stdin.sig`. `echo` adds a trailing
newline, which is part of the signed message. Use `printf %s abc | make sign`
to sign exactly the three bytes `abc`. A single connected TKey is detected
automatically; if multiple TKeys are connected, select one with
`PORT=/dev/cu.usbmodem...`.

By default, the public key and signatures are written as raw binary. To save
both as lowercase hexadecimal text with a trailing newline, pass format flags:

```sh
echo "abc" | make sign SIGN_FLAGS="-public-key-format hex -signature-format hex"
```

The formats can be selected independently. Set
`SIGN_FLAGS="-public-key-format hex"` or
`SIGN_FLAGS="-signature-format hex"` to select only one. Hexadecimal public
keys and signatures are text encodings; decode them before using tools that
expect raw Falcon data.

To sign files, pass their names:

```sh
make sign message.txt another.txt
```

Pass one or more files, each containing 1–4,096 bytes. The client signs
the file bytes in order using the same TKey session and key pair. Touch
the TKey each time the LED flashes green. The client writes a Falcon-512
signature next to each input file, with `.sig` appended to its name, and
saves the public key in `falcon-public.key`. Both are raw binary by default;
use the format flags above for hexadecimal text. Use `-public-key PATH` to
choose a different key file. Existing signatures are protected from overwrite.
An existing public key file must match the TKey key in the selected format.

Messages piped through standard input are also limited to 1–4,096 bytes.
The client loads the device app if the TKey is in loader mode. It can also
reuse the compatible app already running on the TKey.

To load the device app from your own client, use
`tkeyclient.LoadAppFromFile` with the TKey in loader mode.

## Build

### Physical TKey

The build requires Clang with RV32 support for `_BitInt(128)`, LLD, LLVM
objcopy, and a built copy of [tkey-libs](https://github.com/tillitis/tkey-libs)
with CDC support. Use the same LLVM version for the library and the app.

```sh
make -C /path/to/tkey-libs
make build-tkey LIBDIR=/path/to/tkey-libs
```

Plain `make` looks for `tkey-libs` at `../tkey-libs`. If your SDK lives
elsewhere, create a local `config.mk` in the repository root so that
`make clean && make` uses it:

```makefile
LIBDIR = /path/to/tkey-libs
```

`build-tkey` is the default target and produces `build/tkey-falcon-signer.bin`. The measured app image is
**87,344 bytes (about 85.3 KiB)**. Check the size after rebuilding with
`wc -c build/tkey-falcon-signer.bin`. Falcon keys depend on the app image because
the TKey uses the image measurement to derive the CDI.

### Host client

Build the signing client with Go 1.23 or later and a local `tkeyclient`
checkout:

```sh
make hardware-client TKEYCLIENT_DIR=/path/to/tkeyclient
```

The `sign` and `load-tkey` targets build the app and client if needed. The
`load-tkey` target then loads the app onto the detected TKey. Use
`PORT=/dev/...` to select a port explicitly.

## Hardware self-test

Run the test from a terminal with read and write access to the serial port.
It reuses a running Falcon app of the expected identity. The test reads the
app identity and public key, then sends a message across multiple frames. The
LED is yellow during key generation and blue when the app is ready. Touch the
TKey when the LED flashes green. The test prints both timings and displays the
public key and signature in hex. The host verifies the signature and checks
that verification fails after changing the message.

```sh
make test-hardware TKEYCLIENT_DIR=/path/to/tkeyclient
```

If multiple TKeys are connected, select one with `PORT=/dev/cu.usbmodem...`.

This target builds the host verifier and client if needed. The first Go build
may download client dependencies.

### QEMU

The project supports running the Falcon-512 cryptographic tests in
`qemu-system-riscv32` on the generic `virt` board with hardware division
disabled. The test ELF uses its own startup code. The physical TKey app
uses `tkey-libs` startup code and the TKey serial protocol.

```sh
make build-qemu LIBDIR=/path/to/tkey-libs
make run-qemu LIBDIR=/path/to/tkey-libs
```

`build-qemu` produces `build/rv32-test.elf`. `run-qemu` builds it if needed
and starts QEMU. `make test-rv32` is an alias for `make run-qemu`. The test
generates three keys, signs messages of 1, 128, and 4,096 bytes, and checks
that the original messages pass verification and the modified messages fail.
A successful run exits with status 0. Use the hardware test to exercise
the TKey's touch sensor, TRNG, and serial protocol.

## Protocol

The app uses the TKey Framing Protocol and the same command codes as the
Tillitis signers. Firmware probes receive a NOK response. The app name
consists of `tk1 ` and `flcn`, followed by the app version as a
32-bit little-endian integer.

| Command | Code | Frame size | Response |
| --- | --- | --- | --- |
| Get public key | `0x01` | 1 byte | `0x02`, 897 bytes across eight 128-byte frames |
| Set message size | `0x03` | 32 bytes | `0x04`, status in a 4-byte frame |
| Load message chunk | `0x05` | 128 bytes | `0x06`, status in a 4-byte frame |
| Sign | `0x07` | 1 byte | `0x08`, six 128-byte frames on success |
| Get name and version | `0x09` | 1 byte | `0x0a`, name and version in a 32-byte frame |
| Get firmware hash | `0x0b` | 32 bytes | `0x0c`, status followed by SHA-512 in a 128-byte frame |
| Get timings | `0x0d` | 1 byte | `0x0e`, two 32-bit little-endian timings in a 32-byte frame |

Frame sizes in the table count the command byte and payload. The TKey frame
header precedes them. Size fields are 32-bit little-endian values immediately
after the command byte. Send the message in chunks of up to 127 bytes and
zero-pad the final frame. Status `0` means OK and `1` means error.

The first timing value is the key generation duration. The second is the
duration of the most recent successful signing operation, or zero before the
first signature. The TKey measures both values in milliseconds. Signing time
includes message hashing and Falcon computation. Waiting for touch, reading
from the TRNG, and serial transfers occur outside the measurement.

The client uses `DestApp` with `NewFrameBuf`, `Write`, and `ReadFrame`.
Every frame in a multipart response uses the request ID. `ReadFrame`
returns the frame header at byte 0 and the response code at byte 1.
[tkeyclient](https://github.com/tillitis/tkeyclient)

- Public key data starts at byte 2. Read eight frames, combine up to 127 bytes
  per frame, and truncate the result to exactly 897 bytes.
- Byte 2 of a signature response is the status. On success, signature data
  starts at byte 3. Read six frames, combine up to 126 bytes per frame, and
  truncate the result to exactly 666 bytes. On error, the app sends a single
  frame. Signing may take additional time after the touch.
- Verify the original message bytes with Falcon-512 and `FALCON_SIG_PADDED`.
