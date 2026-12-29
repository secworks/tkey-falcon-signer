# Tkey Falcon Signer

The Tillitis TKey device app uses Thomas Pornin's
[fixed-point implementation](https://github.com/pornin/c-fn-dsa-fx32.64/tree/10e9c031bce4705965305bb7e5923f8cd8e286e5)
for key generation and signing. The integration uses Falcon-512 message
hashing and exports standard padded Falcon-512 signatures (666 bytes)
and Falcon-512 public keys (897 bytes).
The app derives its key pair from the TKey's CDI at startup. Each signing
operation requires a touch within 30 seconds and seeds SHAKE256 with fresh
randomness from the device's TRNG. The app accepts raw messages of
1–4,096 bytes.

The message limit and commands come from
[tkey-device-signer](https://github.com/tillitis/tkey-device-signer).
The device app structure and multipart responses come from
[tkey-pq-device-signer at 4c769aa](https://github.com/tillitis/tkey-pq-device-signer/tree/4c769aa51657ff824397f289c347ae5eebfb646f).
The original signing library was Daniel De Almeida Braga's
[fixed-point-c at ad1e5bf](https://github.com/fixed-point-fndsa/fixed-point-c/tree/ad1e5bf7714d53230ad457364db8a46a1b459c94).

Falcon-512 is classified in **NIST post-quantum security category 1**,
which uses AES-128 key search as its reference.
[NIST NCCoE comparison of post-quantum signature schemes](https://csrc.nist.gov/csrc/media/Presentations/2024/panel-nccoe-interoperability-and-performance/images-media/panel-nccoe-interoperability-and-performance-pqc2024.pdf)

The current signing core uses 32.64 fixed-point arithmetic. The RV32
build keeps the FFT roots needed for key generation up to degree 512.
After key generation, the app reuses its startup-only code and tables
for the message buffer and signing workspace. The Execution Monitor
blocks instruction fetches from that region. The linker checks the
memory limit and reserves at least 8 KiB for the stack.

The original v1.0.0 implementation used 64.64 fixed-point arithmetic
with Clang's 128-bit integer type. Its compact FFT table reconstructed
the original Falcon-512 root constants exactly. Key generation used
NTRUGEN with separate space for the polynomial `G`, and the app reused
the RAM that held the NTRUGEN code after startup.

## Status

The Falcon-512 app runs on a physical TKey. In an end-to-end self-test,
liboqs verified a signature generated after touch with the exported
public key and the original message. It rejected the same signature
after one bit of the message was changed.
[liboqs Falcon-padded-512](https://openquantumsafe.org/liboqs/algorithms/sig/falcon)

The app uses research prototype code and should be considered experimental.

## Physical TKey results

Both versions export 897-byte public keys and 666-byte padded Falcon-512
signatures (`FALCON_SIG_PADDED`).

| Measurement | v1.0.0 (2026-11-28) | v1.1.0 (2026-12-09) |
| --- | ---: | ---: |
| Key generation at app startup | 30,827 ms | 18,528 ms |
| Signing on the TKey | 14,179 ms | 6,475 ms |

These are single hardware self-test measurements. Signing time includes
message hashing and Falcon computation after touch.

In a separate physical TKey benchmark of seven signings of a 128-byte
message per implementation, median signing time dropped from
14,071 ms with the earlier library to 6,339 ms with Pornin's core,
a 2.22× speedup. The device measured signing time without waiting for touch.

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
expect raw Falcon-512 data.

To sign files, pass their names:

```sh
make sign message.txt another.txt
```

Pass one or more files, each containing 1–4,096 bytes. The client signs
the file bytes in order using the same TKey session and key pair. Touch
the TKey each time the LED flashes green. The client writes a padded Falcon-512
signature next to each input file, with `.sig` appended to its name, and
saves the public key in `falcon-public.key`. Both are raw binary by default;
use the format flags above for hexadecimal text. Use `-public-key PATH` to
choose a different key file. Existing signatures are protected from overwrite.
An existing public key file must match the TKey key in the selected format.

Messages piped through standard input are also limited to 1–4,096 bytes.
The client loads the device app if the TKey is in loader mode. It can also
reuse the compatible app already running on the TKey.

When loading the app, the client always supplies a USS starting with
`tkey-falcon-signer:v1:falcon-padded-512` followed by a NUL byte (`0x00`).
Use `-uss-file FILE` to append raw user USS bytes, or `-uss-file -` to read
them from stdin. When signing a message from stdin, supply the USS from
a file. The TKey client library hashes the full byte sequence with
BLAKE2s and sends the digest to the firmware.

If an older client loaded the app without the prefix, the running app
continues to use the key it derived at that load. To use the prefix or
change the user USS, unplug and reconnect the TKey, then run the client
to load the app again.

To load the device app from your own client, use
`tkeyclient.LoadAppFromFile` with the TKey in loader mode.

The device app's local `crypto_wipe()` function is adapted from
[Monocypher 4.0.2 by Loup Vaillant](https://github.com/tillitis/tkey-libs/blob/2e64cb328faf461ab16e642a72ec46e35f305bf9/monocypher/monocypher.c#L163-L167).
The upstream file is dual-licensed under BSD-2-Clause or CC0-1.0.
This copy uses [BSD-2-Clause](LICENSE).

## Build

### Physical TKey

The build requires Clang with RV32 support, LLD, LLVM
objcopy, and a built copy of [tkey-libs](https://github.com/tillitis/tkey-libs)
with the legacy CDC I/O API. The device app build was verified against
`tkey-libs` commit `a86ca6b`. Use the same LLVM version for the library
and the app.

From the repository root, clone and build the verified SDK revision:

```sh
git clone https://github.com/tillitis/tkey-libs.git .deps/tkey-libs
git -C .deps/tkey-libs checkout --detach a86ca6b4c9b24eedceb90c90b3a1ccdd9d59e44c
make -C .deps/tkey-libs libcrt0.a libcommon.a
```

Plain `make` looks for `tkey-libs` at `../tkey-libs`. To use the above
checkout, set `LIBDIR = .deps/tkey-libs` in your local `config.mk`. If
LLVM is outside your `PATH`, specify its `clang` as `CC` and its
`llvm-objcopy` as `OBJCOPY`. Use the same `clang` for `CC` and `AS`
when building the SDK. `make clean` preserves `.deps/`.

`build-tkey` is the default target and produces `build/tkey-falcon-signer.bin`.
Check its size with `wc -c build/tkey-falcon-signer.bin`. The app's public
key changes when the app image changes because the TKey uses the image
measurement to derive the CDI.

### Host client

Build the signing client with Go 1.23 or later and a local `tkeyclient`
checkout. `make hardware-client` uses `.deps/tkeyclient` by default.
To use another checkout, pass its path:

```sh
make hardware-client TKEYCLIENT_DIR=/path/to/tkeyclient
```

The `sign` and `load-tkey` targets build the app and client if needed. The
`load-tkey` target then loads the app onto the detected TKey. Use
`PORT=/dev/...` to select a port explicitly.

## Hardware self-test

On a fresh checkout, use Git, CMake, a host C compiler and Go 1.23 or later
to prepare the test dependencies. From the repository root, run:

```sh
make test-deps
```

This one-time network step fetches the pinned revisions of `tkeyclient`
and liboqs into `.deps/`, builds liboqs with `Falcon-padded-512` enabled
and builds the host client. Re-running it reuses the existing checkouts.
The test targets use this liboqs build automatically. A system installation
can also be selected via `pkg-config` or `OQS_CFLAGS` and `OQS_LIBS`.

With the SDK set up as described above, connect TKey and run the test from
a terminal with read and write access to the serial port.
The client reuses a running Falcon app of the expected identity. The test reads the
app identity and public key, then sends a message across multiple frames. The
LED is yellow during key generation and blue when the app is ready. Touch the
TKey when the LED flashes green. The test prints both timings and displays the
public key and signature in hex. The host verifies the signature and checks
that verification fails after changing the message.

```sh
make test-hardware
```

If multiple TKeys are connected, select one with `PORT=/dev/cu.usbmodem...`.

This target builds the device app, host verifier and client if needed.
After `make test-deps`, it can run offline with the same Go module cache.

### Signing benchmark on a physical TKey

Build the FN-DSA benchmark device app and the host client.

```sh
make build-benchmark LIBDIR=/path/to/tkey-libs TKEYCLIENT_DIR=/path/to/tkeyclient
```

Connect a TKey in loader mode and run the benchmark.

```sh
make benchmark-fndsa LIBDIR=/path/to/tkey-libs TKEYCLIENT_DIR=/path/to/tkeyclient
```

The benchmark app generates a fixed test key once, then signs the same
128-byte message seven times with reproducible seeds. The device measures
each signature in milliseconds and sends the batch after the seventh
signature. Key generation and serial transfers are outside the measured
interval. The benchmark runs without touch and returns timings only.
The client reports every sample and the median, minimum and maximum.

### QEMU

The project supports running the FN-DSA-512 cryptographic tests in
`qemu-system-riscv32` on the generic `virt` board with hardware division
disabled. The test ELF uses its own startup code. The physical TKey app
uses `tkey-libs` startup code and the TKey serial protocol.

```sh
make build-qemu
make test-rv32
```

`build-qemu` produces `build/rv32-test.elf`. `run-qemu` builds it if needed
and starts QEMU. `make test-rv32` is an alias for `make run-qemu`. The
test checks an upstream known-answer vector, then generates three keys,
signs messages of 1, 128, and 4,096 bytes, and checks
that the original messages pass verification and the modified messages fail.
A successful run exits with status 0. Use the hardware test to exercise
the TKey's touch sensor, TRNG, and serial protocol.

## Protocol

The app uses the TKey Framing Protocol and the same command codes as the
Tillitis signers. Probes addressed to the TKey ROM firmware receive a NOK
response from the device app. The app name consists of `tk1 ` and `flcn`, followed by the app version as a
32-bit little-endian integer. Version 4 identifies padded Falcon-512 with
Pornin's signing core. Use a padded Falcon-512 verifier such as liboqs
`Falcon-padded-512`.

| Command | Code | Frame size | Response |
| --- | --- | --- | --- |
| Get public key | `0x01` | 1 byte | `0x02`, 897 bytes across eight 128-byte frames |
| Set message size | `0x03` | 32 bytes | `0x04`, status in a 4-byte frame |
| Load message chunk | `0x05` | 128 bytes | `0x06`, status in a 4-byte frame |
| Sign | `0x07` | 1 byte | `0x08`, six 128-byte frames on success |
| Get name and version | `0x09` | 1 byte | `0x0a`, name and version in a 32-byte frame |
| Get timings | `0x0d` | 1 byte | `0x0e`, two 32-bit little-endian timings in a 32-byte frame |

Frame sizes in the table count the command byte and payload. The TKey frame
header precedes them. Size fields are 32-bit little-endian values immediately
after the command byte. Send the message in chunks of up to 127 bytes and
zero-pad the final frame. Status `0` means OK and `1` means error.

The first timing value is the key generation duration. The second is the
duration of the most recent successful signing operation, or zero before the
first signature. The TKey measures both values in milliseconds. Signing time
includes message hashing and Falcon signing. Waiting for touch, reading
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
- Verify the original message bytes with padded Falcon-512.
