CC = clang
OBJCOPY ?= llvm-objcopy
-include config.mk
LIBDIR ?= ../tkey-libs

FNDSA := vendor/c-fn-dsa-fx32.64
FNDSA_VERIFY_SRC := $(addprefix $(FNDSA)/,codec.c mq.c sha3.c util.c vrfy.c)
FNDSA_KEYGEN_SRC := $(addprefix $(FNDSA)/,kgen.c kgen_fxp.c kgen_gauss.c kgen_mp31.c \
  kgen_ntru.c kgen_poly.c kgen_zint31.c)
FNDSA_SIGN_SRC := $(addprefix $(FNDSA)/,sign.c sign_core.c sign_mq2.c sign_rx.c \
  sign_sampler.c sign_xpoly.c)
FNDSA_RV32_SRC := $(FNDSA_VERIFY_SRC) $(FNDSA_KEYGEN_SRC) $(FNDSA_SIGN_SRC) \
  compat/fndsa_sysrng.c compat/memmove.c compat/rv32.c
BENCHMARK_FNDSA_OBJ := build/benchmark/fndsa.o $(FNDSA_RV32_SRC:%.c=build/%.o) \
  build/signer/app_proto.o
DEVICE_SRC := signer/main.c signer/app_proto.c $(FNDSA_RV32_SRC)
DEVICE_OBJ := $(DEVICE_SRC:%.c=build/%.o)
APP_NAME := tkey-falcon-signer

TARGET := --target=riscv32-unknown-none-elf -march=rv32iczmmul -mabi=ilp32 -mcmodel=medany -mno-relax
DEVICE_FLAGS := $(TARGET) -std=gnu99 -Oz -ffreestanding -fno-strict-aliasing \
  -ffunction-sections -fdata-sections -Wall -Werror=implicit-function-declaration \
  -DFNDSA_KEYGEN_512_ONLY -Icompat -I$(FNDSA)

.PHONY: all help build-tkey clean
all: build-tkey

help:
	@printf '%s\n' \
	  'Targets:' \
	  '  help            Show this help.' \
	  '  all             Build the physical TKey app (default).' \
	  '  build-tkey      Build build/tkey-falcon-signer.bin for a physical TKey.' \
	  '  hardware-client Build build/falcon-sign, the host signing client.' \
	  '  load-tkey       Load the built app onto the detected TKey (override with PORT=...).' \
	  '  sign INPUT...   Sign files, or piped stdin when no files are given.' \
	  '  test-deps       Fetch and build pinned hardware-test dependencies.' \
	  '  test-hardware   Run the signing and verification test on a physical TKey.' \
	  '  build-qemu      Build the Falcon test ELF for QEMU.' \
	  '  run-qemu        Build and run the Falcon tests in QEMU.' \
	  '  test-rv32       Alias for run-qemu.' \
	  '  build-benchmark Build the device benchmark and the host client.' \
	  '  benchmark-fndsa  Run seven FN-DSA-512 signatures on TKey.' \
	  '  clean           Remove build artifacts.' \
	  '' \
	  'Options: LIBDIR=/path/to/tkey-libs, PORT=/dev/..., TKEYCLIENT_DIR=/path/to/tkeyclient'

build-tkey: build/$(APP_NAME).bin

build/%.o: %.c
	@mkdir -p $(@D)
	$(CC) $(DEVICE_FLAGS) -MMD -MP -c $< -o $@

# Check the SDK before compiling app sources, including with parallel make.
.PHONY: check-tkey-headers
build/signer/main.o build/signer/app_proto.o: DEVICE_FLAGS += -I$(LIBDIR)/include -I$(LIBDIR)
build/signer/main.o build/signer/app_proto.o: | check-tkey-headers
check-tkey-headers:
	@test -f "$(LIBDIR)/include/tkey/io.h" && \
	  test -f "$(LIBDIR)/monocypher/monocypher-ed25519.h" || { \
	    printf '%s\n' "Required tkey-libs headers are missing from '$(LIBDIR)'." \
	      "Set LIBDIR to a built tkey-libs checkout in config.mk or on the make command line." >&2; \
	    exit 1; \
	  }

build/$(APP_NAME).elf: $(DEVICE_OBJ) signer/app.lds $(LIBDIR)/libcrt0.a $(LIBDIR)/libcommon.a $(LIBDIR)/libmonocypher.a
	$(CC) $(TARGET) -fuse-ld=lld -nostdlib -Wl,--gc-sections,-Map,build/app.map \
	  -T signer/app.lds -L $(LIBDIR) $(DEVICE_OBJ) -lcrt0 -lcommon -lmonocypher -o $@

build/$(APP_NAME).bin: build/$(APP_NAME).elf
	$(OBJCOPY) -O binary $< $@

.PHONY: build-benchmark build-benchmark-devices benchmark-fndsa
build-benchmark: build-benchmark-devices hardware-client

build-benchmark-devices: build/benchmark-fndsa.bin

build/benchmark/fndsa.o: DEVICE_FLAGS += -I$(LIBDIR)/include
build/benchmark/fndsa.o: signer/benchmark.c | check-tkey-headers
	@mkdir -p $(@D)
	$(CC) $(DEVICE_FLAGS) -MMD -MP -c $< -o $@

BENCHMARK_SDK := $(LIBDIR)/libcrt0.a $(LIBDIR)/libcommon.a
BENCHMARK_LINK := $(CC) $(TARGET) -fuse-ld=lld -nostdlib -Wl,--gc-sections \
  -Wl,--defsym=__benchmark_device=1 -T signer/app.lds -L $(LIBDIR)

build/benchmark-fndsa.elf: $(BENCHMARK_FNDSA_OBJ) signer/app.lds $(BENCHMARK_SDK)
	$(BENCHMARK_LINK) -Wl,-Map,build/benchmark-fndsa.map $(BENCHMARK_FNDSA_OBJ) -lcrt0 -lcommon -o $@

build/benchmark-%.bin: build/benchmark-%.elf
	$(OBJCOPY) -O binary $< $@

benchmark-fndsa: build/benchmark-fndsa.bin hardware-client
	./build/falcon-sign -benchmark fndsa -port "$(PORT)" -app $<

clean:
	@# The Go module cache can contain read-only directories.
	@if [ -d build ] && [ ! -L build ]; then \
	  find build -type d ! -perm -u+w -exec chmod u+w {} +; \
	fi
	rm -rf build
	rm -f falcon-public.key stdin.sig

-include $(sort $(DEVICE_OBJ:.o=.d) $(BENCHMARK_FNDSA_OBJ:.o=.d)) build/tests/rv32-falcon.d build/tests/rv32-runtime.d

QEMU ?= qemu-system-riscv32

.PHONY: build-qemu run-qemu test-rv32
build-qemu: build/rv32-test.elf

test-rv32: run-qemu

run-qemu: build/rv32-test.elf
	$(QEMU) -machine virt -cpu rv32,m=false,zmmul=true -bios none -display none \
	  -serial stdio -monitor none -kernel $<

build/tests/rv32-start.o: tests/rv32-start.S
	@mkdir -p $(@D)
	$(CC) $(TARGET) -c $< -o $@

build/rv32-test.elf: build/tests/rv32-start.o build/tests/rv32-falcon.o \
    build/tests/rv32-runtime.o $(FNDSA_RV32_SRC:%.c=build/%.o)
	$(CC) $(TARGET) -fuse-ld=lld -nostdlib -Wl,--gc-sections,-Ttext=0x80000000 \
	  $^ -o $@

GO ?= go
TKEYCLIENT_DIR ?= .deps/tkeyclient
TKEYCLIENT_REV := 36c7cced3106878a2735f2cdf510de0012eb7f12
OQS_SRC_DIR := .deps/liboqs
OQS_BUILD_DIR := .deps/liboqs-build
OQS_REV := d6f82bfb3b3b3e15e8f981045186565eeda386d7
CMAKE ?= cmake
PORT ?=
SIGN_FLAGS ?=
ifneq ($(filter sign,$(MAKECMDGOALS)),)
SIGN_INPUTS := $(filter-out sign all help build-tkey build-qemu run-qemu test-rv32 load-tkey test-deps test-hardware test-falcon512-interop hardware-client build-benchmark build-benchmark-devices benchmark-fndsa clean,$(MAKECMDGOALS))
endif

.PHONY: load-tkey sign test-deps test-hardware hardware-client $(SIGN_INPUTS)
load-tkey: build-tkey hardware-client
	./build/falcon-sign -load-only -port "$(PORT)" -app build/$(APP_NAME).bin

sign: build-tkey hardware-client
	@if [ -n "$(strip $(SIGN_INPUTS))" ]; then \
	  ./build/falcon-sign -port "$(PORT)" $(SIGN_FLAGS) $(SIGN_INPUTS); \
	elif [ ! -t 0 ]; then \
	  ./build/falcon-sign -port "$(PORT)" $(SIGN_FLAGS) -; \
	else \
	  printf '%s\n' 'Usage: make sign FILE [FILE ...]' '       echo "message" | make sign'; \
	  exit 2; \
	fi

$(SIGN_INPUTS):
	@:

# Fetch an exact revision, preserving existing checkouts.
define checkout-test-dependency
	@set -eu; \
	  if [ ! -e "$(1)" ]; then \
	    mkdir -p "$(1)"; \
	    git -C "$(1)" init -q; \
	  fi; \
	  if [ ! -e "$(1)/.git" ]; then \
	    printf '%s\n' "Expected a Git checkout at $(1)." >&2; exit 1; \
	  fi; \
	  if ! git -C "$(1)" rev-parse --verify HEAD >/dev/null 2>&1; then \
	    git -C "$(1)" fetch --depth=1 "$(2)" "$(3)"; \
	    git -C "$(1)" checkout --detach FETCH_HEAD; \
	  fi; \
	  if [ "$$(git -C "$(1)" rev-parse HEAD)" != "$(3)" ]; then \
	    printf '%s\n' "$(1) is at a different revision. Expected $(3)." >&2; exit 1; \
	  fi
endef

test-deps:
	$(call checkout-test-dependency,$(TKEYCLIENT_DIR),https://github.com/tillitis/tkeyclient.git,$(TKEYCLIENT_REV))
	$(call checkout-test-dependency,$(OQS_SRC_DIR),https://github.com/open-quantum-safe/liboqs.git,$(OQS_REV))
	$(CMAKE) -S "$(OQS_SRC_DIR)" -B "$(OQS_BUILD_DIR)" \
	  -DOQS_MINIMAL_BUILD=SIG_falcon_padded_512 -DOQS_USE_OPENSSL=OFF \
	  -DOQS_BUILD_ONLY_LIB=ON -DBUILD_SHARED_LIBS=OFF -DCMAKE_BUILD_TYPE=Release
	$(CMAKE) --build "$(OQS_BUILD_DIR)" --config Release
	$(MAKE) hardware-client

test-hardware: build-tkey build/verify-hardware hardware-client
	@test -s build/$(APP_NAME).bin || { printf "%s\n" "Build build/$(APP_NAME).bin before running the hardware test."; exit 1; }
	./build/falcon-sign -self-test -port "$(PORT)"

hardware-client:
	@mkdir -p build
	cp client/go.mod build/client.mod
	cd client && GOWORK=off $(GO) mod edit -modfile=../build/client.mod \
	  -replace=github.com/tillitis/tkeyclient="$(abspath $(TKEYCLIENT_DIR))"
	cd client && GOWORK=off $(GO) build -mod=mod -modfile=../build/client.mod \
	  -o ../build/falcon-sign .
ifeq ($(shell uname -s)-$(shell uname -m),Darwin-arm64)
	codesign --verify build/falcon-sign 2>/dev/null || codesign --force --sign - build/falcon-sign
endif

build/verify-hardware: tests/verify-hardware.c
	@mkdir -p $(@D)
	$(CC) -std=c99 -O2 -Wall -Wextra $(OQS_CFLAGS) $< $(OQS_LIBS) -o $@

ifneq ($(wildcard $(OQS_BUILD_DIR)/lib/liboqs.a),)
OQS_CFLAGS ?= -I$(OQS_BUILD_DIR)/include
OQS_LIBS ?= $(OQS_BUILD_DIR)/lib/liboqs.a
else
OQS_CFLAGS ?= $(shell pkg-config --cflags liboqs)
OQS_LIBS ?= $(shell pkg-config --libs liboqs)
endif

.PHONY: test-falcon512-interop
test-falcon512-interop: build/falcon512-interop
	$<

build/falcon512-interop: tests/falcon512-interop.c $(FNDSA_VERIFY_SRC) \
    $(FNDSA_KEYGEN_SRC) $(FNDSA_SIGN_SRC) compat/fndsa_sysrng.c $(wildcard $(FNDSA)/*.h)
	@mkdir -p $(@D)
	$(CC) -std=c99 -O2 -Wall -Wextra -I$(FNDSA) $(OQS_CFLAGS) \
	  $(filter %.c,$^) $(OQS_LIBS) -o $@
