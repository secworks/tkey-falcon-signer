CC = clang
OBJCOPY ?= llvm-objcopy
-include config.mk
LIBDIR ?= ../tkey-libs

FALCON := vendor/fixed-point-c
FALCON_SRC := $(addprefix $(FALCON)/,codec.c common.c falcon.c fft.c fpr.c rng.c shake.c sign.c sign_ref.c vrfy.c)
NTRUGEN_SRC := $(addprefix $(FALCON)/ntrugen/src/,ng_falcon.c ng_fxp.c ng_gauss.c ng_mp31.c ng_ntru.c ng_poly.c ng_zint31.c)
DEVICE_SRC := signer/main.c signer/app_proto.c compat/memmove.c compat/rv32.c $(FALCON_SRC) $(NTRUGEN_SRC)
DEVICE_OBJ := $(DEVICE_SRC:%.c=build/%.o)
APP_NAME := tkey-falcon-signer

TARGET := --target=riscv32-unknown-none-elf -march=rv32iczmmul -mabi=ilp32 -mcmodel=medany -mno-relax
DEVICE_FLAGS := $(TARGET) -std=gnu99 -Oz -ffreestanding -fno-strict-aliasing \
  -ffunction-sections -fdata-sections -Wall -Werror=implicit-function-declaration \
  -DFALCON_FPR_MODE=2 -DFALCON_TKEY -Icompat -I$(FALCON) -I$(LIBDIR)/include -I$(LIBDIR)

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
	  '  test-hardware   Run the signing and verification test on a physical TKey.' \
	  '  build-qemu      Build the Falcon test ELF for QEMU.' \
	  '  run-qemu        Build and run the Falcon tests in QEMU.' \
	  '  test-rv32       Alias for run-qemu.' \
	  '  clean           Remove build artifacts.' \
	  '' \
	  'Options: LIBDIR=/path/to/tkey-libs, PORT=/dev/..., TKEYCLIENT_DIR=/path/to/tkeyclient'

build-tkey: build/$(APP_NAME).bin

build/%.o: %.c
	@mkdir -p $(@D)
	$(CC) $(DEVICE_FLAGS) -MMD -MP -c $< -o $@

# Check the SDK before compiling app sources, including with parallel make.
.PHONY: check-tkey-headers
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

clean:
	rm -rf build
	rm -f falcon-public.key stdin.sig

-include $(DEVICE_OBJ:.o=.d) build/tests/rv32-falcon.d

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
    $(filter-out build/signer/%,$(DEVICE_OBJ)) $(LIBDIR)/libcommon.a
	$(CC) $(TARGET) -fuse-ld=lld -nostdlib -Wl,--gc-sections,-Ttext=0x80000000 \
	  -L $(LIBDIR) $(filter %.o,$^) -lcommon -o $@

GO ?= go
TKEYCLIENT_DIR ?= ../../tmp_falcon/tkeyclient
PORT ?=
SIGN_FLAGS ?=
SIGN_INPUTS := $(filter-out sign all help build-tkey build-qemu run-qemu test-rv32 load-tkey test-hardware hardware-client clean,$(MAKECMDGOALS))

.PHONY: load-tkey sign test-hardware hardware-client $(SIGN_INPUTS)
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

test-hardware: build/verify-hardware hardware-client
	@test -s build/$(APP_NAME).bin || { printf "%s\n" "Build build/$(APP_NAME).bin before running the hardware test."; exit 1; }
	./build/falcon-sign -self-test -port "$(PORT)"

hardware-client:
	@mkdir -p build
	cp client/go.mod build/client.mod
	cd client && GOWORK=off $(GO) mod edit -modfile=../build/client.mod \
	  -replace=github.com/tillitis/tkeyclient="$(abspath $(TKEYCLIENT_DIR))"
	cd client && GOWORK=off $(GO) build -mod=mod -modfile=../build/client.mod \
	  -o ../build/falcon-sign .

build/verify-hardware: tests/verify-hardware.c $(FALCON_SRC) $(NTRUGEN_SRC) \
    $(wildcard $(FALCON)/*.h $(FALCON)/ntrugen/src/*.h)
	@mkdir -p $(@D)
	$(CC) -std=gnu99 -O2 -fno-strict-aliasing -DFALCON_FPR_MODE=2 -I$(FALCON) \
	  $(filter %.c,$^) -o $@
