CC = clang
OBJCOPY ?= llvm-objcopy
LIBDIR ?= ../tkey-libs

FALCON := vendor/fixed-point-c
FALCON_SRC := $(addprefix $(FALCON)/,codec.c common.c falcon.c fft.c fpr.c rng.c shake.c sign.c sign_ref.c vrfy.c)
NTRUGEN_SRC := $(addprefix $(FALCON)/ntrugen/src/,ng_falcon.c ng_fxp.c ng_gauss.c ng_mp31.c ng_ntru.c ng_poly.c ng_zint31.c)
DEVICE_SRC := signer/main.c signer/app_proto.c compat/memmove.c compat/rv32.c $(FALCON_SRC) $(NTRUGEN_SRC)
DEVICE_OBJ := $(DEVICE_SRC:%.c=build/%.o)

TARGET := --target=riscv32-unknown-none-elf -march=rv32iczmmul -mabi=ilp32 -mcmodel=medany -mno-relax
DEVICE_FLAGS := $(TARGET) -std=gnu99 -Oz -ffreestanding -fno-strict-aliasing \
  -ffunction-sections -fdata-sections -Wall -Werror=implicit-function-declaration \
  -DFALCON_FPR_MODE=2 -DFALCON_TKEY -Icompat -I$(FALCON) -I$(LIBDIR)/include -I$(LIBDIR)

.PHONY: all build-tkey clean
all: build-tkey

build-tkey: build/app.bin

build/%.o: %.c
	@mkdir -p $(@D)
	$(CC) $(DEVICE_FLAGS) -MMD -MP -c $< -o $@

build/app.elf: $(DEVICE_OBJ) signer/app.lds $(LIBDIR)/libcrt0.a $(LIBDIR)/libcommon.a $(LIBDIR)/libmonocypher.a
	$(CC) $(TARGET) -fuse-ld=lld -nostdlib -Wl,--gc-sections,-Map,build/app.map \
	  -T signer/app.lds -L $(LIBDIR) $(DEVICE_OBJ) -lcrt0 -lcommon -lmonocypher -o $@

build/app.bin: build/app.elf
	$(OBJCOPY) -O binary $< $@

clean:
	rm -rf build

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

.PHONY: test-hardware hardware-client
test-hardware: build/verify-hardware hardware-client
	@test -s build/app.bin || { printf "%s\n" "Build build/app.bin before running the hardware test."; exit 1; }
	./build/hardware-test -port "$(PORT)"

hardware-client:
	@mkdir -p build
	cp tests/hardware/go.mod build/hardware.mod
	cd tests/hardware && GOWORK=off $(GO) mod edit -modfile=../../build/hardware.mod \
	  -replace=github.com/tillitis/tkeyclient="$(abspath $(TKEYCLIENT_DIR))"
	cd tests/hardware && GOWORK=off $(GO) build -mod=mod -modfile=../../build/hardware.mod \
	  -o ../../build/hardware-test .

build/verify-hardware: tests/verify-hardware.c $(FALCON_SRC) $(NTRUGEN_SRC) \
    $(wildcard $(FALCON)/*.h $(FALCON)/ntrugen/src/*.h)
	@mkdir -p $(@D)
	$(CC) -std=gnu99 -O2 -fno-strict-aliasing -DFALCON_FPR_MODE=2 -I$(FALCON) \
	  $(filter %.c,$^) -o $@
