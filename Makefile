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

.PHONY: all clean
all: build/app.bin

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

-include $(DEVICE_OBJ:.o=.d)
