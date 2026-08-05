# SENG 440 - Embedded Jacobi Matrix Diagonalization
#
# Split build: three source files link into one binary (./svd).
#   svd_angles_final.c  [Amir]   - trig / rotation-angle half
#   svd_rotate.c  		[Param]  - rotation MAC-kernel half
#   svd_main.c    		[shared] - driver + golden-reference tests
#
#   make          build ./svd
#   make run      build and run the tests
#   make bench    build + run the apply_rotations microbenchmark
#   make asm      disassemble svd_rotate.c and svd_angles_final.c for instruction counting
#   make noinline disassemble svd_angles_final.c with inlining disabled (one block per function)
#   make ref      build the frozen single-file reference (svdreference.c)
#   make clean    remove binaries

SHELL   = /bin/bash
CC      = gcc
CFLAGS  = -O2 -Wall -Wextra -I.
LDLIBS  = -lm

# Target-specific flags for the ARM VM (Cortex-A7). Uncomment on the VM:
CFLAGS += -mcpu=cortex-a7 -mfpu=neon-vfpv4 -mfloat-abi=hard

# Fixed-point build: driver + Q11 Taylor-series trig + Param's kernel.
# (Taylor sin/cos replaced the piecewise-linear ones, which contracted the unit
#  circle ~0.38%/rotation and lost ~25% of the singular values. Now validates PASS.)
SPLIT_SRC = svd_main.c svd_angles/svd_angles_final.c svd_rotate.c
SPLIT_HDR = svd_common.h

all: svd

svd: $(SPLIT_SRC) $(SPLIT_HDR)
	$(CC) $(CFLAGS) -o $@ $(SPLIT_SRC) $(LDLIBS)

run: svd
	./svd

# Run every tests/input*.txt through ./svd and diff against the expected output.
test: svd
	@pass=0; fail=0; \
	for f in tests/input*.txt; do \
	    exp=$${f/input/expected}; \
	    if diff -q <(./svd "$$f") "$$exp" >/dev/null 2>&1; then \
	        echo "PASS  $$f"; pass=$$((pass+1)); \
	    else \
	        echo "FAIL  $$f"; fail=$$((fail+1)); \
	    fi; \
	done; \
	echo "-- $$pass passed, $$fail failed --"

# Regression check: the fixed-point SVD self-validates its singular values
# against the double golden values (printed by ./svd). Run after every edit.
check: svd
	@./svd | grep -E "Max singular|Reconstruction|VALIDATION"

# Microbenchmark for apply_rotations() (Param's kernel). Builds AND runs.
bench: bench.c svd_rotate.c $(SPLIT_HDR)
	$(CC) $(CFLAGS) -o bench bench.c svd_rotate.c $(LDLIBS)
	./bench

# NEON int16x8 rotation prototype (standalone). Builds AND runs.
# Needs -mfpu=neon (the Cortex-A7 CFLAGS line above, uncommented on the VM).
neon: bench_neon.c
	$(CC) $(CFLAGS) -o bench_neon bench_neon.c $(LDLIBS)
	./bench_neon

# Table 1 (double-precision kernel): baseline / unrolled / pipelined. Builds,
# runs, and disassembles for the instruction counts.
double: bench_double.c
	$(CC) $(CFLAGS) -o bench_double bench_double.c $(LDLIBS)
	./bench_double
	$(CC) $(CFLAGS) -c bench_double.c -o bench_double.o
	objdump -d bench_double.o > bench_double.s
	@echo "Disassembly in bench_double.s -- count instructions per rot_* function."

# DYNAMIC instruction counts via Callgrind (clock-independent, the right metric).
# Needs valgrind on the VM: apt-get update && apt-get install -y valgrind
# Runs each kernel 100x; DIVIDE the reported Ir by 100 for instructions-per-call.
callgrind: bench_double.c bench_neon.c $(SPLIT_HDR)
	$(CC) $(CFLAGS) -o bench_double bench_double.c $(LDLIBS)
	$(CC) $(CFLAGS) -o bench_neon   bench_neon.c   $(LDLIBS)
	valgrind --tool=callgrind --callgrind-out-file=cg.double ./bench_double 100
	valgrind --tool=callgrind --callgrind-out-file=cg.neon   ./bench_neon 100
	@echo "===== double kernel: instructions over 100 calls (divide by 100) ====="
	@callgrind_annotate cg.double | grep -E "rot_(baseline|unrolled|pipelined)" || true
	@echo "===== fixed-point kernel: instructions over 100 calls (divide by 100) ====="
	@callgrind_annotate cg.neon | grep -E "rot_(scalar|neon)" || true

# Full-SVD instruction count via Callgrind. Runs 100 complete decompositions;
# per-SVD instructions = the total "I refs" Callgrind prints, divided by 100.
csvd: bench_svd.c svd_angles/svd_angles_final.c svd_rotate.c $(SPLIT_HDR)
	$(CC) $(CFLAGS) -o bench_svd bench_svd.c svd_angles/svd_angles_final.c svd_rotate.c $(LDLIBS)
	valgrind --tool=callgrind --callgrind-out-file=cg.svd ./bench_svd 100
	@echo "===== full SVD: per-function share (each Ir is over 100 decompositions) ====="
	@callgrind_annotate cg.svd | grep -E "compute_rotation_factors|apply_rotations|compute_taylor|compute_pla|svd_jacobi|jacobi_rotate" || true

# Static instruction count for the rotation and trig kernels: disassemble the objects.
asm: svd_rotate.c svd_angles/svd_angles_final.c $(SPLIT_HDR)
	$(CC) $(CFLAGS) -c svd_rotate.c -o svd_rotate.o
	objdump -d svd_rotate.o > svd_rotate.s
	$(CC) $(CFLAGS) -c svd_angles/svd_angles_final.c -o svd_angles_final.o
	objdump -d svd_angles_final.o > svd_angles_final.s
	@echo "Disassembly written to svd_rotate.s and svd_angles_final.s -- count the respective blocks."

# Same as asm's svd_angles_final.c step, but with inlining disabled so compute_taylor_sine,
# compute_taylor_cosine, and compute_pla_arctan each keep their own labeled block instead
# of being folded into compute_rotation_factors.
noinline: svd_angles/svd_angles_final.c $(SPLIT_HDR)
	$(CC) $(CFLAGS) -fno-inline -fno-partial-inlining -c svd_angles/svd_angles_final.c -o svd_angles_final_noinline.o
	objdump -d svd_angles_final_noinline.o > svd_angles_final_noinline.s
	@echo "Disassembly written to svd_angles_final_noinline.s (not representative of the real build's cycle count, so use only to inspect each function in isolation)"

# Frozen single-file golden reference, for diffing against the split build.
ref: svdreference.c
	$(CC) $(CFLAGS) -o svd_reference svdreference.c $(LDLIBS)

clean:
	rm -f svd svd_reference bench bench_neon bench_double bench_svd svd_rotate.o svd_rotate.s svd_angles_final.o svd_angles_final.s svd_angles_final_noinline.o svd_angles_final_noinline.s bench_double.o bench_double.s cg.double cg.neon cg.svd

.PHONY: all run test check bench asm noinline neon double callgrind csvd ref clean
