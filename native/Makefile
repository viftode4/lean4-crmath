# Reference programs built from the vendored CORE-MATH sources:
# ref64-F reads binary64 inputs and prints cr_F results; hash32-F hashes all binary32 results.
CC ?= cc
CFLAGS ?= -O2
CM = core-math

UNARY = expm1 log1p exp exp2 log log2 log10 cbrt sinh cosh tanh asinh acosh atanh asin acos atan \
  sin cos tan
BINARY = hypot atan2 pow
# Float32 only: CORE-MATH has no binary64 version, so only hash32-% is built.
F32ONLY = rsqrt

all: $(UNARY:%=ref64-%) $(UNARY:%=hash32-%) $(BINARY:%=ref64-%) $(BINARY:%=ref32-%) \
  $(F32ONLY:%=hash32-%)

ref64-%: ref64.c $(CM)/binary64/%/*.c
	$(CC) $(CFLAGS) -DFN=cr_$* -o $@ ref64.c $(CM)/binary64/$*/$*.c -lm

ref64-hypot: ref64.c $(CM)/binary64/hypot/hypot.c
	$(CC) $(CFLAGS) -DFN=cr_hypot -DBINARY -o $@ ref64.c $(CM)/binary64/hypot/hypot.c -lm

ref64-atan2: ref64.c $(CM)/binary64/atan2/atan2.c $(CM)/binary64/atan2/tint.h
	$(CC) $(CFLAGS) -DFN=cr_atan2 -DBINARY -o $@ ref64.c $(CM)/binary64/atan2/atan2.c -lm

ref64-pow: ref64.c $(CM)/binary64/pow/pow.c $(CM)/binary64/pow/pow.h $(CM)/binary64/pow/dint.h \
	  $(CM)/binary64/pow/qint.h
	$(CC) $(CFLAGS) -DFN=cr_pow -DBINARY -o $@ ref64.c $(CM)/binary64/pow/pow.c -lm

ref32-%: ref32_2.c $(CM)/binary32/%/*.c
	$(CC) $(CFLAGS) -DFN=cr_$*f -o $@ ref32_2.c $(CM)/binary32/$*/$*f.c -lm

hash32-%: hash32.c $(CM)/binary32/%/*.c
	$(CC) $(CFLAGS) -DFN=cr_$*f -o $@ hash32.c $(CM)/binary32/$*/$*f.c -lm

# Timing twin of `crmath-check bench` (not built by `all`): `make bench && ./bench 10000000`.
BENCH_SRC = $(foreach f,$(UNARY) $(BINARY),$(CM)/binary32/$(f)/$(f)f.c $(CM)/binary64/$(f)/$(f).c)

bench: bench.c $(BENCH_SRC)
	mkdir -p bench.o.d
	for s in $(BENCH_SRC); do \
	  $(CC) $(CFLAGS) -c -o bench.o.d/$$(echo $$s | tr / _).o $$s || exit 1; done
	$(CC) $(CFLAGS) -o $@ bench.c bench.o.d/*.o -lm

clean:
	rm -rf ref64-* ref32-* hash32-* bench bench.o.d

.PHONY: all clean
