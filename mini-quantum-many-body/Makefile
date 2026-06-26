# Makefile for mini-quantum-many-body
# Quantum Many-Body Theory

CC      := gcc
CFLAGS  := -std=c11 -Wall -Wextra -O2 -g -Iinclude
LDFLAGS := -lm

SRC_GREEN   := src/green_functions.c
SRC_SQ      := src/second_quantization.c
SRC_SE      := src/self_energy.c
SRC_RESP    := src/response_theory.c
SRC_HAM     := src/hamiltonians.c
SRC_ED      := src/exact_diagonalization.c

TEST_GREEN  := tests/test_green_functions.c
TEST_SE     := tests/test_self_energy.c
TEST_RESP   := tests/test_response_theory.c
TEST_HAM    := tests/test_hamiltonians.c

TEST_BINS   := tests/test_green_functions.exe tests/test_self_energy.exe tests/test_response_theory.exe tests/test_hamiltonians.exe
EXAMPLE_BINS:= examples/electron_gas_dielectric.exe examples/hubbard_model_ed.exe examples/bcs_gap_equation.exe
BENCH_BIN   := benches/bench_diagonalization.exe

.PHONY: all test examples bench clean

all: $(TEST_BINS) $(EXAMPLE_BINS)
	@echo "Build complete"

src/green_functions.o: src/green_functions.c include/green_functions.h
	$(CC) $(CFLAGS) -c src/green_functions.c -o src/green_functions.o

src/second_quantization.o: src/second_quantization.c include/second_quantization.h
	$(CC) $(CFLAGS) -c src/second_quantization.c -o src/second_quantization.o

src/self_energy.o: src/self_energy.c include/self_energy.h include/green_functions.h
	$(CC) $(CFLAGS) -c src/self_energy.c -o src/self_energy.o

src/response_theory.o: src/response_theory.c include/response_theory.h
	$(CC) $(CFLAGS) -c src/response_theory.c -o src/response_theory.o

src/hamiltonians.o: src/hamiltonians.c include/hamiltonians.h
	$(CC) $(CFLAGS) -c src/hamiltonians.c -o src/hamiltonians.o

src/exact_diagonalization.o: src/exact_diagonalization.c include/exact_diagonalization.h
	$(CC) $(CFLAGS) -c src/exact_diagonalization.c -o src/exact_diagonalization.o

tests/test_green_functions.exe: tests/test_green_functions.c src/green_functions.o
	$(CC) $(CFLAGS) $^ $(LDFLAGS) -o $@

tests/test_self_energy.exe: tests/test_self_energy.c src/green_functions.o src/self_energy.o
	$(CC) $(CFLAGS) $^ $(LDFLAGS) -o $@

tests/test_response_theory.exe: tests/test_response_theory.c src/response_theory.o
	$(CC) $(CFLAGS) $^ $(LDFLAGS) -o $@

tests/test_hamiltonians.exe: tests/test_hamiltonians.c src/hamiltonians.o
	$(CC) $(CFLAGS) $^ $(LDFLAGS) -o $@

examples/electron_gas_dielectric.exe: examples/electron_gas_dielectric.c src/response_theory.o src/green_functions.o src/hamiltonians.o
	$(CC) $(CFLAGS) $^ $(LDFLAGS) -o $@

examples/hubbard_model_ed.exe: examples/hubbard_model_ed.c src/hamiltonians.o src/exact_diagonalization.o
	$(CC) $(CFLAGS) $^ $(LDFLAGS) -o $@

examples/bcs_gap_equation.exe: examples/bcs_gap_equation.c src/hamiltonians.o
	$(CC) $(CFLAGS) $^ $(LDFLAGS) -o $@

benches/bench_diagonalization.exe: benches/bench_diagonalization.c src/exact_diagonalization.o src/hamiltonians.o
	$(CC) $(CFLAGS) $^ $(LDFLAGS) -o $@

test: $(TEST_BINS)
	@for t in $(TEST_BINS); do ./$$t || exit 1; done
	@echo "All tests passed"

examples: $(EXAMPLE_BINS)
	@for e in $(EXAMPLE_BINS); do ./$$e; done

bench: $(BENCH_BIN)
	./$(BENCH_BIN)

clean:
	rm -f src/*.o tests/*.exe examples/*.exe benches/*.exe
