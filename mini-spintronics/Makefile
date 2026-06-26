# Makefile for mini-spintronics
# Spintronics simulation library: LLG dynamics, GMR/TMR transport,
# DMI, skyrmions, STT-MRAM, spin-torque oscillators

CC      := gcc
CFLAGS  := -Wall -Wextra -O2 -std=c99 -Iinclude
LDFLAGS := -lm

SRC := src/spin_core.c src/spin_transport.c src/spin_dynamics.c src/spin_interactions.c src/spin_skyrmion.c src/spin_micromagnetics.c src/spin_applications.c

TEST_SRC := tests/test_spin_core.c tests/test_spin_transport.c tests/test_spin_dynamics.c tests/test_spin_interactions.c tests/test_spin_skyrmion.c

EXAMPLE_SRC := examples/example_stt_switching.c examples/example_gmr_sensor.c examples/example_skyrmion_lattice.c

OBJ := $(SRC:.c=.o)
TEST_BIN := $(TEST_SRC:.c=.test)
EXAMPLE_BIN := $(EXAMPLE_SRC:.c=.exe)

.PHONY: all clean test examples run-examples count

all: test examples

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

%.test: %.c $(OBJ)
	$(CC) $(CFLAGS) $< $(OBJ) -o $@ $(LDFLAGS)
	./$@

%.exe: %.c $(OBJ)
	$(CC) $(CFLAGS) $< $(OBJ) -o $@ $(LDFLAGS)

test: $(TEST_BIN)

examples: $(EXAMPLE_BIN)

run-examples: examples
	@echo === Running STT Switching Example ===
	./examples/example_stt_switching.exe
	@echo === Running GMR Sensor Example ===
	./examples/example_gmr_sensor.exe
	@echo === Running Skyrmion Lattice Example ===
	./examples/example_skyrmion_lattice.exe

clean:
	rm -f src/*.o tests/*.test examples/*.exe

count:
	@echo include/ lines:
	@wc -l include/*.h
	@echo src/ lines:
	@wc -l src/*.c
	@echo Total:
	@find . -name "*.h" -o -name "*.c" | xargs wc -l | tail -1
