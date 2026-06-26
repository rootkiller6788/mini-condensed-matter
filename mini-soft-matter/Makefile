# Makefile for mini-soft-matter
# Soft matter physics: polymers, colloids, liquid crystals, membranes, gels
#
# Reference: MIT 8.511, de Gennes, Jones, Rubinstein & Colby

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -pedantic -O2 -g
CFLAGS  += -Iinclude
LDFLAGS  = -lm

# Source files
SRC_COMMON = src/softmatter_common.c
SRC_POLYMER = src/polymer.c
SRC_COLLOID = src/colloid.c
SRC_LC = src/liquidcrystal.c
SRC_MEMBRANE = src/membrane.c
SRC_GEL = src/gel.c

SRCS = $(SRC_COMMON) $(SRC_POLYMER) $(SRC_COLLOID) $(SRC_LC) $(SRC_MEMBRANE) $(SRC_GEL)
OBJS = $(SRCS:.c=.o)

# Test files
TEST_SRCS = $(wildcard tests/*.c)
TEST_BINS = $(TEST_SRCS:.c=.exe)

# Example files
EXAMPLE_SRCS = $(wildcard examples/*.c)
EXAMPLE_BINS = $(EXAMPLE_SRCS:.c=.exe)

.PHONY: all clean test examples check

all: $(OBJS)
	@echo "==> All objects built: $(words $(OBJS)) files"
	@echo "==> Run 'make test' for tests or 'make examples' for examples"

# Compile object files
%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# Build all test executables
tests/%.exe: tests/%.c $(OBJS)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

# Build all example executables
examples/%.exe: examples/%.c $(OBJS)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

test: $(TEST_BINS)
	@echo "==> Running tests..."
	@passed=0; failed=0; \
	for t in $(TEST_BINS); do \
		if [ -x "$$t" ]; then \
			echo "--- Running $$t ---"; \
			if ./$$t; then \
				echo "    PASSED"; \
				passed=$$((passed+1)); \
			else \
				echo "    FAILED"; \
				failed=$$((failed+1)); \
			fi; \
		fi; \
	done; \
	echo "==> Results: $$passed passed, $$failed failed"

examples: $(EXAMPLE_BINS)
	@echo "==> Running examples..."
	@for e in $(EXAMPLE_BINS); do \
		if [ -x "$$e" ]; then \
			echo "--- Running $$e ---"; \
			./$$e; \
			echo ""; \
		fi; \
	done

check: test examples
	@echo "==> All checks complete"

clean:
	rm -f $(OBJS) $(TEST_BINS) $(EXAMPLE_BINS)
	@echo "==> Cleaned"

# Line count for compliance
count:
	@echo "include/ lines:"
	@find include -name "*.h" -exec cat {} + | wc -l
	@echo "src/ lines:"
	@find src -name "*.c" -exec cat {} + | wc -l
	@echo "Total include/ + src/:"
	@find include src -name "*.h" -o -name "*.c" | xargs cat | wc -l
