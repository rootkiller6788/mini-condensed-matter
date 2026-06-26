# Makefile for mini-topological-phase
# C99 standard, self-contained (no external dependencies beyond libc + libm)

CC = gcc
CFLAGS = -std=c99 -Wall -Wextra -O2 -fopenmp
LDFLAGS = -lm

INCDIR = include
SRCDIR = src
TESTDIR = tests
EXAMPLEDIR = examples
BENCHDIR = benches
BUILDDIR = build

SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)
DEPS = $(wildcard $(INCDIR)/*.h)

TEST_SRCS = $(wildcard $(TESTDIR)/*.c)
TEST_BINS = $(TEST_SRCS:$(TESTDIR)/%.c=$(BUILDDIR)/test_%)

EXAMPLE_SRCS = $(wildcard $(EXAMPLEDIR)/*.c)
EXAMPLE_BINS = $(EXAMPLE_SRCS:$(EXAMPLEDIR)/%.c=$(BUILDDIR)/example_%)

.PHONY: all clean test examples

all: $(OBJS)
	@echo "Library objects built."

$(BUILDDIR)/%.o: $(SRCDIR)/%.c $(DEPS)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

# Test targets
$(BUILDDIR)/test_%: $(TESTDIR)/%.c $(OBJS)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) $< $(OBJS) -o $@ $(LDFLAGS)

$(BUILDDIR)/example_%: $(EXAMPLEDIR)/%.c $(OBJS)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) $< $(OBJS) -o $@ $(LDFLAGS)

test: $(TEST_BINS)
	@echo "=== Running tests ==="
	@for t in $(TEST_BINS); do echo "--- $$t ---"; ./$$t || exit 1; done
	@echo "=== All tests passed ==="

examples: $(EXAMPLE_BINS)
	@echo "=== Running examples ==="
	@for e in $(EXAMPLE_BINS); do echo "--- $$e ---"; ./$$e; done

clean:
	rm -rf $(BUILDDIR)

print_linecount:
	@echo "include/ + src/ lines:"
	@find . \( -path "*/include/*.h" -o -path "*/src/*.c" \) -exec cat {} + | wc -l
