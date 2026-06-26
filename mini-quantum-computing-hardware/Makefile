# Makefile for mini-quantum-computing-hardware
# MIT 8.511 · Devoret & Schoelkopf · DiVincenzo
#
# Targets:
#   make          — compile library libqhw.a
#   make test     — build and run all tests
#   make examples — build all examples
#   make clean    — remove build artifacts
#
# Golden Rule: make test must succeed before declaring COMPLETE.

CC      ?= gcc
AR      ?= ar
CFLAGS  ?= -std=c99 -O2 -Wall -Wextra -pedantic
CFLAGS  += -Iinclude -D_GNU_SOURCE
LDFLAGS += -lm

SRCDIR  = src
INCDIR  = include
TSTDIR  = tests
EXDIR   = examples
OBJDIR  = build

SRCS    = $(wildcard src/*.c)
OBJS    = $(SRCS:src/%.c=$(OBJDIR)/%.o)
HDRS    = $(wildcard include/*.h)
TEST_SRCS = $(wildcard tests/*.c)
TEST_BINS = $(TEST_SRCS:tests/%.c=$(OBJDIR)/test_%)
EX_SRCS    = $(wildcard examples/*.c)
EX_BINS    = $(EX_SRCS:examples/%.c=$(OBJDIR)/ex_%)

LIB     = $(OBJDIR)/libqhw.a

.PHONY: all clean test examples

all: $(LIB)

$(OBJDIR):
	@mkdir -p $(OBJDIR)

$(OBJDIR)/%.o: src/%.c include/*.h | $(OBJDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

# ---- Tests ----
$(OBJDIR)/test_%: tests/%.c $(LIB) | $(OBJDIR)
	$(CC) $(CFLAGS) $< -L$(OBJDIR) -lqhw $(LDFLAGS) -o $@

test: $(TEST_BINS)
	@echo "=== Running $(words $(TEST_BINS)) test(s) ==="
	@for t in $(TEST_BINS); do echo "--- $$t ---"; ./$$t; done
	@echo "=== All tests passed ==="

# ---- Examples ----
$(OBJDIR)/ex_%: examples/%.c $(LIB) | $(OBJDIR)
	$(CC) $(CFLAGS) $< -L$(OBJDIR) -lqhw $(LDFLAGS) -o $@

examples: $(EX_BINS)
	@echo "=== Running $(words $(EX_BINS)) example(s) ==="
	@for e in $(EX_BINS); do echo "--- $$e ---"; ./$$e; done

clean:
	rm -rf $(OBJDIR)

# Help
.PHONY: info
info:
	@echo "=== mini-quantum-computing-hardware ==="
	@echo "Source files: $(SRCS)"
	@echo "Header files: $(HDRS)"
	@echo "Object files: $(OBJS)"
	@echo "Library:      $(LIB)"
	@echo ""
	@echo "Lines of code (include + src):"
	@cat include/*.h src/*.c | wc -l
