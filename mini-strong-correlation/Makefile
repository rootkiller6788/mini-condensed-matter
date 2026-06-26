CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g -Iinclude
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

BLD_DIR  = build
LIB      = $(BLD_DIR)/libstrongcorrelation.a

SRCS = src/hubbard.c src/mott.c src/heisenberg.c src/dmft.c src/correlation.c
OBJS = $(SRCS:%.c=$(BLD_DIR)/%.o)

.PHONY: all test clean

all: $(LIB) tests

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

$(BLD_DIR)/%.o: %.c include/*.h | $(BLD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(LIB): $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

tests: $(LIB)
	$(CC) $(CFLAGS) tests/test_main.c -o $(BLD_DIR)/test_main $(LIB) $(LDFLAGS)

test: tests
	@echo "=== Running Tests ==="
	./$(BLD_DIR)/test_main
	@echo "=== All Tests Passed ==="

clean:
	rm -rf $(BLD_DIR)
