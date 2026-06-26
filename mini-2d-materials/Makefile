# Makefile for mini-2d-materials
# Builds the 2D materials physics library, tests, and examples.
# Reference: Katsnelson (2012), Bistritzer-MacDonald (2011), Xiao et al. (2010)

CC       = gcc
CFLAGS   = -Wall -Wextra -O2 -std=c11 -Iinclude -DM_PI=3.14159265358979323846
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

SRC = src/graphene_lattice.c src/tight_binding_2d.c src/dirac_2d.c \
      src/berry_curvature.c src/moire_pattern.c src/dos_transport.c \
      src/valleytronics.c
OBJ = $(SRC:.c=.o)
LIB = lib2dmaterials.a

TEST_SRC = tests/test_2d_materials.c
TEST_BIN = test_2d_materials

EXAMPLES = examples/example_bandstructure.c examples/example_klein_tunneling.c \
           examples/example_moire_magic_angle.c examples/example_valley_hall.c
EXAMPLE_BINS = $(EXAMPLES:.c=.exe)

.PHONY: all
all: $(LIB) $(EXAMPLE_BINS)

$(LIB): $(OBJ)
	$(AR) $(ARFLAGS) $@ $^

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

examples/%.exe: examples/%.c $(LIB)
	$(CC) $(CFLAGS) $< -o $@ -L. -l2dmaterials $(LDFLAGS)

$(TEST_BIN): $(TEST_SRC) $(LIB)
	$(CC) $(CFLAGS) $< -o $@ -L. -l2dmaterials $(LDFLAGS)

.PHONY: test
test: $(TEST_BIN)
	./$(TEST_BIN)

.PHONY: examples
examples: $(EXAMPLE_BINS)
	@for exe in $(EXAMPLE_BINS); do echo "=== $$exe ==="; ./$$exe; echo ""; done

.PHONY: clean
clean:
	rm -f $(OBJ) $(LIB) $(TEST_BIN) $(EXAMPLE_BINS)

.PHONY: audit
audit:
	@echo "=== Filler scan ==="
	@grep -rn "_fn[0-9]" src/ include/ || echo "  Clean"
	@grep -rn "TODO\|FIXME\|placeholder\|stub" src/ include/ tests/ examples/ || echo "  Clean"
	@echo "=== Line counts ==="
	@wc -l include/*.h src/*.c
	@echo "Total:"
	@cat include/*.h src/*.c | wc -l

.PHONY: verify
verify: clean all test
