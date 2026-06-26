# Makefile for mini-complex-systems
# Complex systems: nonlinear dynamics, networks, SOC, synchronization, CA
#
# Reference: Santa Fe Institute / Strogatz / Barabasi / Wolfram

CC = gcc
CFLAGS = -std=c99 -Wall -Wextra -O2 -g -D_GNU_SOURCE
LDFLAGS = -lm
EXEEXT = .exe

INCDIR = include
SRCDIR = src
TSTDIR = tests
EXADIR = examples

# Header files
HEADERS = $(INCDIR)/complex_systems.h \
          $(INCDIR)/nonlinear_dynamics.h \
          $(INCDIR)/networks.h \
          $(INCDIR)/statistical_physics.h \
          $(INCDIR)/synchronization.h \
          $(INCDIR)/cellular_automata.h

# Source files
SOURCES = $(SRCDIR)/complex_systems.c \
          $(SRCDIR)/nonlinear_dynamics.c \
          $(SRCDIR)/networks.c \
          $(SRCDIR)/statistical_physics.c \
          $(SRCDIR)/synchronization.c \
          $(SRCDIR)/cellular_automata.c

# Object files
OBJECTS = $(SOURCES:.c=.o)

# Test names (without extension)
TEST_NAMES = test_nonlinear_dynamics test_networks \
             test_statistical_physics test_synchronization_ca
# Test programs (with extension)
TESTS = $(addsuffix $(EXEEXT), $(addprefix $(TSTDIR)/, $(TEST_NAMES)))

# Example names
EX_NAMES = bifurcation_diagram sandpile_demo epidemic_spread
# Example programs (with extension)
EXAMPLES = $(addsuffix $(EXEEXT), $(addprefix $(EXADIR)/, $(EX_NAMES)))

# ============================================================
# Default target
# ============================================================
.PHONY: all
all: $(TESTS) $(EXAMPLES)
	@echo "=== mini-complex-systems: build complete ==="

# ============================================================
# Library objects
# ============================================================
$(SRCDIR)/%.o: $(SRCDIR)/%.c $(HEADERS)
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

# ============================================================
# Tests
# ============================================================
$(TSTDIR)/%$(EXEEXT): $(TSTDIR)/%.c $(OBJECTS)
	$(CC) $(CFLAGS) -I$(INCDIR) $< $(OBJECTS) $(LDFLAGS) -o $@

# ============================================================
# Examples
# ============================================================
$(EXADIR)/%$(EXEEXT): $(EXADIR)/%.c $(OBJECTS)
	$(CC) $(CFLAGS) -I$(INCDIR) $< $(OBJECTS) $(LDFLAGS) -o $@

# ============================================================
# Test runner
# ============================================================
.PHONY: test
test: $(TESTS)
	@echo "=== Running all tests ==="
	@$(TSTDIR)/test_nonlinear_dynamics$(EXEEXT) || exit 1
	@echo ""
	@$(TSTDIR)/test_networks$(EXEEXT) || exit 1
	@echo ""
	@$(TSTDIR)/test_statistical_physics$(EXEEXT) || exit 1
	@echo ""
	@$(TSTDIR)/test_synchronization_ca$(EXEEXT) || exit 1
	@echo ""
	@echo "=== All tests complete ==="

# ============================================================
# Clean
# ============================================================
.PHONY: clean
clean:
	rm -f $(OBJECTS)
	rm -f $(TESTS) $(EXAMPLES)
	rm -f $(TSTDIR)/*.exe $(EXADIR)/*.exe
	find . -name "*.o" -delete

# ============================================================
# Info
# ============================================================
.PHONY: info
info:
	@echo "mini-complex-systems v1.0.0"
	@echo "Headers: $(HEADERS)"
	@echo "Sources: $(SOURCES)"
	@wc -l $(HEADERS) $(SOURCES)
