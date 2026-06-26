# mini-climate-physics Makefile
# Builds the C library, tests, and examples

CC = gcc
CFLAGS = -std=c99 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm
AR = ar
ARFLAGS = rcs

SRCDIR = src
INCDIR = include
TESTDIR = tests
EXAMPLEDIR = examples
BUILDDIR = build

# Source files
SRCS = $(wildcard $(SRCDIR)/*.c)
# Filter out test and example files from src
LIB_SRCS = $(filter-out $(SRCDIR)/test_%,$(SRCS))
LIB_SRCS := $(filter-out $(SRCDIR)/example_%,$(LIB_SRCS))
OBJS = $(LIB_SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)
LIB = $(BUILDDIR)/libclimate_physics.a

# Test files
TEST_SRCS = $(wildcard $(TESTDIR)/*.c)
TEST_BINS = $(TEST_SRCS:$(TESTDIR)/%.c=$(BUILDDIR)/%)

# Example files
EXAMPLE_SRCS = $(wildcard $(EXAMPLEDIR)/*.c)
EXAMPLE_BINS = $(EXAMPLE_SRCS:$(EXAMPLEDIR)/%.c=$(BUILDDIR)/example_%)

.PHONY: all clean test examples check

all: $(LIB)

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(LIB): $(OBJS) | $(BUILDDIR)
	$(AR) $(ARFLAGS) $@ $^

# Compile and run all tests
$(BUILDDIR)/%: $(TESTDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lclimate_physics $(LDFLAGS) -o $@

$(BUILDDIR)/example_%: $(EXAMPLEDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lclimate_physics $(LDFLAGS) -o $@

test: $(TEST_BINS)
	@echo "=== Running Tests ==="
	@passed=0; failed=0; 	for t in $(TEST_BINS); do 		echo "Running $$t..."; 		if ./$$t; then passed=$$((passed+1)); 		else failed=$$((failed+1)); fi; 	done; 	echo "=== $$passed passed, $$failed failed ==="; 	[ $$failed -eq 0 ]

examples: $(EXAMPLE_BINS)
	@echo "=== Running Examples ==="
	@for e in $(EXAMPLE_BINS); do 		echo "=== $$e ==="; ./$$e; 	done

check: test examples
	@echo "=== All checks passed ==="

clean:
	rm -rf $(BUILDDIR)

# Quick compile check (no linking)
compile-check:
	@for f in $(LIB_SRCS); do 		echo "Checking $$f..."; 		$(CC) $(CFLAGS) -c $$f -o /dev/null || exit 1; 	done
	@echo "All files compile successfully."
