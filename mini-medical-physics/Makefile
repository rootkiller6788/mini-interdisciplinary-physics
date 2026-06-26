# Makefile — mini-medical-physics
# Builds medical physics C library and test suite.
#
# Usage:
#   make          — build library and tests
#   make test     — build and run tests
#   make examples — build examples
#   make clean    — remove build artifacts

CC       = gcc
CFLAGS   = -std=c99 -Wall -Wextra -Wno-unused-parameter -Wno-unused-variable -O2 -g -Iinclude
LDFLAGS  = -lm

SRCDIR   = src
INCDIR   = include
TESTDIR  = tests
EXDIR    = examples
BUILDDIR = build

SRCS     = $(wildcard $(SRCDIR)/*.c)
OBJS     = $(patsubst $(SRCDIR)/%.c,$(BUILDDIR)/%.o,$(SRCS))
TESTS    = $(wildcard $(TESTDIR)/test_*.c)
TESTBINS = $(patsubst $(TESTDIR)/%.c,$(BUILDDIR)/%,$(TESTS))
EXAMPLES = $(wildcard $(EXDIR)/example_*.c)
EXBINS   = $(patsubst $(EXDIR)/%.c,$(BUILDDIR)/%,$(EXAMPLES))

.PHONY: all lib test examples clean

all: lib test

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILDDIR)/test_%: $(TESTDIR)/test_%.c $(OBJS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

$(BUILDDIR)/example_%: $(EXDIR)/example_%.c $(OBJS) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

lib: $(OBJS)

test: $(TESTBINS)
	@for t in $(TESTBINS); do echo "Running $$t..."; ./$$t || exit 1; done
	@echo "All tests passed."

examples: $(EXBINS)
	@for e in $(EXBINS); do echo "--- $$e ---"; ./$$e || exit 1; done

clean:
	rm -rf $(BUILDDIR)
