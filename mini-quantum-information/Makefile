# Makefile for mini-quantum-information
# C implementation of quantum information theory concepts
# Reference: Nielsen & Chuang, Preskill, MIT 8.371

CC      = gcc
CFLAGS  = -std=c99 -Wall -O2 -Iinclude -Wno-unused-variable -Wno-unused-parameter -Wno-unused-but-set-variable -Wno-missing-braces
LDFLAGS = -lm
AR      = ar

SRCDIR  = src
INCDIR  = include
TSTDIR  = tests
EXADIR  = examples
BLDDIR  = build

SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(SRCS:$(SRCDIR)/%.c=$(BLDDIR)/%.o)
TEST_SRCS = $(wildcard $(TSTDIR)/*.c)
TEST_BINS = $(TEST_SRCS:$(TSTDIR)/%.c=$(BLDDIR)/%_test)
EXAMPLE_SRCS = $(wildcard $(EXADIR)/*.c)
EXAMPLE_BINS = $(EXAMPLE_SRCS:$(EXADIR)/%.c=$(BLDDIR)/%)

LIB = $(BLDDIR)/libquantuminfo.a

.PHONY: all clean test examples

all: $(LIB)

$(BLDDIR):
	mkdir -p $(BLDDIR)

$(BLDDIR)/%.o: $(SRCDIR)/%.c | $(BLDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

# Tests
$(BLDDIR)/%_test: $(TSTDIR)/%.c $(LIB) | $(BLDDIR)
	$(CC) $(CFLAGS) $< -L$(BLDDIR) -lquantuminfo $(LDFLAGS) -o $@

test: $(TEST_BINS)
	@for t in $(TEST_BINS); do echo "Running $$t..."; $$t || exit 1; done
	@echo "All tests passed."

# Examples
$(BLDDIR)/%: $(EXADIR)/%.c $(LIB) | $(BLDDIR)
	$(CC) $(CFLAGS) $< -L$(BLDDIR) -lquantuminfo $(LDFLAGS) -o $@

examples: $(EXAMPLE_BINS)

# Clean
clean:
	rm -rf $(BLDDIR)

# Quick standalone compile (without lib)
quick: $(SRCS)
	$(CC) $(CFLAGS) $(SRCS) -o $(BLDDIR)/quantum_info_demo $(LDFLAGS)
