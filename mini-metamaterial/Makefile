# mini-metamaterial Makefile
# Metamaterial Physics — C Implementation
#
# Targets:
#   make          — build all examples
#   make test     — build and run tests
#   make examples — build examples
#   make clean    — remove build artifacts

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -Wno-unused-parameter -Wno-unused-variable -Wno-unused-but-set-variable
LDFLAGS  = -lm

# Directories
SRCDIR   = src
INCDIR   = include
TESTDIR  = tests
EXAMDIR  = examples
BUILDDIR = build

# Source files
SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)

# Test files
TEST_SRC = $(TESTDIR)/test_metamaterial.c
TEST_BIN = $(BUILDDIR)/test_metamaterial

# Example files
EXAMPLES = $(BUILDDIR)/example_cloak \
           $(BUILDDIR)/example_retrieval \
           $(BUILDDIR)/example_metalens

.PHONY: all test examples clean check-lines

all: examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

# Object compilation
$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

# Test binary
$(TEST_BIN): $(OBJS) $(TEST_SRC) | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) -o $@ $(TEST_SRC) $(OBJS) $(LDFLAGS)

# Example: Cloak
$(BUILDDIR)/example_cloak: $(OBJS) $(EXAMDIR)/example_cloak.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) -o $@ $(EXAMDIR)/example_cloak.c $(OBJS) $(LDFLAGS)

# Example: Retrieval
$(BUILDDIR)/example_retrieval: $(OBJS) $(EXAMDIR)/example_retrieval.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) -o $@ $(EXAMDIR)/example_retrieval.c $(OBJS) $(LDFLAGS)

# Example: Metalens
$(BUILDDIR)/example_metalens: $(OBJS) $(EXAMDIR)/example_metalens.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) -o $@ $(EXAMDIR)/example_metalens.c $(OBJS) $(LDFLAGS)

# Build all examples
examples: $(EXAMPLES)

# Run tests
test: $(TEST_BIN)
	@echo "Running metamaterial test suite..."
	@$(TEST_BIN)
	@echo ""
	@echo "All tests completed."

# Run examples
run-examples: examples
	@echo "=== Example 1: Cloak ==="
	@$(BUILDDIR)/example_cloak
	@echo ""
	@echo "=== Example 2: Parameter Retrieval ==="
	@$(BUILDDIR)/example_retrieval
	@echo ""
	@echo "=== Example 3: Metalens Design ==="
	@$(BUILDDIR)/example_metalens

# Check line counts
check-lines:
	@echo "include/ lines: $$(find include -name '*.h' -exec cat {} + | wc -l)"
	@echo "src/ lines:     $$(find src -name '*.c' -exec cat {} + | wc -l)"
	@echo "Total lines:    $$(find include src -name '*.h' -o -name '*.c' | xargs cat | wc -l)"

# Filler detection (SKILL.md §10.1)
safety-scan:
	@echo "=== Filler Detection ==="
	@echo "Checking _fn[0-9] patterns..."
	@grep -rn "_fn[0-9]" src/ include/ tests/ || echo "  None found (good)"
	@echo "Checking _aux[0-9] patterns..."
	@grep -rn "_aux[0-9]" src/ include/ tests/ || echo "  None found (good)"
	@echo "Checking _ext[0-9] patterns..."
	@grep -rn "_ext[0-9]" src/ include/ tests/ || echo "  None found (good)"
	@echo "Checking algorithm variant..."
	@grep -rn "algorithm variant" src/ include/ || echo "  None found (good)"
	@echo "Checking auxiliary function..."
	@grep -rn "auxiliary function" src/ include/ || echo "  None found (good)"
	@echo "Checking extension point..."
	@grep -rn "extension point" src/ include/ || echo "  None found (good)"
	@echo "=== Stub Detection ==="
	@echo "Files smaller than 200 bytes:"
	@find . -name "*.c" -size -200c -exec echo "  SUSPECT: {}" \;
	@echo "=== Safety scan complete ==="

clean:
	rm -rf $(BUILDDIR)

# Help
help:
	@echo "mini-metamaterial build system"
	@echo ""
	@echo "  make            Build all examples"
	@echo "  make test       Build and run test suite"
	@echo "  make examples   Build examples"
	@echo "  make run-examples  Build and run all examples"
	@echo "  make check-lines   Count source lines"
	@echo "  make safety-scan   Run filler/stub detection"
	@echo "  make clean      Remove build artifacts"
	@echo "  make help       Show this help"
