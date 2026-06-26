# Makefile for mini-physics-history-methodology
# Physics History & Scientific Methodology
#
# Usage:
#   make          - compile everything
#   make test     - compile and run all tests
#   make examples - compile all examples
#   make clean    - remove binaries

CC      = gcc
CFLAGS  = -std=c99 -Wall -Wextra -pedantic -O2 -Iinclude
LDFLAGS = -lm

SRC_DIR = src
TEST_DIR = tests
EXAMPLE_DIR = examples
BUILD_DIR = build

SRCS = $(wildcard $(SRC_DIR)/*.c)
OBJS = $(SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
TESTS = $(wildcard $(TEST_DIR)/*.c)
EXAMPLES = $(wildcard $(EXAMPLE_DIR)/*.c)
TEST_BINS = $(TESTS:$(TEST_DIR)/%.c=$(BUILD_DIR)/test_%)
EXAMPLE_BINS = $(EXAMPLES:$(EXAMPLE_DIR)/%.c=$(BUILD_DIR)/example_%)

.PHONY: all test examples clean

all: $(OBJS)
	@echo "All source files compiled."
	@echo "Run 'make test' to run tests or 'make examples' to build examples."

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c include/*.h
	@mkdir -p $(BUILD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILD_DIR)/test_%: $(TEST_DIR)/%.c $(OBJS)
	@mkdir -p $(BUILD_DIR)
	$(CC) $(CFLAGS) $< $(OBJS) $(LDFLAGS) -o $@

$(BUILD_DIR)/example_%: $(EXAMPLE_DIR)/%.c $(OBJS)
	@mkdir -p $(BUILD_DIR)
	$(CC) $(CFLAGS) $< $(OBJS) $(LDFLAGS) -o $@

test: $(TEST_BINS)
	@echo "=== Running Tests ==="
	@for t in $(TEST_BINS); do echo "--- $$(basename $$t) ---"; ./$$t || exit 1; done
	@echo "=== All tests passed ==="

examples: $(EXAMPLE_BINS)
	@echo "=== Running Examples ==="
	@for e in $(EXAMPLE_BINS); do echo "--- $$(basename $$e) ---"; ./$$e; done

clean:
	rm -rf $(BUILD_DIR)
	@echo "Cleaned."

