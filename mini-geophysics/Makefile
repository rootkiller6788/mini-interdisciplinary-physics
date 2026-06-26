# Makefile ? mini-geophysics
CC      := gcc
CFLAGS  := -std=c99 -Wall -Wextra -O2 -I./include
LDFLAGS := -lm

SRC     := $(wildcard src/*.c)
OBJ     := $(SRC:.c=.o)
TEST_SRC := tests/test_geophysics.c
TEST_BIN := build/test_geophysics
EXAMPLES_SRC := $(wildcard examples/*.c)
EXAMPLES_BIN := $(EXAMPLES_SRC:examples/%.c=build/%)

.PHONY: all clean test examples

all: build/libgeophysics.a $(TEST_BIN) $(EXAMPLES_BIN)

build:
	mkdir -p build

src/%.o: src/%.c | build
	$(CC) $(CFLAGS) -c $< -o $@

build/libgeophysics.a: $(OBJ) | build
	ar rcs $@ $(OBJ)

$(TEST_BIN): $(OBJ) $(TEST_SRC) | build
	$(CC) $(CFLAGS) -o $@ $(TEST_SRC) $(OBJ) $(LDFLAGS)

build/%: examples/%.c $(OBJ) | build
	$(CC) $(CFLAGS) -o $@ $< $(OBJ) $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

examples: $(EXAMPLES_BIN)

clean:
	rm -rf build src/*.o
