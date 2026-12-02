CC ?= gcc
CFLAGS = -O3 -march=native -std=c11 -Wall -Wextra

all: build/erdos945_sieve build/erdos945_sieve.so build/prime_gap_kernel.so

build:
	mkdir -p build

build/erdos945_sieve: src/erdos945_sieve.c | build
	$(CC) $(CFLAGS) -DERDOS945_CLI src/erdos945_sieve.c -o $@ -lm -lpthread

build/erdos945_sieve.so: src/erdos945_sieve.c | build
	$(CC) $(CFLAGS) -shared -fPIC src/erdos945_sieve.c -o $@ -lm -lpthread

build/prime_gap_kernel.so: src/prime_gap_kernel.c | build
	$(CC) $(CFLAGS) -shared -fPIC src/prime_gap_kernel.c -o $@ -lm

clean:
	rm -rf build
