CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: silver bench

silver: src/silver.c
	$(CC) $(CFLAGS) $< -o $@ -lm

bench: src/bench.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: silver bench
	./silver
	./bench

clean:
	rm -f silver bench
