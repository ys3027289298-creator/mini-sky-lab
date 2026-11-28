CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: crepus

crepus: src/crepus.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: crepus
	./crepus

bench: crepus
	./crepus --bench

clean:
	rm -f crepus
