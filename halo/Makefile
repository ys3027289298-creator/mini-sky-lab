CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: halo

halo: src/halo.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: halo
	./halo

clean:
	rm -f halo
