CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: moon

moon: src/moon.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: moon
	./moon

clean:
	rm -f moon
