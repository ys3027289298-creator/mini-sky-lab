CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: parhelion

parhelion: src/parhelion.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: parhelion
	./parhelion

clean:
	rm -f parhelion
