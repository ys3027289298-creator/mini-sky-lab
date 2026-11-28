CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: mist

mist: src/mist.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: mist
	./mist

clean:
	rm -f mist
