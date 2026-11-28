CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: thunder

thunder: src/thunder.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: thunder
	./thunder

clean:
	rm -f thunder
