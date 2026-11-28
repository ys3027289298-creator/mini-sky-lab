CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: rainbow

rainbow: src/rainbow.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: rainbow
	./rainbow

clean:
	rm -f rainbow
