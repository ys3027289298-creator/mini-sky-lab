CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: aerial

aerial: src/aerial.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: aerial
	./aerial

clean:
	rm -f aerial
