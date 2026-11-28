CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: mars

mars: src/mars.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: mars
	./mars

clean:
	rm -f mars
