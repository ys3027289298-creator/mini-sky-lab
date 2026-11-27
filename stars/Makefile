CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: stars

stars: src/stars.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: stars
	./stars

clean:
	rm -f stars
