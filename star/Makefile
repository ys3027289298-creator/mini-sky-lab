CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: star

star: src/star.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: star
	./star

clean:
	rm -f star
