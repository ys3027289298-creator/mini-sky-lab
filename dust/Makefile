CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: dust

dust: src/dust.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: dust
	./dust

clean:
	rm -f dust
