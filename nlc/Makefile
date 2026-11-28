CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: nlc

nlc: src/nlc.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: nlc
	./nlc

clean:
	rm -f nlc
