CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: exposure

exposure: src/exposure.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: exposure
	./exposure

clean:
	rm -f exposure
