CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: horizon

horizon: src/horizon.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: horizon
	./horizon

clean:
	rm -f horizon
