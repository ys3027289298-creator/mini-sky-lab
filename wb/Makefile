CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: wb

wb: src/wb.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: wb
	./wb

clean:
	rm -f wb
