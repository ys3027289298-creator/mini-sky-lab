CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: lightning

lightning: src/lightning.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: lightning
	./lightning

clean:
	rm -f lightning
