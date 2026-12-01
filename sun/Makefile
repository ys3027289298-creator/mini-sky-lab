CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: sun

sun: src/sun.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: sun
	./sun

clean:
	rm -f sun
