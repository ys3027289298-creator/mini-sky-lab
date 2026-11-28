CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: daynight

daynight: src/daynight.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: daynight
	./daynight

clean:
	rm -f daynight
