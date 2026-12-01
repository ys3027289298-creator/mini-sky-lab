CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: ozone

ozone: src/ozone.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: ozone
	./ozone

clean:
	rm -f ozone
