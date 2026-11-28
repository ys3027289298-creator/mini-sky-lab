CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: eclipse

eclipse: src/eclipse.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: eclipse
	./eclipse

clean:
	rm -f eclipse
