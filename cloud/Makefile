CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: cloud

cloud: src/cloud.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: cloud
	./cloud

clean:
	rm -f cloud
