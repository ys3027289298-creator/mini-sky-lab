CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: skybox

skybox: src/skybox.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: skybox
	./skybox

clean:
	rm -f skybox
