CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: cloud

cloud: src/cloud.c
	$(CC) $(CFLAGS) -D_POSIX_C_SOURCE=199309L $< -o $@ -lm

test: cloud
	./cloud

clean:
	rm -f cloud
