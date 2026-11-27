CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: altitude

altitude: src/altitude.c src/cie1931.h src/observations.h
	$(CC) $(CFLAGS) src/altitude.c -o $@ -lm

# regenerate the "measured" observations (also rewrites src/observations.h)
data:
	python3 -I tools/gen_observations.py
	python3 -I tools/fit_correction.py

test: altitude
	./altitude

clean:
	rm -f altitude
