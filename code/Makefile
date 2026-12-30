CC = gcc
CFLAGS = -O2 -Wall
LDLIBS = -lm

CORE = corps.c matrice.c goppa.c cle.c chiffrement.c

all: test_chiffrement test_chiffrement1

test_chiffrement: test_chiffrement.c $(CORE)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

test_chiffrement1: test_chiffrement1.c $(CORE)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

clean:
	rm -f test_chiffrement test_chiffrement1

.PHONY: all clean
