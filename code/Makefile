CC = gcc
CFLAGS = -Wall -O2
LDLIBS = -lm

CORE = corps.c matrice.c goppa.c cle.c chiffrement.c

all: test_chiffrement test_chiffrement1 test_chiffrement2 test_chiffrement3 test_irreducibilite

test_chiffrement: test_chiffrement.c $(CORE)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

test_chiffrement1: test_chiffrement1.c $(CORE)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

test_chiffrement2: test_chiffrement2.c $(CORE)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

test_chiffrement3: test_chiffrement3.c $(CORE)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

test_irreducibilite: test_irreducibilite.c polynome.c corps.c
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

clean:
	rm -f test_chiffrement test_chiffrement1 test_chiffrement2 test_chiffrement3 test_irreducibilite

.PHONY: all clean
