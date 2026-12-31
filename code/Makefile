CC = gcc
CFLAGS = -Wall -Wextra -O2
LDLIBS = -lm

CORE = corps.c matrice.c goppa.c cle.c chiffrement.c alea.c

all: test_chiffrement test_chiffrement1 test_chiffrement2 test_chiffrement3 test_irreducibilite

test_chiffrement: test_chiffrement.c $(CORE)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

test_chiffrement1: test_chiffrement1.c $(CORE)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

test_chiffrement2: test_chiffrement2.c $(CORE)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

test_chiffrement3: test_chiffrement3.c $(CORE)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

test_irreducibilite: test_irreducibilite.c polynome.c corps.c alea.c
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

# Optional GMP versions (need libgmp-dev): Rabin test for any degree and
# binary matrices with mpz_t bitset rows. Basic versions stay the default.
test_gmp: test_gmp.c polynome_gmp.c matrice_gmp.c polynome.c $(CORE)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS) -lgmp

test_stern: test_stern.c stern.c $(CORE)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS) -lgmp

test_patterson: test_patterson.c patterson.c stern.c $(CORE)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS) -lgmp

clean:
	rm -f test_chiffrement test_chiffrement1 test_chiffrement2 test_chiffrement3 test_irreducibilite test_gmp test_stern test_patterson

.PHONY: all clean
