# McEliece Implementation (C)

This directory contains the C implementation of the project. The
original part, written by Yijie Zheng, covers the encryption side
(Section 4.1 and the encryption tests of Section 5.1 of the report);
decryption, the attack and the remaining pieces were completed on
2027-01-01 (see below). It implements, from scratch:

- arithmetic in the finite field $\mathbb{F}_{2^m}$, represented with
  logarithm/exponential tables built from a primitive polynomial;
- binary Goppa code construction: Goppa polynomial, locator list,
  parity-check matrix and its conversion to a generator matrix;
- McEliece key generation: random invertible scrambling matrix $S$,
  permutation matrix $P$, and public key $\widetilde{G} = SGP$;
- encryption $c = m\widetilde{G} \oplus e$ with a random error vector
  $e$ of Hamming weight $t$.

Decryption (Patterson's algorithm) and Stern's attack are discussed in
the report but were not part of the original code; both were added on
2027-01-01 (`stern.c`, `patterson.c`). The original `H_prime`
multiplied by $g(l_i)$ instead of dividing and truncated entries to
$m-1$ bits; both were fixed on 2027-01-01, together with secure
randomness (`alea.c`, replacing `rand()`/`srand(time(NULL))`) and the
`div_pol` / `inverse_element_pol` stubs in `polynome.c`. `dechiffrement.c` only contains
a partial helper for inverting the permutation matrix, and
`polynome.c` contains polynomial operations used while working on
irreducibility testing. Its `estIrreductible` was originally a stub;
a complete Rabin test over $\mathbb{F}_2[x]$ was added on 2027-01-01
(see `test_irreducibilite.c`), together with memory-management fixes
throughout the code.

## Files

| File | Contents |
|---|---|
| `corps.c` / `corps.h` | Finite field $\mathbb{F}_{2^m}$: primitive polynomials, log/exp tables, multiplication and inverse |
| `matrice.c` / `matrice.h` | Binary matrices and vectors: products, transpose, inverse, display |
| `goppa.c` / `goppa.h` | Goppa polynomial and locator list generation, polynomial evaluation |
| `cle.c` / `cle.h` | Key generation: parity-check matrix, generator matrix, $S$, $P$, public key |
| `chiffrement.c` / `chiffrement.h` | Error vector generation and encryption |
| `alea.c` / `alea.h` | Secure randomness (`getrandom(2)` / `/dev/urandom`, rejection sampling), added 2027-01-01 |
| `polynome.c` / `polynome.h` | Polynomial operations; Rabin irreducibility test over $\mathbb{F}_2[x]$ (completed 2027-01-01) |
| `test_irreducibilite.c` | Irreducibility tests: known cases, primitive-polynomial table, exhaustive check to degree 10 |
| `polynome_gmp.c` / `.h` | Rabin test with GMP (`mpz_t` polynomials, any degree), added 2027-01-01 |
| `matrice_gmp.c` / `.h` | Binary matrices with GMP bitset rows (`mpz_t` per row), added 2027-01-01 |
| `test_gmp.c` | GMP tests vs the basic versions, large-degree and large-matrix cases (needs `-lgmp`) |
| `stern.c` / `stern.h` | Stern's information set decoding attack with GMP bitsets, added 2027-01-01 (the original implementation did not produce a result) |
| `test_stern.c` | End-to-end attack test: recovers the error and the message for the three smaller parameter sets |
| `patterson.c` / `patterson.h` | Patterson decoding for binary Goppa codes (corrected Goppa construction), added 2027-01-01 |
| `test_patterson.c` | Full McEliece round trip: key generation, encryption, Patterson decryption |
| `dechiffrement.c` / `dechiffrement.h` | Partial decryption helper (permutation matrix inverse) |
| `test_chiffrement.c` | Encryption test, parameters $(n, m, t) = (50, 6, 8)$ |
| `test_chiffrement1.c` | Encryption test, parameters $(n, m, t) = (150, 8, 10)$ |
| `test_chiffrement2.c` | Encryption test, parameters $(n, m, t) = (300, 10, 20)$ |
| `test_chiffrement3.c` | Encryption test, parameters $(n, m, t) = (400, 12, 22)$ (key generation about 3 s in the basic version) |

## Build and run

```sh
make
./test_chiffrement
./test_chiffrement1
make test_gmp       # optional, needs libgmp-dev
./test_gmp
make test_stern     # Stern attack (needs libgmp-dev)
./test_stern
make test_patterson # full round trip with Patterson decryption
./test_patterson
```

Each test generates a key pair, encrypts a random message and prints the
Goppa polynomial, the message, the error and the ciphertext, together
with the key-generation and encryption times, in English. Parameters
are set by the `N`, `m` and `t` macros at the top of each test file.
Full outputs of a complete test run are recorded in
[`../docs/mceliece-end-to-end.md`](../docs/mceliece-end-to-end.md).
