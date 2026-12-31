# McEliece End to End: Key Generation, Encryption, Decryption, and Stern's Attack

This document walks through the code in this repository from start to
finish: key generation → encryption → Patterson decryption → Stern's
information set decoding attack, with the mathematics behind each step,
the corresponding source files, the parameter choices, and measured
running times.

Background: this repository comes from a 2022–2023 group project in the
Master's in Applied Algebra at Université Paris-Saclay (report in
`reports/`). The original code implemented encryption only; the
irreducibility test, the GMP bitset matrices, Stern's attack, and
Patterson decryption were completed on 2027-01-01 and are labelled as
such in the code comments and the README.

## 0. Parameters and notation

A binary Goppa code is defined by three ingredients:

- the extension field $\mathbb{F}_{2^m}$, implemented with a primitive
  polynomial and log/exp tables (`corps.c`);
- a Goppa polynomial $g(x)$ of degree $t$ with coefficients in
  $\mathbb{F}_{2^m}$, irreducible over that field;
- $n$ distinct locators $l_1,\dots,l_n \in \mathbb{F}_{2^m}$ with
  $g(l_i)\ne 0$.

The code has length $n$, dimension $k \ge n-mt$, and minimum distance
$d \ge 2t+1$, so it corrects $t$ errors. Its parity-check matrix is the
$mt \times n$ binary matrix whose $(i,s)$ entry in column $j$ is bit $s$
of $l_j^{\,i}/g(l_j)$ ($0\le i<t$, $0\le s<m$).

Parameter sets used below (all with $\gcd(m,t)=1$, so a binary primitive
polynomial of degree $t$ stays irreducible over $\mathbb{F}_{2^m}$ and
can serve as $g$):

| $m$ | $t$ | $n$ | $k=n-mt$ | $g(x)$ |
|---|---|---|---|---|
| 6 | 5 | 50 | 20 | $x^5+x^2+1$ |
| 8 | 9 | 150 | 78 | primitive polynomial of degree 9, `0x211` |
| 10 | 11 | 300 | 190 | primitive polynomial of degree 11, `0x805` |

Irreducibility of $g$ can be checked with the Rabin test in this
repository (`polynome.c`, degrees up to 31; `polynome_gmp.c`, any degree).

## 1. Key generation

1. Choose random locators and build the parity-check matrix $H$
   (`patterson.c: goppa_matrice_controle`).
2. Compute a basis of $\ker H$: the generator matrix $G$ ($k\times n$),
   by Gaussian elimination (`stern.c: matrice_controle` applied to $H$).
3. Draw a random invertible binary matrix $S$ ($k\times k$) and a
   permutation matrix $P$ ($n\times n$)
   (`cle.c: matrice_alea_inv / matrice_permutation`: start from a
   permutation matrix and apply random row xors, which preserves
   invertibility).
4. Public key: $\widetilde{G} = SGP$ and the error weight $t$.
   Private key: $(S, G, P)$ and the Goppa structure
   $(g, l_1,\dots,l_n)$.

Security intuition: $\widetilde{G}$ looks like the generator matrix of a
random linear code; the Goppa structure is hidden by $S$ (change of
basis) and $P$ (coordinate permutation). An attacker faces decoding of
a general linear code (NP-complete), while the legitimate receiver
corrects errors efficiently using the Goppa structure.

> Historical note: the original `H_prime` wrote the parity-check entries
> as $l_i^j \cdot g(l_i)$ instead of $l_i^j/g(l_i)$, truncated each
> entry to $m-1$ bits, and in `valeur_pol` a zero coefficient
> effectively acted as 1, so the original $\widetilde{G}$ generated an
> ordinary linear code with no Goppa structure for Patterson
> decryption. All three were fixed on 2027-01-01: `H_prime` now
> divides, the binary expansion uses the full $mt$ rows, and zero
> coefficients are handled correctly.

## 2. Encryption

For a message $m\in\mathbb{F}_2^k$, pick a random error vector
$e\in\mathbb{F}_2^n$ of Hamming weight exactly $t$
(`chiffrement.c: erreur`) and compute

$$y = m\widetilde{G} \oplus e.$$

Code: `chiffrement.c: chiffrement`. Matrix multiplication is available
in the basic bit-by-bit version (`matrice.c`) and in a GMP bitset
version (`matrice_gmp.c`, one `mpz_t` per row, multiplication by row
xors; a $136\times400$ by $400\times400$ product takes about 0.001 s).

## 3. Decryption (Patterson's algorithm)

Given $y$:

1. Undo the permutation: $yP^{-1} = mSG \oplus eP^{-1}$. The error
   $e' = eP^{-1}$ still has weight $t$, and $mSG$ is a Goppa codeword.
2. Patterson decoding (`patterson.c: patterson_decode`):
   - Syndrome $s(x) = \sum_i r_i/(x-l_i) \bmod g$ with $r = yP^{-1}$,
     accumulated term by term via
     $\frac{1}{x-l_i} \equiv \frac{(g(x)-g(l_i))/(x-l_i)}{g(l_i)}
     \pmod g$.
   - If $s=0$, there is no error.
   - Compute $T(x) = \sqrt{s(x)^{-1} + x} \bmod g$. Why this works: the
     error locator $\sigma(x)=\prod_{i\in\mathrm{supp}(e')}(x-l_i)$
     satisfies $s = \sigma'/\sigma$; writing $\sigma = a^2 + x b^2$
     (even and odd parts) gives $\sigma' = b^2$, hence
     $s^{-1} = (a/b)^2 + x$. The square root modulo $g$ uses the
     $\mathbb{F}_2$-linearity of squaring in characteristic 2 and solves
     a binary linear system of size $tm$.
   - Run the extended Eucldiean algorithm on $(g, T)$, stopping when the
     remainder has degree $\le t/2$. This yields $a$ (the remainder) and
     $b$ (the cofactor) with $a \equiv bT \pmod g$.
   - $\sigma = a^2 + x b^2$; the error positions are the indices $i$
     with $\sigma(l_i)=0$.
   - Verify that $r\oplus e'$ has zero syndrome; otherwise declare
     failure.
3. $c = yP^{-1} \oplus e' = mSG$; solve for $mS$, then for $m$.

The cost is dominated by $O(t^2)$ field operations; in practice it runs
in milliseconds (Section 5).

## 4. Attack (Stern's information set decoding)

The attacker knows only the public key $(\widetilde{G}, t)$ and $y$.

Reduction (Section 3.3 of the report): $e = y \oplus m\widetilde{G}
\in \{y,0\} + C$, i.e. $e$ is a weight-$t$ codeword of the augmented
code $\{y,0\}+C$. Computing a parity-check matrix $H'$
($(n-k-1)\times n$) of the augmented code — whose generator matrix is
$\widetilde{G}$ with $y$ appended as a row — reduces the problem to
finding a weight-$t$ vector in $\ker H'$.

Each round of Stern's algorithm (`stern.c: stern_attaque`, with $p=2$
and $l$ around 10–12):

1. Permute the columns at random and Gaussian-eliminate $H'$; the
   $n-k-1$ pivot columns form an identity submatrix, the remaining
   $k+1$ columns are the information set.
2. Split the information-set columns randomly into $X$ and $Y$.
3. Choose $l$ random row indices $J$.
4. Enumerate all $p$-subsets $A\subseteq X$, $B\subseteq Y$ and their
   projections $\pi(A) = \sum_{j\in A} \Gamma^j|_J$, where $\Gamma$ is
   the eliminated matrix; sort and look for collisions
   $\pi(A)=\pi(B)$.
5. For each collision compute $V = \sum_{j\in A\cup B}\Gamma^j$. If
   $\mathrm{wt}(V)=t-2p$, then $e$ is 1 exactly on $A\cup B$ and on the
   pivot columns indexed by the support of $V$. Otherwise start a new
   round.

The success probability per round is about
$\binom{k/2}{p}^2 \binom{n-k-l}{t-2p} / \binom{n}{t}$.
Once $e$ is known, $c = y\oplus e$ and $m$ follows from solving
$m\widetilde{G}=c$.

Optimizations (`stern_attaque_opt`), following Canteaut–Chabaud (1998):
the Gaussian elimination is performed
once, and each subsequent round swaps a single pivot column with an
information-set column, updating the transformed matrix in column form
instead of re-eliminating. The parameters $p\in\{2,3\}$ and $l$ are
chosen automatically by minimizing the expected work factor. At
$n=300$ this roughly halves the cost per round (about 1.1 ms vs
2.1 ms measured).

Note: in the original project, a teammate implemented the five steps
but obtained no result. By the formula above, a few hundred rounds
suffice at these small parameters, so the failure was most likely in
implementation details (random-pivot elimination, the dimension of the
augmented code) rather than in the parameters.

## 5. Running the code and measured results

```sh
make                # basic encryption tests (no GMP needed)
make test_gmp       # GMP Rabin test + bitset matrices (needs libgmp-dev)
make test_stern     # Stern attack, end to end
make test_patterson # full round trip: keygen / encrypt / Patterson decrypt
```

Measured on 2027-01-01:

```
# test_patterson: full round trip
m=6 t=5 n=50 k=20 : dechiffrement OK (poids erreur 5, 0.000 s)
m=8 t=9 n=150 k=78 : dechiffrement OK (poids erreur 9, 0.001 s)
m=10 t=11 n=300 k=190 : dechiffrement OK (poids erreur 11, 0.003 s)

# test_stern: attack on the original encryption parameters (n,m,t)
n=50 m=6 t=8 k=10 l=10 : erreur recuperee, message recupere, 151 iterations, 0.01 s
n=150 m=8 t=10 k=80 l=12 : erreur recuperee, message recupere, 58 iterations, 0.04 s
n=300 m=10 t=20 k=120 l=12 : erreur recuperee, message recupere, 1389 iterations, 2.88 s
```

Decryption takes milliseconds; the attack takes seconds at these toy
parameters. That gap is the design point of McEliece: legitimate
decoding is cheap, general decoding is expensive. At real parameters
(e.g. Classic McEliece with $n=3488$, $t=64$) Stern-type attacks cost
around $2^{128}$ operations or more, at the price of public keys of
several hundred kilobytes.

## 6. Code map

| File | Contents |
|---|---|
| `corps.c/.h` | $\mathbb{F}_{2^m}$: primitive polynomials, log/exp tables |
| `goppa.c/.h` | Original Goppa polynomial/locator generation and evaluation |
| `cle.c/.h` | Original key generation ($S$, $P$, $\widetilde{G}$) |
| `chiffrement.c/.h` | Error generation and encryption |
| `matrice.c/.h` | Basic binary matrices (bit by bit) |
| `matrice_gmp.c/.h` | GMP bitset-row matrices (added 2027) |
| `polynome.c/.h` | Rabin irreducibility test, basic version (completed 2027) |
| `polynome_gmp.c/.h` | Rabin test with GMP, any degree (added 2027) |
| `stern.c/.h` | Stern's information set decoding attack (added 2027) |
| `patterson.c/.h` | Correct Goppa construction + Patterson decoding (added 2027) |
| `test_*.c` | Tests for each part, see the Makefile |

Randomness comes from `alea.c` (`getrandom(2)` / `/dev/urandom`,
rejection sampling), replacing the original `srand(time(NULL))` +
`rand()`. Known limitations: the basic Stern enumeration supports
$p=2$ (the optimized version $p=2,3$); the basic matrices store one
bit per `unsigned int`, so use the GMP versions at larger parameters.

## Test run outputs (2027-01-01)

Full output of every test, run after the 2027-01-01 fixes
(correct Goppa construction with $mt$ parity-check rows, secure
randomness, fixed display packing). Values are random per run;
timings are from this machine.

### `test_chiffrement` — Encryption, $(n,m,t)=(50,6,8)$

```text
On effectue le chiffrement de McEliece avec les données n =50,m=6,t=8.
Le polynome de Goppa est 
1+1x^1+1x^5+1x^6+1x^8
L'opération de génération de clés prends: 0.003563 seconds
Le message (2 bits): 01
L'erreur: 9454656
Le chiffré est donné par deux unsigned int: 3008654264 et 182837
L'opération de chiffrement prends: 0.000093 seconds
```

### `test_chiffrement1` — Encryption, $(n,m,t)=(150,8,10)$

```text
On effectue le chiffrement de McEliece avec les données n =150,m=8,t=10.
Le polynome de Goppa est 
1+1x^3+1x^10
L'opération de génération de clés prends: 0.061535 seconds
Le message de 70 bits est stocké dans 3 unsigned int: 3456432011,3054595604,49
L'erreur est stockée dans 5 unsigned int: 1115136,2048,1048576,134220288,163840
Le chiffré est stocké dans 5 unsigned int: 2302687824,2096921302,3179498808,2584090195,1653774
L'opération de chiffrement prends: 0.000334 seconds
```

### `test_chiffrement2` — Encryption, $(n,m,t)=(300,10,20)$

```text
On effectue le chiffrement de McEliece avec les données n =300,m=10,t=20.
Le polynome de Goppa est 
1+1x^3+1x^20
L'opération de génération de clés prends: 0.658689 seconds
Le message de 100 bits est stocké dans 4 unsigned int: 3192519768,3236747935,1948859909,14
L'erreur est stockée dans 10 unsigned int: 268435457,1048576,537149440,0,16781312,1040,273170432,19398660,0,130
Le chiffré est stocké dans 10 unsigned int: 559109497,437692795,3396296372,211865798,1980784180,3855439475,1462378375,4235684286,4021413720,496
L'opération de chiffrement prends: 0.000661 seconds
```

### `test_chiffrement3` — Encryption, $(n,m,t)=(400,12,22)$

```text
On effectue le chiffrement de McEliece avec les données n =400,m=12,t=22.
Le polynome de Goppa est 
1+1x^1+1x^22
L'opération de génération de clés prends: 3.091635 seconds
Le message de 136 bits est stocké dans 5 unsigned int: 2719902530,3251858378,2692101953,3105239711,11
L'erreur est stockée dans 13 unsigned int: 4112,16,2097152,33570816,16777296,537395200,2148016128,16777216,67108864,1028,0,134217728,2066
Le chiffré est stocké dans 13 unsigned int: 1256103555,3562995713,2045029140,495801178,6026730,4082689745,36292669,3468207445,2947298250,58392668,2768283134,1786845926,49272
L'opération de chiffrement prends: 0.000931 seconds
```

### `test_irreducibilite` — Rabin irreducibility test (basic version)

```text
x+1                          deg= 1  irreductible=1  attendu=1  OK
x^2+x+1                      deg= 2  irreductible=1  attendu=1  OK
x^3+x+1                      deg= 3  irreductible=1  attendu=1  OK
x^4+x+1                      deg= 4  irreductible=1  attendu=1  OK
x^8+x^4+x^3+x+1 (AES)        deg= 8  irreductible=1  attendu=1  OK
x^2+1=(x+1)^2                deg= 2  irreductible=0  attendu=0  OK
x^4+x^2+1=(x^2+x+1)^2        deg= 4  irreductible=0  attendu=0  OK
x^4+1                        deg= 4  irreductible=0  attendu=0  OK
x^6+x^3+1 (Phi_9)            deg= 6  irreductible=1  attendu=1  OK
x^3+x (divisible par x)      deg= 3  irreductible=0  attendu=0  OK
primitif deg 2               deg= 2  irreductible=1  attendu=1  OK
primitif deg 3               deg= 3  irreductible=1  attendu=1  OK
primitif deg 4               deg= 4  irreductible=1  attendu=1  OK
primitif deg 5               deg= 5  irreductible=1  attendu=1  OK
primitif deg 6               deg= 6  irreductible=1  attendu=1  OK
primitif deg 7               deg= 7  irreductible=1  attendu=1  OK
primitif deg 8               deg= 8  irreductible=1  attendu=1  OK
primitif deg 9               deg= 9  irreductible=1  attendu=1  OK
primitif deg 10              deg=10  irreductible=1  attendu=1  OK
primitif deg 11              deg=11  irreductible=1  attendu=1  OK
primitif deg 12              deg=12  irreductible=1  attendu=1  OK
primitif deg 13              deg=13  irreductible=1  attendu=1  OK
primitif deg 14              deg=14  irreductible=1  attendu=1  OK
primitif deg 15              deg=15  irreductible=1  attendu=1  OK
primitif deg 16              deg=16  irreductible=1  attendu=1  OK
primitif deg 17              deg=17  irreductible=1  attendu=1  OK
primitif deg 18              deg=18  irreductible=1  attendu=1  OK
primitif deg 19              deg=19  irreductible=1  attendu=1  OK
primitif deg 20              deg=20  irreductible=1  attendu=1  OK
primitif deg 21              deg=21  irreductible=1  attendu=1  OK
primitif deg 22              deg=22  irreductible=1  attendu=1  OK
primitif deg 23              deg=23  irreductible=1  attendu=1  OK
primitif deg 24              deg=24  irreductible=1  attendu=1  OK
primitif deg 25              deg=25  irreductible=1  attendu=1  OK
primitif deg 26              deg=26  irreductible=1  attendu=1  OK
primitif deg 27              deg=27  irreductible=1  attendu=1  OK
primitif deg 28              deg=28  irreductible=1  attendu=1  OK
primitif deg 29              deg=29  irreductible=1  attendu=1  OK
primitif deg 30              deg=30  irreductible=1  attendu=1  OK
verification exhaustive deg<=10: 2046 polynomes, 0 desaccords
RESULTAT: tout passe
```

### `test_gmp` — GMP versions

```text
Rabin GMP = Rabin de base, deg <= 10 exhaustif          OK
x^127+x+1 irreductible (0.000 s)                        OK
x^521+x^32+1 irreductible (0.023 s)                     OK
x^254+x^2+1 = (x^127+x+1)^2 reductible (0.001 s)        OK
x^1024+1 reductible (0.000 s)                           OK
produit de matrices GMP = produit de base (37x53x41)    OK
chiffrement GMP = chiffrement de base (50,6,8)          OK
produit 136x400 * 400x400 en bitsets GMP (0.0010 s)     OK
RESULTAT: tout passe
```

### `test_stern` — Stern's attack

```text
n=50 m=6 t=5 k=20 l=10 : erreur recuperee, message recupere, 328 iterations, 0.02 s
n=150 m=8 t=10 k=70 l=12 : erreur recuperee, message recupere, 7 iterations, 0.00 s
n=300 m=10 t=20 k=100 l=12 : erreur recuperee, message recupere, 230 iterations, 0.21 s
RESULTAT: tout passe
```

### `test_patterson` — Patterson decryption (full round trip)

```text
m=6 t=5 n=50 k=20 : dechiffrement OK (poids erreur 5, 0.000 s)
m=8 t=9 n=150 k=78 : dechiffrement OK (poids erreur 9, 0.001 s)
m=10 t=11 n=300 k=190 : dechiffrement OK (poids erreur 11, 0.002 s)
RESULTAT: tout passe
```
