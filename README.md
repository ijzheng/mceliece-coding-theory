# Coding Theory and the McEliece Cryptosystem (2023.02)

Master's project in Applied Algebra at Université Paris-Saclay, presented in February 2023.

**Authors:** Yijie Zheng, Marie Dégot, Belmehdi Sana

**Supervisor:** Michaël Quisquater — course *Algorithmique et programmation C*

## Abstract

The McEliece cryptosystem is a public-key encryption scheme invented by R. J. McEliece in 1978. It relies on a hard problem from coding theory. Shortly after its appearance, many attacks against it were devised, notably Jacques Stern's attack, which is based on an information set decoding algorithm. This project studies the McEliece cryptosystem and Stern's attack: first the functioning of the cryptosystem, then Stern's attack, and finally the implementation and tests.

## Contents of the report

1. **Preliminaries** — error-correcting codes, Hamming distance and weight, linear and systematic codes, Goppa codes and binary Goppa codes, parity-check matrices, a worked construction of a Goppa code, and Rabin's irreducibility test.
2. **The McEliece Cryptosystem** — key generation, encryption and decryption algorithms, and a complete worked example with a Hamming (7,4) code.
3. **Stern's Attack** — syndrome decoding, information set decoding, Stern's algorithm, its correctness propositions and complexity analysis.
4. **Study of the Code** — C implementation of the cryptosystem (finite fields $\mathbb{F}_{2^m}$ via log/exp tables, Goppa polynomials, matrices, key generation, encryption) and of Stern's attack.
5. **Tests** — encryption tests for parameters $(n,m,t) = (50,6,8)$, $(150,8,10)$, $(300,10,20)$ and $(400,12,22)$, with key-generation and encryption timings, and cryptanalysis results.
6. **Conclusion** — parameter sizes for security (complexity $\approx 2^{100}$ for a Goppa code of length 2048, dimension 1608, minimum distance 81), speed compared with RSA, and the key-size drawback.

## Reports

- [`reports/McEliece-Cryptosystem-and-Sterns-Attack-EN-FR.pdf`](reports/McEliece-Cryptosystem-and-Sterns-Attack-EN-FR.pdf) — combined volume: English translation followed by the original French report (*Cryptosystème McEliece et attaque de Stern*, December 2022) as an appendix.
- [`reports/McEliece-EN.tex`](reports/McEliece-EN.tex) — LaTeX source of the English translation, preserving all mathematical details of the original.

## Code

[`code/`](code/) contains the C implementation. The original part,
written by Yijie Zheng, covers the encryption side of the project
(Section 4.1 and the tests of Section 5.1 of the report): finite-field
arithmetic in $\mathbb{F}_{2^m}$ via log/exp tables, McEliece key
generation ($\widetilde{G} = SGP$) and encryption, with tests for
$(n, m, t) = (50, 6, 8)$, $(150, 8, 10)$, $(300, 10, 20)$ and
$(400, 12, 22)$. Completed on 2027-01-01: Rabin's irreducibility test
(basic and GMP versions), GMP bitset matrices, Stern's attack
(Canteaut–Chabaud optimized), Patterson decryption, a corrected
Goppa parity-check construction ($l_i^j/g(l_i)$, full $mt$ rows),
secure randomness via `getrandom(2)`, and a full code review with
fixes (generator matrix as $\ker H$, Gauss–Jordan inverse, field
zero/inverse edge cases, memory leaks). All program output is in
English. See
[`code/README.md`](code/README.md) for the file map and build
instructions, and [`docs/mceliece-end-to-end.md`](docs/mceliece-end-to-end.md)
for a full walkthrough of key generation, encryption, decryption and
the attack.

## Keywords

McEliece cryptosystem · Goppa codes · error-correcting codes · information set decoding · Stern's attack · code-based cryptography · post-quantum cryptography
