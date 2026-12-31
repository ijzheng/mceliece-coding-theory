#ifndef ALEA_H
#define ALEA_H
/* Cryptographically secure randomness (added 2027-01-01, replacing
   rand()/srand(time(NULL))). Bytes come from getrandom(2) with a
   /dev/urandom fallback; the program aborts if neither is available
   rather than falling back to a predictable generator. */
unsigned int alea_u32(void);
/* Uniform in [0, n), n >= 1, by rejection sampling. */
unsigned int alea_below(unsigned int n);
#endif
