#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/random.h>
#include "alea.h"

unsigned int alea_u32(void){
    unsigned int x;
    ssize_t got = getrandom(&x, sizeof x, 0);
    if (got == (ssize_t)sizeof x) return x;
    int fd = open("/dev/urandom", O_RDONLY);
    if (fd >= 0) {
        ssize_t r = read(fd, &x, sizeof x);
        close(fd);
        if (r == (ssize_t)sizeof x) return x;
    }
    fprintf(stderr, "alea: no secure randomness available\n");
    exit(1);
}

unsigned int alea_below(unsigned int n){
    if (n <= 1) return 0;
    unsigned int limit = UINT32_MAX - (UINT32_MAX % n);
    unsigned int x;
    do { x = alea_u32(); } while (x >= limit);
    return x % n;
}
