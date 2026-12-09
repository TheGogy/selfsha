#include <stdio.h>
#include <stdlib.h>

#include <cstring>

#include "sha256.cuh"

int main(int argc, char* argv[]) {
    if (argc < 4) {
        fprintf(stderr, "usage: %s prequel sequel digits [start]\n", argv[0]);
        return 1;
    }

    const char* prequel = argv[1];
    const char* sequel  = argv[2];
    int         digits  = atoi(argv[3]);

    unsigned long long start = argc < 5 ? 0 : strtoull(argv[4], NULL, 16);
    unsigned long long end   = 1ULL << (digits * 4);

    int prelen = strlen(prequel);
    int seqlen = strlen(sequel);

    if (prelen + digits + seqlen > 55) {
        fprintf(stderr, "Short SHA-256 kernel supports at most 55 bytes\n");
        return 1;
    }

    selfsha_search(prequel, sequel, digits, start, end);

    return 0;
}
