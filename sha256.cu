#include <cstdio>

#include "sha256.cuh"

__constant__ unsigned int K[64] = {
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1,
    0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3,
    0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786,
    0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147,
    0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13,
    0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
    0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a,
    0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208,
    0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};

#define MIN(a, b) (((a) < (b)) ? (a) : (b))

__device__ __forceinline__ unsigned int ch(unsigned int x, unsigned int y,
                                           unsigned int z) {
    return z ^ (x & (y ^ z));
}

__device__ __forceinline__ unsigned int maj(unsigned int x, unsigned int y,
                                            unsigned int z) {
    return (x & y) | (z & (x | y));
}

__device__ __forceinline__ unsigned int rotr(unsigned int x, int n) {
    return __funnelshift_r(x, x, n);
}

// clang-format off
__device__ __forceinline__ unsigned int ep0(unsigned int x)  { return rotr(x, 2)  ^ rotr(x, 13) ^ rotr(x, 22); }
__device__ __forceinline__ unsigned int ep1(unsigned int x)  { return rotr(x, 6)  ^ rotr(x, 11) ^ rotr(x, 25); }
__device__ __forceinline__ unsigned int sig0(unsigned int x) { return rotr(x, 7)  ^ rotr(x, 18) ^ (x >> 3);    }
__device__ __forceinline__ unsigned int sig1(unsigned int x) { return rotr(x, 17) ^ rotr(x, 19) ^ (x >> 10);   }
// clang-format on

__device__ int print_lock = 0;

__device__ __forceinline__ bool sha256_short_match(const unsigned char* msg,
                                                   int                  len,
                                                   unsigned long long candidate,
                                                   int                digits) {
    unsigned int w[16];

#pragma unroll
    for (int i = 0; i < 16; ++i) {
        int          j = i * 4;
        unsigned int v = 0;

        if (j < len) v |= (unsigned int)msg[j] << 24;
        if (j + 1 < len) v |= (unsigned int)msg[j + 1] << 16;
        if (j + 2 < len) v |= (unsigned int)msg[j + 2] << 8;
        if (j + 3 < len) v |= (unsigned int)msg[j + 3];

        w[i] = v;
    }

    w[len / 4] |= 0x80u << (24 - 8 * (len % 4));

    w[14] = 0;
    w[15] = (unsigned int)len * 8;

    unsigned int a = 0x6a09e667;
    unsigned int b = 0xbb67ae85;
    unsigned int c = 0x3c6ef372;
    unsigned int d = 0xa54ff53a;
    unsigned int e = 0x510e527f;
    unsigned int f = 0x9b05688c;
    unsigned int g = 0x1f83d9ab;
    unsigned int h = 0x5be0cd19;

#pragma unroll
    for (int i = 0; i < 64; ++i) {
        // w is a 16-word rolling window: expand each word just before its round
        // uses it
        if (i >= 16)
            w[i & 15] = sig1(w[(i - 2) & 15]) + w[(i - 7) & 15] +
                        sig0(w[(i - 15) & 15]) + w[i & 15];

        unsigned int t1 = h + ep1(e) + ch(e, f, g) + K[i] + w[i & 15];
        unsigned int t2 = ep0(a) + maj(a, b, c);

        h = g;
        g = f;
        f = e;
        e = d + t1;
        d = c;
        c = b;
        b = a;
        a = t1 + t2;
    }

    unsigned int state[8] = {a + 0x6a09e667, b + 0xbb67ae85, c + 0x3c6ef372,
                             d + 0xa54ff53a, e + 0x510e527f, f + 0x9b05688c,
                             g + 0x1f83d9ab, h + 0x5be0cd19};

#pragma unroll
    for (int i = 0; i < digits; ++i) {
        // nibble i is the (i % 8)-th nibble from the top of word i / 8
        int actual   = (state[i / 8] >> (28 - 4 * (i % 8))) & 15;
        int expected = (candidate >> (4 * (digits - 1 - i))) & 15;

        if (actual != expected) return false;
    }

    return true;
}

__global__ void selfsha_kernel(const char* prequel, int prelen,
                               const char* sequel, int seqlen, int digits,
                               unsigned long long start,
                               unsigned long long count) {
    unsigned long long idx =
        (unsigned long long)blockIdx.x * blockDim.x + threadIdx.x;

    if (idx >= count) return;

    unsigned long long candidate = start + idx;

    const char alphabet[] = "0123456789abcdef";

    unsigned char msg[55];

    int msglen = prelen + digits + seqlen;

    for (int i = 0; i < prelen; ++i) msg[i] = prequel[i];

    for (int i = 0; i < digits; ++i) {
        int shift       = 4 * (digits - 1 - i);
        msg[prelen + i] = alphabet[(candidate >> shift) & 15];
    }

    for (int i = 0; i < seqlen; ++i) msg[prelen + digits + i] = sequel[i];

    if (sha256_short_match(msg, msglen, candidate, digits)) {
        while (atomicCAS(&print_lock, 0, 1) != 0) {}

        printf("\nMATCH: '");
        for (int i = 0; i < prelen; i++) printf("%c", prequel[i]);
        for (int i = 0; i < digits; i++) printf("%c", msg[prelen + i]);
        for (int i = 0; i < seqlen; i++) printf("%c", sequel[i]);
        printf("'\n");

        __threadfence();
        atomicExch(&print_lock, 0);
    }
}

extern "C" {

void selfsha_search(const char* prequel, const char* sequel, int digits,
                    unsigned long long start, unsigned long long end) {
    int prelen = strlen(prequel);
    int seqlen = strlen(sequel);

    if (digits < 1 || digits > 15) {
        fprintf(stderr, "digits must be between 1 and 15\n");
        return;
    }

    if (prelen + digits + seqlen > 55) {
        fprintf(stderr, "Message too long for optimized kernel\n");
        return;
    }

    char *d_prequel, *d_sequel;

    cudaMalloc(&d_prequel, prelen);
    cudaMalloc(&d_sequel, seqlen);

    cudaMemcpy(d_prequel, prequel, prelen, cudaMemcpyHostToDevice);
    cudaMemcpy(d_sequel, sequel, seqlen, cudaMemcpyHostToDevice);

    const unsigned long long batch_size = 1ull << 24;
    const int                threads    = 256;

    for (unsigned long long i = start; i < end;) {
        unsigned long long count  = MIN(end - i, batch_size);
        int                blocks = (count + threads - 1) / threads;

        selfsha_kernel<<<blocks, threads>>>(d_prequel, prelen, d_sequel, seqlen,
                                            digits, i, count);

        cudaError_t error = cudaGetLastError();
        if (error != cudaSuccess) {
            fprintf(stderr, "CUDA launch error: %s\n",
                    cudaGetErrorString(error));
            break;
        }

        i += count;
    }

    cudaError_t error = cudaDeviceSynchronize();

    if (error != cudaSuccess) {
        fprintf(stderr, "CUDA execution error: %s\n",
                cudaGetErrorString(error));
    }

    cudaFree(d_prequel);
    cudaFree(d_sequel);
}
}
