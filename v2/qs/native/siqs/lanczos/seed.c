#include "internal.h"
#include <stdio.h>
#include <inttypes.h>

static uint32_t rotate(uint32_t v, unsigned n) { return (v >> n) | (v << (32 - n)); }
void lanczos_seed_word(uint64_t seed, uint64_t start, uint64_t coordinate, uint64_t *out) {
    /* SHA256's standard compression, limited to this <=54byte counter message.
     * All additions intentionally wrap in unsigned32, never signed arithmetic. */
    static const uint32_t k[64] = {
        0x428a2f98u,0x71374491u,0xb5c0fbcfu,0xe9b5dba5u,0x3956c25bu,0x59f111f1u,0x923f82a4u,0xab1c5ed5u,
        0xd807aa98u,0x12835b01u,0x243185beu,0x550c7dc3u,0x72be5d74u,0x80deb1feu,0x9bdc06a7u,0xc19bf174u,
        0xe49b69c1u,0xefbe4786u,0x0fc19dc6u,0x240ca1ccu,0x2de92c6fu,0x4a7484aau,0x5cb0a9dcu,0x76f988dau,
        0x983e5152u,0xa831c66du,0xb00327c8u,0xbf597fc7u,0xc6e00bf3u,0xd5a79147u,0x06ca6351u,0x14292967u,
        0x27b70a85u,0x2e1b2138u,0x4d2c6dfcu,0x53380d13u,0x650a7354u,0x766a0abbu,0x81c2c92eu,0x92722c85u,
        0xa2bfe8a1u,0xa81a664bu,0xc24b8b70u,0xc76c51a3u,0xd192e819u,0xd6990624u,0xf40e3585u,0x106aa070u,
        0x19a4c116u,0x1e376c08u,0x2748774cu,0x34b0bcb5u,0x391c0cb3u,0x4ed8aa4au,0x5b9cca4fu,0x682e6ff3u,
        0x748f82eeu,0x78a5636fu,0x84c87814u,0x8cc70208u,0x90befffau,0xa4506cebu,0xbef9a3f7u,0xc67178f2u};
    unsigned char message[64] = {0};
    int size = snprintf((char *)message, sizeof(message), "thome-homogeneous-v1:%" PRIu64 ":%" PRIu64 ":", seed, start);
    for (unsigned i = 0; i < 8; ++i) message[size + i] = (unsigned char)(coordinate >> (8 * i));
    size += 8; message[size] = 0x80;
    uint64_t length = (uint64_t)size * 8;
    for (unsigned i = 0; i < 8; ++i) message[63 - i] = (unsigned char)(length >> (8 * i));
    uint32_t w[64];
    for (unsigned i = 0; i < 16; ++i)
        w[i] = (uint32_t)message[4*i] << 24 | (uint32_t)message[4*i+1] << 16 |
               (uint32_t)message[4*i+2] << 8 | message[4*i+3];
    for (unsigned i = 16; i < 64; ++i) {
        uint32_t a = w[i-15], b = w[i-2];
        w[i] = w[i-16] + (rotate(a,7) ^ rotate(a,18) ^ (a >> 3)) + w[i-7] +
            (rotate(b,17) ^ rotate(b,19) ^ (b >> 10));
    }
    uint32_t a=0x6a09e667u,b=0xbb67ae85u,c=0x3c6ef372u,d=0xa54ff53au;
    uint32_t e=0x510e527fu,f=0x9b05688cu,g=0x1f83d9abu,h=0x5be0cd19u;
    for (unsigned i = 0; i < 64; ++i) {
        uint32_t t1=h+(rotate(e,6)^rotate(e,11)^rotate(e,25))+((e&f)^((~e)&g))+k[i]+w[i];
        uint32_t t2=(rotate(a,2)^rotate(a,13)^rotate(a,22))+((a&b)^(a&c)^(b&c));
        h=g;g=f;f=e;e=d+t1;d=c;c=b;b=a;a=t1+t2;
    }
    a += 0x6a09e667u; b += 0xbb67ae85u;
    *out = 0;
    for (unsigned i = 0; i < 4; ++i) {
        *out |= (uint64_t)((a >> (24 - 8*i)) & 255) << (8*i);
        *out |= (uint64_t)((b >> (24 - 8*i)) & 255) << (32 + 8*i);
    }
}
