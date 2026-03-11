#include <stdio.h>
#include <string.h>
#include <stdint.h>

#include "../poseidon_goldilocks.h"

/*
 * Plonky2-compatible test vectors for Poseidon permutation over Goldilocks.
 * These vectors are taken from the Plonky2 test suite.
 */

static int test_field_arithmetic(void)
{
    int ret = 0;

    /* Test gl_add */
    if (gl_add(0, 0) != 0) { printf("FAIL: gl_add(0,0)\n"); ret = -1; }
    if (gl_add(1, 1) != 2) { printf("FAIL: gl_add(1,1)\n"); ret = -1; }
    /* p-1 + 1 = 0 (mod p) */
    if (gl_add(GL_PRIME - 1, 1) != 0) { printf("FAIL: gl_add(p-1,1)\n"); ret = -1; }
    /* p-1 + p-1 = p-2 (mod p) */
    if (gl_add(GL_PRIME - 1, GL_PRIME - 1) != GL_PRIME - 2) {
        printf("FAIL: gl_add(p-1,p-1) = %llu, expected %llu\n",
               (unsigned long long)gl_add(GL_PRIME - 1, GL_PRIME - 1),
               (unsigned long long)(GL_PRIME - 2));
        ret = -1;
    }

    /* Test gl_sub */
    if (gl_sub(5, 3) != 2) { printf("FAIL: gl_sub(5,3)\n"); ret = -1; }
    if (gl_sub(0, 1) != GL_PRIME - 1) { printf("FAIL: gl_sub(0,1)\n"); ret = -1; }

    /* Test gl_mul */
    if (gl_mul(0, 5) != 0) { printf("FAIL: gl_mul(0,5)\n"); ret = -1; }
    if (gl_mul(1, 5) != 5) { printf("FAIL: gl_mul(1,5)\n"); ret = -1; }
    if (gl_mul(2, 3) != 6) { printf("FAIL: gl_mul(2,3)\n"); ret = -1; }
    /* (p-1) * (p-1) = 1 (mod p) */
    if (gl_mul(GL_PRIME - 1, GL_PRIME - 1) != 1) {
        printf("FAIL: gl_mul(p-1,p-1) = %llu\n",
               (unsigned long long)gl_mul(GL_PRIME - 1, GL_PRIME - 1));
        ret = -1;
    }
    /* 2 * (p+1)/2 = 1 ... wait, (p+1)/2 = (2^64 - 2^32 + 2)/2 = 2^63 - 2^31 + 1 */
    {
        uint64_t half = UINT64_C(0x7FFFFFFF80000001); /* (p+1)/2 */
        if (gl_mul(2, half) != 1) {
            printf("FAIL: gl_mul(2, (p+1)/2) = %llu\n",
                   (unsigned long long)gl_mul(2, half));
            ret = -1;
        }
    }

    /* Test gl_pow7 */
    if (gl_pow7(0) != 0) { printf("FAIL: gl_pow7(0)\n"); ret = -1; }
    if (gl_pow7(1) != 1) { printf("FAIL: gl_pow7(1)\n"); ret = -1; }
    if (gl_pow7(2) != 128) { printf("FAIL: gl_pow7(2)\n"); ret = -1; }

    if (ret == 0)
        printf("  Field arithmetic tests passed.\n");
    return ret;
}

static int test_poseidon_vector(const char *name,
                                const uint64_t input[POSEIDON_WIDTH],
                                const uint64_t expected[POSEIDON_WIDTH])
{
    uint64_t state[POSEIDON_WIDTH];
    int i;

    memcpy(state, input, sizeof(uint64_t) * POSEIDON_WIDTH);
    poseidon_permute(state);

    for (i = 0; i < POSEIDON_WIDTH; i++) {
        if (state[i] != expected[i]) {
            printf("FAIL: %s: state[%d] = 0x%016llx, expected 0x%016llx\n",
                   name, i,
                   (unsigned long long)state[i],
                   (unsigned long long)expected[i]);
            return -1;
        }
    }
    printf("  %s: PASS\n", name);
    return 0;
}

int main(void)
{
    int ret = 0;

    printf("Testing Goldilocks field arithmetic...\n");
    ret |= test_field_arithmetic();

    printf("Testing Poseidon permutation (Plonky2 test vectors)...\n");

    /* Test vector 1: all zeros */
    {
        static const uint64_t input[POSEIDON_WIDTH] = {0};
        static const uint64_t expected[POSEIDON_WIDTH] = {
            UINT64_C(0x3c18a9786cb0b359), UINT64_C(0xc4055e3364a246c3),
            UINT64_C(0x7953db0ab48808f4), UINT64_C(0xc71603f33a1144ca),
            UINT64_C(0xd7709673896996dc), UINT64_C(0x46a84e87642f44ed),
            UINT64_C(0xd032648251ee0b3c), UINT64_C(0x1c687363b207df62),
            UINT64_C(0xdf8565563e8045fe), UINT64_C(0x40f5b37ff4254dae),
            UINT64_C(0xd070f637b431067c), UINT64_C(0x1792b1c4342109d7),
        };
        ret |= test_poseidon_vector("all-zeros", input, expected);
    }

    /* Test vector 2: [0, 1, 2, ..., 11] */
    {
        static const uint64_t input[POSEIDON_WIDTH] = {
            0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11
        };
        static const uint64_t expected[POSEIDON_WIDTH] = {
            UINT64_C(0xd64e1e3efc5b8e9e), UINT64_C(0x53666633020aaa47),
            UINT64_C(0xd40285597c6a8825), UINT64_C(0x613a4f81e81231d2),
            UINT64_C(0x414754bfebd051f0), UINT64_C(0xcb1f8980294a023f),
            UINT64_C(0x6eb2a9e4d54a9d0f), UINT64_C(0x1902bc3af467e056),
            UINT64_C(0xf045d5eafdc6021f), UINT64_C(0xe4150f77caaa3be5),
            UINT64_C(0xc9bfd01d39b50cce), UINT64_C(0x5c0a27fcb0e1459b),
        };
        ret |= test_poseidon_vector("sequential", input, expected);
    }

    /* Test vector 3: all (p-1) */
    {
        static const uint64_t input[POSEIDON_WIDTH] = {
            UINT64_C(0xFFFFFFFF00000000), UINT64_C(0xFFFFFFFF00000000),
            UINT64_C(0xFFFFFFFF00000000), UINT64_C(0xFFFFFFFF00000000),
            UINT64_C(0xFFFFFFFF00000000), UINT64_C(0xFFFFFFFF00000000),
            UINT64_C(0xFFFFFFFF00000000), UINT64_C(0xFFFFFFFF00000000),
            UINT64_C(0xFFFFFFFF00000000), UINT64_C(0xFFFFFFFF00000000),
            UINT64_C(0xFFFFFFFF00000000), UINT64_C(0xFFFFFFFF00000000),
        };
        static const uint64_t expected[POSEIDON_WIDTH] = {
            UINT64_C(0xbe0085cfc57a8357), UINT64_C(0xd95af71847d05c09),
            UINT64_C(0xcf55a13d33c1c953), UINT64_C(0x95803a74f4530e82),
            UINT64_C(0xfcd99eb30a135df1), UINT64_C(0xe095905e913a3029),
            UINT64_C(0xde0392461b42919b), UINT64_C(0x7d3260e24e81d031),
            UINT64_C(0x10d3d0465d9deaa0), UINT64_C(0xa87571083dfc2a47),
            UINT64_C(0xe18263681e9958f8), UINT64_C(0xe28e96f1ae5e60d3),
        };
        ret |= test_poseidon_vector("all-neg-one", input, expected);
    }

    /* Test vector 4: random input */
    {
        static const uint64_t input[POSEIDON_WIDTH] = {
            UINT64_C(0x8ccbbbea4fe5d2b7), UINT64_C(0xc2af59ee9ec49970),
            UINT64_C(0x90f7e1a9e658446a), UINT64_C(0xdcc0630a3ab8b1b8),
            UINT64_C(0x7ff8256bca20588c), UINT64_C(0x5d99a7ca0c44ecfb),
            UINT64_C(0x48452b17a70fbee3), UINT64_C(0xeb09d654690b6c88),
            UINT64_C(0x4a55d3a39c676a88), UINT64_C(0xc0407a38d2285139),
            UINT64_C(0xa234bac9356386d1), UINT64_C(0xe1633f2bad98a52f),
        };
        static const uint64_t expected[POSEIDON_WIDTH] = {
            UINT64_C(0xa89280105650c4ec), UINT64_C(0xab542d53860d12ed),
            UINT64_C(0x5704148e9ccab94f), UINT64_C(0xd3a826d4b62da9f5),
            UINT64_C(0x8a7a6ca87892574f), UINT64_C(0xc7017e1cad1a674e),
            UINT64_C(0x1f06668922318e34), UINT64_C(0xa3b203bc8102676f),
            UINT64_C(0xfcc781b0ce382bf2), UINT64_C(0x934c69ff3ed14ba5),
            UINT64_C(0x504688a5996e8f13), UINT64_C(0x401f3f2ed524a2ba),
        };
        ret |= test_poseidon_vector("random", input, expected);
    }

    if (ret == 0) {
        printf("\nAll Poseidon tests passed!\n");
    } else {
        printf("\nSome tests FAILED!\n");
    }

    return ret;
}
