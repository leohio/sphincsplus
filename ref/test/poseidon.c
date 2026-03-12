#include <stdio.h>
#include <string.h>
#include <stdint.h>

#include "../poseidon_goldilocks.h"

static int check_fail(const char *msg)
{
    printf("FAIL: %s\n", msg);
    return -1;
}

#define CHECK(cond, msg) do { \
    if (!(cond)) { ret = check_fail(msg); } \
} while(0)

/*
 * Plonky2-compatible test vectors for Poseidon permutation over Goldilocks.
 * These vectors are taken from the Plonky2 test suite.
 */

static int test_field_arithmetic(void)
{
    int ret = 0;

    printf("  gl_add tests...\n");
    CHECK(gl_add(0, 0) == 0, "gl_add(0,0)");
    CHECK(gl_add(1, 1) == 2, "gl_add(1,1)");
    CHECK(gl_add(GL_PRIME - 1, 1) == 0, "gl_add(p-1,1) wrap to 0");
    CHECK(gl_add(GL_PRIME - 1, GL_PRIME - 1) == GL_PRIME - 2, "gl_add(p-1,p-1)");
    CHECK(gl_add(0, GL_PRIME - 1) == GL_PRIME - 1, "gl_add(0,p-1)");
    CHECK(gl_add(GL_PRIME - 1, 0) == GL_PRIME - 1, "gl_add(p-1,0)");
    /* Near-overflow: two large values whose sum wraps uint64 */
    CHECK(gl_add(UINT64_C(0xFFFFFFFF00000000), UINT64_C(0xFFFFFFFF00000000))
          == GL_PRIME - 2, "gl_add large+large wrap");
    /* Just below p: (p-2) + 1 = p-1 (no wrap) */
    CHECK(gl_add(GL_PRIME - 2, 1) == GL_PRIME - 1, "gl_add(p-2,1)=p-1");
    /* p/2 + p/2 = p - 1 (since p is odd, floor(p/2) + floor(p/2) = p - 1) */
    {
        uint64_t half = GL_PRIME / 2;
        CHECK(gl_add(half, half) == GL_PRIME - 1, "gl_add(p/2,p/2)=p-1");
    }

    printf("  gl_sub tests...\n");
    CHECK(gl_sub(5, 3) == 2, "gl_sub(5,3)");
    CHECK(gl_sub(0, 1) == GL_PRIME - 1, "gl_sub(0,1)=p-1");
    CHECK(gl_sub(0, 0) == 0, "gl_sub(0,0)");
    CHECK(gl_sub(GL_PRIME - 1, GL_PRIME - 1) == 0, "gl_sub(p-1,p-1)=0");
    CHECK(gl_sub(1, GL_PRIME - 1) == 2, "gl_sub(1,p-1)=2");
    /* a - 0 = a */
    CHECK(gl_sub(42, 0) == 42, "gl_sub(42,0)=42");
    /* 0 - (p-1) = 1 */
    CHECK(gl_sub(0, GL_PRIME - 1) == 1, "gl_sub(0,p-1)=1");

    printf("  gl_mul tests...\n");
    CHECK(gl_mul(0, 5) == 0, "gl_mul(0,5)");
    CHECK(gl_mul(1, 5) == 5, "gl_mul(1,5)");
    CHECK(gl_mul(2, 3) == 6, "gl_mul(2,3)");
    CHECK(gl_mul(GL_PRIME - 1, GL_PRIME - 1) == 1, "gl_mul(p-1,p-1)=1");
    /* 2 * (p+1)/2 = 1 (i.e., (p+1)/2 is the multiplicative inverse of 2) */
    {
        uint64_t half = UINT64_C(0x7FFFFFFF80000001); /* (p+1)/2 */
        CHECK(gl_mul(2, half) == 1, "gl_mul(2, inv2)=1");
    }
    /* Commutativity */
    CHECK(gl_mul(7, 11) == gl_mul(11, 7), "gl_mul commutativity");
    /* (p-1) * 2 = p - 2 (since -1 * 2 = -2 mod p) */
    CHECK(gl_mul(GL_PRIME - 1, 2) == GL_PRIME - 2, "gl_mul(p-1,2)=p-2");
    /* Large * large: (p-2)*(p-2) = 4 - 4p + p^2 = 4 mod p */
    CHECK(gl_mul(GL_PRIME - 2, GL_PRIME - 2) == 4, "gl_mul(p-2,p-2)=4");
    /* a * 0 = 0 */
    CHECK(gl_mul(GL_PRIME - 1, 0) == 0, "gl_mul(p-1,0)=0");
    /* Identity: a * 1 = a */
    CHECK(gl_mul(0x123456789ABCDEF0ULL % GL_PRIME, 1) ==
          0x123456789ABCDEF0ULL % GL_PRIME, "gl_mul(a,1)=a");

    printf("  gl_pow7 tests...\n");
    CHECK(gl_pow7(0) == 0, "gl_pow7(0)");
    CHECK(gl_pow7(1) == 1, "gl_pow7(1)");
    CHECK(gl_pow7(2) == 128, "gl_pow7(2)");
    /* 3^7 = 2187 */
    CHECK(gl_pow7(3) == 2187, "gl_pow7(3)=2187");
    /* 10^7 = 10000000 */
    CHECK(gl_pow7(10) == 10000000, "gl_pow7(10)=10^7");
    /* (p-1)^7 = (-1)^7 = -1 = p-1 */
    CHECK(gl_pow7(GL_PRIME - 1) == GL_PRIME - 1, "gl_pow7(p-1)=p-1");
    /* (p-2)^7 = (-2)^7 = -128 = p - 128 */
    CHECK(gl_pow7(GL_PRIME - 2) == GL_PRIME - 128, "gl_pow7(p-2)=p-128");

    printf("  Algebraic identity tests...\n");
    /* Verify add/sub are inverses */
    {
        uint64_t a = UINT64_C(0xDEADBEEF12345678) % GL_PRIME;
        uint64_t b = UINT64_C(0xCAFEBABE87654321) % GL_PRIME;
        uint64_t sum = gl_add(a, b);
        CHECK(gl_sub(sum, b) == a, "gl_sub(gl_add(a,b),b)==a");
        CHECK(gl_sub(sum, a) == b, "gl_sub(gl_add(a,b),a)==b");
    }
    /* Verify mul associativity: (a*b)*c == a*(b*c) */
    {
        uint64_t a = 12345, b = 67890, c = 111213;
        CHECK(gl_mul(gl_mul(a, b), c) == gl_mul(a, gl_mul(b, c)),
              "gl_mul associativity");
    }
    /* Verify distributivity: a*(b+c) == a*b + a*c */
    {
        uint64_t a = 999, b = 777, c = 555;
        uint64_t lhs = gl_mul(a, gl_add(b, c));
        uint64_t rhs = gl_add(gl_mul(a, b), gl_mul(a, c));
        CHECK(lhs == rhs, "gl_mul distributive over gl_add");
    }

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

    /* Test determinism: same input => same output */
    printf("Testing Poseidon determinism...\n");
    {
        uint64_t s1[POSEIDON_WIDTH] = {42, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10};
        uint64_t s2[POSEIDON_WIDTH];
        memcpy(s2, s1, sizeof(s1));
        poseidon_permute(s1);
        poseidon_permute(s2);
        int match = 1;
        for (int j = 0; j < POSEIDON_WIDTH; j++) {
            if (s1[j] != s2[j]) { match = 0; break; }
        }
        if (!match) {
            printf("FAIL: Poseidon determinism\n");
            ret |= -1;
        } else {
            printf("  determinism: PASS\n");
        }
    }

    /* Test that permuting twice gives a different result from permuting once */
    printf("Testing Poseidon double permute differs...\n");
    {
        uint64_t s1[POSEIDON_WIDTH] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12};
        uint64_t s2[POSEIDON_WIDTH];
        memcpy(s2, s1, sizeof(s1));
        poseidon_permute(s1);
        poseidon_permute(s2);
        poseidon_permute(s2); /* permute a second time */
        int differ = 0;
        for (int j = 0; j < POSEIDON_WIDTH; j++) {
            if (s1[j] != s2[j]) { differ = 1; break; }
        }
        if (!differ) {
            printf("FAIL: double permute should differ from single\n");
            ret |= -1;
        } else {
            printf("  double-permute differs: PASS\n");
        }
    }

    /* Test that permutation is a bijection (different inputs -> different outputs) */
    printf("Testing Poseidon bijection (different inputs -> different outputs)...\n");
    {
        uint64_t s1[POSEIDON_WIDTH] = {0,0,0,0,0,0,0,0,0,0,0,0};
        uint64_t s2[POSEIDON_WIDTH] = {0,0,0,0,0,0,0,0,0,0,0,1};
        poseidon_permute(s1);
        poseidon_permute(s2);
        int differ = 0;
        for (int j = 0; j < POSEIDON_WIDTH; j++) {
            if (s1[j] != s2[j]) { differ = 1; break; }
        }
        if (!differ) {
            printf("FAIL: different inputs produced same output\n");
            ret |= -1;
        } else {
            printf("  bijection test: PASS\n");
        }
    }

    /* Test avalanche: flipping one input bit changes many output elements */
    printf("Testing Poseidon avalanche...\n");
    {
        uint64_t s1[POSEIDON_WIDTH] = {0xA, 0xB, 0xC, 0xD, 0xE, 0xF,
                                         1, 2, 3, 4, 5, 6};
        uint64_t s2[POSEIDON_WIDTH];
        memcpy(s2, s1, sizeof(s1));
        s2[0] ^= 1; /* flip one bit */
        poseidon_permute(s1);
        poseidon_permute(s2);
        int changed = 0;
        for (int j = 0; j < POSEIDON_WIDTH; j++) {
            if (s1[j] != s2[j]) changed++;
        }
        /* We expect all 12 elements to differ (cryptographic permutation) */
        if (changed < POSEIDON_WIDTH) {
            printf("FAIL: avalanche - only %d/%d elements changed\n",
                   changed, POSEIDON_WIDTH);
            ret |= -1;
        } else {
            printf("  avalanche (%d/%d changed): PASS\n", changed, POSEIDON_WIDTH);
        }
    }

    /* Test with single-element inputs in each position */
    printf("Testing Poseidon single-element sensitivity...\n");
    {
        uint64_t baseline[POSEIDON_WIDTH] = {0};
        poseidon_permute(baseline);

        int all_differ = 1;
        for (int pos = 0; pos < POSEIDON_WIDTH; pos++) {
            uint64_t s[POSEIDON_WIDTH] = {0};
            s[pos] = 1;
            poseidon_permute(s);
            int match = 1;
            for (int j = 0; j < POSEIDON_WIDTH; j++) {
                if (s[j] != baseline[j]) { match = 0; break; }
            }
            if (match) {
                printf("FAIL: setting state[%d]=1 produced same output as zeros\n", pos);
                all_differ = 0;
                ret |= -1;
            }
        }
        if (all_differ)
            printf("  single-element sensitivity (%d positions): PASS\n", POSEIDON_WIDTH);
    }

    if (ret == 0) {
        printf("\nAll Poseidon tests passed!\n");
    } else {
        printf("\nSome tests FAILED!\n");
    }

    return ret;
}
