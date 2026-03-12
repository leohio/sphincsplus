/*
 * Unit tests for hash_poseidon.c and thash_poseidon_simple.c
 *
 * Tests the SPHINCS+ Poseidon hash interface:
 *  - prf_addr: determinism, sensitivity to seed/address changes
 *  - gen_message_random: determinism, sensitivity, different message lengths
 *  - hash_message: determinism, sensitivity, output range validity
 *  - thash: determinism, sensitivity to input/tweak changes, different block counts
 */

#include <stdio.h>
#include <string.h>
#include <stdint.h>
#include <stdlib.h>

#include "../context.h"
#include "../hash.h"
#include "../thash.h"
#include "../params.h"
#include "../randombytes.h"

static int check_fail(const char *msg)
{
    printf("  FAIL: %s\n", msg);
    return -1;
}

#define CHECK(cond, msg) do { \
    if (!(cond)) { ret = check_fail(msg); } \
} while(0)

/* Fill buffer with a deterministic pattern based on a seed byte */
static void fill_pattern(unsigned char *buf, unsigned int len, unsigned char seed)
{
    unsigned int i;
    for (i = 0; i < len; i++) {
        buf[i] = (unsigned char)((seed + i * 37 + i * i) & 0xFF);
    }
}

/* =================================================================
 * prf_addr tests
 * ================================================================= */
static int test_prf_addr(void)
{
    int ret = 0;
    spx_ctx ctx;
    uint32_t addr[8];
    unsigned char out1[SPX_N], out2[SPX_N];

    printf("Testing prf_addr...\n");

    fill_pattern(ctx.pub_seed, SPX_N, 0x01);
    fill_pattern(ctx.sk_seed, SPX_N, 0x02);
    memset(addr, 0, sizeof(addr));
    addr[0] = 0x12345678;

    initialize_hash_function(&ctx);

    /* Determinism: same input -> same output */
    prf_addr(out1, &ctx, addr);
    prf_addr(out2, &ctx, addr);
    CHECK(memcmp(out1, out2, SPX_N) == 0, "prf_addr determinism");

    /* Output is non-zero (probabilistic; vanishingly unlikely to fail) */
    {
        unsigned char zeros[SPX_N];
        memset(zeros, 0, SPX_N);
        CHECK(memcmp(out1, zeros, SPX_N) != 0, "prf_addr non-zero output");
    }

    /* Sensitivity to address: changing one word changes output */
    addr[0] ^= 1;
    prf_addr(out2, &ctx, addr);
    CHECK(memcmp(out1, out2, SPX_N) != 0, "prf_addr sensitive to addr change");
    addr[0] ^= 1; /* restore */

    /* Sensitivity to address word at different positions */
    {
        int pos;
        for (pos = 0; pos < 8; pos++) {
            uint32_t saved = addr[pos];
            addr[pos] = 0xDEADBEEF;
            prf_addr(out2, &ctx, addr);
            if (memcmp(out1, out2, SPX_N) == 0) {
                printf("  FAIL: prf_addr not sensitive to addr[%d] change\n", pos);
                ret = -1;
            }
            addr[pos] = saved;
        }
    }

    /* Sensitivity to pub_seed */
    ctx.pub_seed[0] ^= 0xFF;
    prf_addr(out2, &ctx, addr);
    CHECK(memcmp(out1, out2, SPX_N) != 0, "prf_addr sensitive to pub_seed");
    ctx.pub_seed[0] ^= 0xFF; /* restore */

    /* Sensitivity to sk_seed */
    ctx.sk_seed[0] ^= 0xFF;
    prf_addr(out2, &ctx, addr);
    CHECK(memcmp(out1, out2, SPX_N) != 0, "prf_addr sensitive to sk_seed");
    ctx.sk_seed[0] ^= 0xFF; /* restore */

    if (ret == 0) printf("  prf_addr: all tests PASSED\n");
    return ret;
}

/* =================================================================
 * gen_message_random tests
 * ================================================================= */
static int test_gen_message_random(void)
{
    int ret = 0;
    spx_ctx ctx;
    unsigned char sk_prf[SPX_N], optrand[SPX_N];
    unsigned char R1[SPX_N], R2[SPX_N];
    unsigned char msg_short[] = "hello";
    unsigned char msg_long[1024];

    printf("Testing gen_message_random...\n");

    fill_pattern(ctx.pub_seed, SPX_N, 0x10);
    fill_pattern(ctx.sk_seed, SPX_N, 0x20);
    fill_pattern(sk_prf, SPX_N, 0x30);
    fill_pattern(optrand, SPX_N, 0x40);
    fill_pattern(msg_long, sizeof(msg_long), 0x50);

    initialize_hash_function(&ctx);

    /* Determinism */
    gen_message_random(R1, sk_prf, optrand, msg_short, 5, &ctx);
    gen_message_random(R2, sk_prf, optrand, msg_short, 5, &ctx);
    CHECK(memcmp(R1, R2, SPX_N) == 0, "gen_message_random determinism");

    /* Non-zero output */
    {
        unsigned char zeros[SPX_N];
        memset(zeros, 0, SPX_N);
        CHECK(memcmp(R1, zeros, SPX_N) != 0, "gen_message_random non-zero output");
    }

    /* Sensitivity to sk_prf */
    sk_prf[0] ^= 0x01;
    gen_message_random(R2, sk_prf, optrand, msg_short, 5, &ctx);
    CHECK(memcmp(R1, R2, SPX_N) != 0, "gen_message_random sensitive to sk_prf");
    sk_prf[0] ^= 0x01;

    /* Sensitivity to optrand */
    optrand[0] ^= 0x01;
    gen_message_random(R2, sk_prf, optrand, msg_short, 5, &ctx);
    CHECK(memcmp(R1, R2, SPX_N) != 0, "gen_message_random sensitive to optrand");
    optrand[0] ^= 0x01;

    /* Sensitivity to message content */
    {
        unsigned char msg_mod[] = "Hello"; /* different from "hello" */
        gen_message_random(R2, sk_prf, optrand, msg_mod, 5, &ctx);
        CHECK(memcmp(R1, R2, SPX_N) != 0,
              "gen_message_random sensitive to msg content");
    }

    /* Sensitivity to message length */
    gen_message_random(R2, sk_prf, optrand, msg_short, 4, &ctx);
    CHECK(memcmp(R1, R2, SPX_N) != 0,
          "gen_message_random sensitive to msg length");

    /* Empty message */
    gen_message_random(R1, sk_prf, optrand, msg_short, 0, &ctx);
    gen_message_random(R2, sk_prf, optrand, msg_short, 0, &ctx);
    CHECK(memcmp(R1, R2, SPX_N) == 0, "gen_message_random empty msg determinism");

    /* Empty vs non-empty message differ */
    gen_message_random(R2, sk_prf, optrand, msg_short, 1, &ctx);
    CHECK(memcmp(R1, R2, SPX_N) != 0,
          "gen_message_random empty vs non-empty differ");

    /* Long message */
    gen_message_random(R1, sk_prf, optrand, msg_long, sizeof(msg_long), &ctx);
    gen_message_random(R2, sk_prf, optrand, msg_long, sizeof(msg_long), &ctx);
    CHECK(memcmp(R1, R2, SPX_N) == 0, "gen_message_random long msg determinism");

    /* Long message differs from short */
    gen_message_random(R2, sk_prf, optrand, msg_short, 5, &ctx);
    CHECK(memcmp(R1, R2, SPX_N) != 0,
          "gen_message_random long vs short differ");

    if (ret == 0) printf("  gen_message_random: all tests PASSED\n");
    return ret;
}

/* =================================================================
 * hash_message tests
 * ================================================================= */
static int test_hash_message(void)
{
    int ret = 0;
    spx_ctx ctx;
    unsigned char R[SPX_N], pk[SPX_PK_BYTES];
    unsigned char digest1[SPX_FORS_MSG_BYTES], digest2[SPX_FORS_MSG_BYTES];
    uint64_t tree1, tree2;
    uint32_t leaf1, leaf2;
    unsigned char msg[] = "test message for hash_message";

    printf("Testing hash_message...\n");

    fill_pattern(ctx.pub_seed, SPX_N, 0xA0);
    fill_pattern(ctx.sk_seed, SPX_N, 0xB0);
    fill_pattern(R, SPX_N, 0xC0);
    fill_pattern(pk, SPX_PK_BYTES, 0xD0);

    initialize_hash_function(&ctx);

    /* Determinism */
    hash_message(digest1, &tree1, &leaf1, R, pk, msg, sizeof(msg) - 1, &ctx);
    hash_message(digest2, &tree2, &leaf2, R, pk, msg, sizeof(msg) - 1, &ctx);
    CHECK(memcmp(digest1, digest2, SPX_FORS_MSG_BYTES) == 0,
          "hash_message digest determinism");
    CHECK(tree1 == tree2, "hash_message tree determinism");
    CHECK(leaf1 == leaf2, "hash_message leaf determinism");

    /* tree and leaf_idx are within valid range */
    {
#define SPX_TREE_BITS_T (SPX_TREE_HEIGHT * (SPX_D - 1))
#define SPX_LEAF_BITS_T SPX_TREE_HEIGHT
        if (SPX_D > 1) {
            uint64_t tree_mask = (~(uint64_t)0) >> (64 - SPX_TREE_BITS_T);
            CHECK((tree1 & ~tree_mask) == 0,
                  "hash_message tree index out of range");
        }
        uint32_t leaf_mask = (~(uint32_t)0) >> (32 - SPX_LEAF_BITS_T);
        CHECK((leaf1 & ~leaf_mask) == 0,
              "hash_message leaf index out of range");
    }

    /* Sensitivity to R */
    R[0] ^= 1;
    hash_message(digest2, &tree2, &leaf2, R, pk, msg, sizeof(msg) - 1, &ctx);
    CHECK(memcmp(digest1, digest2, SPX_FORS_MSG_BYTES) != 0 ||
          tree1 != tree2 || leaf1 != leaf2,
          "hash_message sensitive to R");
    R[0] ^= 1;

    /* Sensitivity to pk */
    pk[0] ^= 1;
    hash_message(digest2, &tree2, &leaf2, R, pk, msg, sizeof(msg) - 1, &ctx);
    CHECK(memcmp(digest1, digest2, SPX_FORS_MSG_BYTES) != 0 ||
          tree1 != tree2 || leaf1 != leaf2,
          "hash_message sensitive to pk");
    pk[0] ^= 1;

    /* Sensitivity to message */
    {
        unsigned char msg2[] = "Test message for hash_message"; /* capital T */
        hash_message(digest2, &tree2, &leaf2, R, pk, msg2, sizeof(msg2) - 1, &ctx);
        CHECK(memcmp(digest1, digest2, SPX_FORS_MSG_BYTES) != 0 ||
              tree1 != tree2 || leaf1 != leaf2,
              "hash_message sensitive to message content");
    }

    /* Sensitivity to message length */
    hash_message(digest2, &tree2, &leaf2, R, pk, msg, sizeof(msg) - 2, &ctx);
    CHECK(memcmp(digest1, digest2, SPX_FORS_MSG_BYTES) != 0 ||
          tree1 != tree2 || leaf1 != leaf2,
          "hash_message sensitive to message length");

    /* Empty message */
    hash_message(digest1, &tree1, &leaf1, R, pk, msg, 0, &ctx);
    hash_message(digest2, &tree2, &leaf2, R, pk, msg, 0, &ctx);
    CHECK(memcmp(digest1, digest2, SPX_FORS_MSG_BYTES) == 0,
          "hash_message empty msg determinism");
    CHECK(tree1 == tree2, "hash_message empty msg tree determinism");
    CHECK(leaf1 == leaf2, "hash_message empty msg leaf determinism");

    /* Long message */
    {
        unsigned char long_msg[2048];
        fill_pattern(long_msg, sizeof(long_msg), 0xE0);
        hash_message(digest1, &tree1, &leaf1, R, pk, long_msg, sizeof(long_msg), &ctx);
        hash_message(digest2, &tree2, &leaf2, R, pk, long_msg, sizeof(long_msg), &ctx);
        CHECK(memcmp(digest1, digest2, SPX_FORS_MSG_BYTES) == 0,
              "hash_message long msg determinism");
    }

    if (ret == 0) printf("  hash_message: all tests PASSED\n");
    return ret;
}

/* =================================================================
 * thash tests
 * ================================================================= */
static int test_thash(void)
{
    int ret = 0;
    spx_ctx ctx;
    uint32_t addr[8];
    unsigned char out1[SPX_N], out2[SPX_N];

    printf("Testing thash...\n");

    fill_pattern(ctx.pub_seed, SPX_N, 0x60);
    fill_pattern(ctx.sk_seed, SPX_N, 0x70);
    memset(addr, 0, sizeof(addr));
    addr[0] = 0xABCDEF01;

    initialize_hash_function(&ctx);

    /* Test with 1 block */
    {
        unsigned char in[SPX_N];
        fill_pattern(in, SPX_N, 0x80);

        thash(out1, in, 1, &ctx, addr);
        thash(out2, in, 1, &ctx, addr);
        CHECK(memcmp(out1, out2, SPX_N) == 0, "thash 1-block determinism");

        /* Non-zero */
        unsigned char zeros[SPX_N];
        memset(zeros, 0, SPX_N);
        CHECK(memcmp(out1, zeros, SPX_N) != 0, "thash 1-block non-zero output");

        /* Sensitivity to input */
        in[0] ^= 1;
        thash(out2, in, 1, &ctx, addr);
        CHECK(memcmp(out1, out2, SPX_N) != 0, "thash 1-block sensitive to input");
        in[0] ^= 1;
    }

    /* Test with 2 blocks (common in WOTS) */
    {
        unsigned char in[2 * SPX_N];
        fill_pattern(in, 2 * SPX_N, 0x90);

        thash(out1, in, 2, &ctx, addr);
        thash(out2, in, 2, &ctx, addr);
        CHECK(memcmp(out1, out2, SPX_N) == 0, "thash 2-block determinism");

        /* Different from 1-block with same prefix */
        {
            unsigned char out_1blk[SPX_N];
            thash(out_1blk, in, 1, &ctx, addr);
            CHECK(memcmp(out1, out_1blk, SPX_N) != 0,
                  "thash 2-block differs from 1-block with same prefix");
        }

        /* Sensitivity to second block */
        in[SPX_N] ^= 1;
        thash(out2, in, 2, &ctx, addr);
        CHECK(memcmp(out1, out2, SPX_N) != 0,
              "thash 2-block sensitive to second block");
        in[SPX_N] ^= 1;
    }

    /* Test with many blocks (e.g., FORS tree node hashing) */
    {
        unsigned char in[8 * SPX_N];
        fill_pattern(in, 8 * SPX_N, 0xA0);

        thash(out1, in, 8, &ctx, addr);
        thash(out2, in, 8, &ctx, addr);
        CHECK(memcmp(out1, out2, SPX_N) == 0, "thash 8-block determinism");

        /* Sensitivity to last byte of last block */
        in[8 * SPX_N - 1] ^= 1;
        thash(out2, in, 8, &ctx, addr);
        CHECK(memcmp(out1, out2, SPX_N) != 0,
              "thash 8-block sensitive to last byte");
        in[8 * SPX_N - 1] ^= 1;
    }

    /* Sensitivity to address (tweak) */
    {
        unsigned char in[SPX_N];
        fill_pattern(in, SPX_N, 0x80);
        thash(out1, in, 1, &ctx, addr);

        addr[3] ^= 0x00010000;
        thash(out2, in, 1, &ctx, addr);
        CHECK(memcmp(out1, out2, SPX_N) != 0, "thash sensitive to addr");
        addr[3] ^= 0x00010000;
    }

    /* Sensitivity to pub_seed */
    {
        unsigned char in[SPX_N];
        fill_pattern(in, SPX_N, 0x80);
        thash(out1, in, 1, &ctx, addr);

        ctx.pub_seed[SPX_N - 1] ^= 0x01;
        thash(out2, in, 1, &ctx, addr);
        CHECK(memcmp(out1, out2, SPX_N) != 0, "thash sensitive to pub_seed");
        ctx.pub_seed[SPX_N - 1] ^= 0x01;
    }

    /* Different addresses with same input produce different outputs */
    {
        unsigned char in[SPX_N];
        unsigned char outputs[8][SPX_N];
        fill_pattern(in, SPX_N, 0xBB);

        int i, j;
        for (i = 0; i < 8; i++) {
            memset(addr, 0, sizeof(addr));
            addr[0] = (uint32_t)i;
            thash(outputs[i], in, 1, &ctx, addr);
        }
        int all_unique = 1;
        for (i = 0; i < 8 && all_unique; i++) {
            for (j = i + 1; j < 8; j++) {
                if (memcmp(outputs[i], outputs[j], SPX_N) == 0) {
                    printf("  FAIL: thash addr[0]=%d and addr[0]=%d produced same output\n", i, j);
                    all_unique = 0;
                    ret = -1;
                    break;
                }
            }
        }
        if (all_unique)
            printf("  thash 8 different addresses produce unique outputs: PASS\n");
    }

    if (ret == 0) printf("  thash: all tests PASSED\n");
    return ret;
}

/* =================================================================
 * Cross-function tests: domain separation between hash functions
 * ================================================================= */
static int test_domain_separation(void)
{
    int ret = 0;
    spx_ctx ctx;
    uint32_t addr[8];

    printf("Testing domain separation...\n");

    fill_pattern(ctx.pub_seed, SPX_N, 0x01);
    fill_pattern(ctx.sk_seed, SPX_N, 0x02);
    memset(addr, 0, sizeof(addr));

    initialize_hash_function(&ctx);

    /* prf_addr output should differ from thash with same-ish input */
    {
        unsigned char prf_out[SPX_N];
        unsigned char thash_out[SPX_N];
        unsigned char thash_in[SPX_N];

        prf_addr(prf_out, &ctx, addr);

        /* Use sk_seed as thash input to maximize overlap */
        memcpy(thash_in, ctx.sk_seed, SPX_N);
        thash(thash_out, thash_in, 1, &ctx, addr);

        CHECK(memcmp(prf_out, thash_out, SPX_N) != 0,
              "prf_addr and thash produce different outputs (domain separation)");
    }

    if (ret == 0) printf("  domain separation: PASS\n");
    return ret;
}

int main(void)
{
    int ret = 0;

    /* Make stdout buffer more responsive */
    setbuf(stdout, NULL);

    printf("=== Poseidon hash interface unit tests ===\n\n");

    ret |= test_prf_addr();
    ret |= test_gen_message_random();
    ret |= test_hash_message();
    ret |= test_thash();
    ret |= test_domain_separation();

    if (ret == 0) {
        printf("\nAll hash interface tests passed!\n");
    } else {
        printf("\nSome tests FAILED!\n");
    }

    return ret;
}
