#include <stdint.h>
#include <string.h>

#include "address.h"
#include "utils.h"
#include "params.h"
#include "hash.h"
#include "poseidon_goldilocks.h"

/*
 * Domain separation tags for each hash function.
 * Placed in state[0] before absorbing input.
 */
#define DOMAIN_PRF_ADDR        UINT64_C(0x01)
#define DOMAIN_GEN_MSG_RANDOM  UINT64_C(0x02)
#define DOMAIN_HASH_MESSAGE    UINT64_C(0x03)

/*
 * Convert bytes to Goldilocks field elements.
 * Pack 8 bytes little-endian into one GL element, reduced mod p.
 * If fewer than 8 bytes remain, zero-pad.
 */
static unsigned int bytes_to_gl(uint64_t *out, unsigned int max_elems,
                                const unsigned char *in, unsigned int inlen)
{
    unsigned int i, count = 0;

    for (i = 0; i < inlen && count < max_elems; i += 8, count++) {
        uint64_t val = 0;
        unsigned int j;
        unsigned int chunk = (inlen - i < 8) ? (inlen - i) : 8;
        for (j = 0; j < chunk; j++) {
            val |= ((uint64_t)in[i + j]) << (8 * j);
        }
        /* Reduce mod p */
        if (val >= GL_PRIME) val -= GL_PRIME;
        out[count] = val;
    }
    return count;
}

/*
 * Convert Goldilocks field elements back to bytes.
 * Each element produces 8 bytes in little-endian.
 * Output is truncated to outlen bytes.
 */
static void gl_to_bytes(unsigned char *out, unsigned int outlen,
                        const uint64_t *in, unsigned int n_elems)
{
    unsigned int i, j, pos = 0;

    for (i = 0; i < n_elems && pos < outlen; i++) {
        for (j = 0; j < 8 && pos < outlen; j++, pos++) {
            out[pos] = (unsigned char)(in[i] >> (8 * j));
        }
    }
}

/*
 * Sponge-based hash using Poseidon permutation.
 * Capacity = 4 elements, Rate = 8 elements.
 * Domain tag goes in state[0], then input is absorbed rate elements at a time.
 */
static void poseidon_sponge(unsigned char *out, unsigned int outlen,
                            const uint64_t *gl_input, unsigned int n_input,
                            uint64_t domain_tag)
{
    uint64_t state[POSEIDON_WIDTH];
    unsigned int i, absorbed = 0;

    memset(state, 0, sizeof(state));
    state[0] = domain_tag;

    /* Absorb: XOR input into rate portion, permute when full */
    while (absorbed < n_input) {
        unsigned int block = n_input - absorbed;
        if (block > POSEIDON_RATE) block = POSEIDON_RATE;

        for (i = 0; i < block; i++) {
            state[i + POSEIDON_CAPACITY] =
                gl_add(state[i + POSEIDON_CAPACITY], gl_input[absorbed + i]);
        }
        absorbed += block;
        poseidon_permute(state);
    }

    /* If no input was absorbed, still permute once */
    if (n_input == 0) {
        poseidon_permute(state);
    }

    /* Squeeze: output from rate portion */
    gl_to_bytes(out, outlen, &state[POSEIDON_CAPACITY],
                POSEIDON_RATE < (outlen + 7) / 8 ? POSEIDON_RATE : (outlen + 7) / 8);
}

/*
 * Helper: convert byte arrays to GL elements and hash with sponge.
 * Handles variable number of byte-array inputs by converting them
 * all to GL elements contiguously, then calling the sponge.
 */
static void poseidon_hash_bytes(unsigned char *out, unsigned int outlen,
                                const unsigned char *const *inputs,
                                const unsigned int *input_lens,
                                unsigned int n_inputs,
                                uint64_t domain_tag)
{
    /* Compute total GL elements needed */
    unsigned int total_bytes = 0;
    unsigned int i;
    for (i = 0; i < n_inputs; i++) {
        total_bytes += input_lens[i];
    }

    unsigned int max_elems = (total_bytes + 7) / 8;
    /* Use stack for reasonable sizes, fall back to simple limit */
    uint64_t gl_buf[256]; /* enough for most uses; 2KB */
    uint64_t *gl_elems = gl_buf;

    if (max_elems > 256) {
        /* For very long messages, process in chunks via sponge directly */
        /* This shouldn't happen in SPHINCS+ internal functions */
        max_elems = 256;
    }

    unsigned int n_elems = 0;
    for (i = 0; i < n_inputs; i++) {
        n_elems += bytes_to_gl(gl_elems + n_elems, max_elems - n_elems,
                               inputs[i], input_lens[i]);
    }

    poseidon_sponge(out, outlen, gl_elems, n_elems, domain_tag);
}

/* No precomputation needed for Poseidon */
void initialize_hash_function(spx_ctx *ctx)
{
    (void)ctx;
}

/*
 * PRF(pk_seed, sk_seed, addr) -> SPX_N bytes
 */
void prf_addr(unsigned char *out, const spx_ctx *ctx,
              const uint32_t addr[8])
{
    const unsigned char *inputs[3];
    unsigned int lens[3];

    inputs[0] = ctx->pub_seed;  lens[0] = SPX_N;
    inputs[1] = (const unsigned char *)addr; lens[1] = SPX_ADDR_BYTES;
    inputs[2] = ctx->sk_seed;   lens[2] = SPX_N;

    poseidon_hash_bytes(out, SPX_N, inputs, lens, 3, DOMAIN_PRF_ADDR);
}

/*
 * Compute message-dependent randomness R.
 */
void gen_message_random(unsigned char *R, const unsigned char *sk_prf,
                        const unsigned char *optrand,
                        const unsigned char *m, unsigned long long mlen,
                        const spx_ctx *ctx)
{
    (void)ctx;

    /*
     * For long messages, we need a streaming approach.
     * Convert everything to GL elements and use the sponge.
     */
    uint64_t state[POSEIDON_WIDTH];
    unsigned int i;

    memset(state, 0, sizeof(state));
    state[0] = DOMAIN_GEN_MSG_RANDOM;

    /* Absorb sk_prf (SPX_N bytes) */
    {
        uint64_t tmp[SPX_N / 8 + 1];
        unsigned int n = bytes_to_gl(tmp, SPX_N / 8 + 1, sk_prf, SPX_N);
        unsigned int absorbed = 0;
        while (absorbed < n) {
            unsigned int block = n - absorbed;
            if (block > POSEIDON_RATE) block = POSEIDON_RATE;
            for (i = 0; i < block; i++)
                state[i + POSEIDON_CAPACITY] =
                    gl_add(state[i + POSEIDON_CAPACITY], tmp[absorbed + i]);
            absorbed += block;
            if (absorbed < n || n >= POSEIDON_RATE)
                poseidon_permute(state);
        }
    }

    /* Absorb optrand (SPX_N bytes) */
    {
        uint64_t tmp[SPX_N / 8 + 1];
        unsigned int n = bytes_to_gl(tmp, SPX_N / 8 + 1, optrand, SPX_N);
        unsigned int absorbed = 0;
        while (absorbed < n) {
            unsigned int block = n - absorbed;
            if (block > POSEIDON_RATE) block = POSEIDON_RATE;
            for (i = 0; i < block; i++)
                state[i + POSEIDON_CAPACITY] =
                    gl_add(state[i + POSEIDON_CAPACITY], tmp[absorbed + i]);
            absorbed += block;
            poseidon_permute(state);
        }
    }

    /* Absorb message m in chunks */
    {
        unsigned long long offset = 0;
        while (offset < mlen) {
            unsigned int chunk = (mlen - offset > 64) ? 64 : (unsigned int)(mlen - offset);
            uint64_t tmp[8];
            unsigned int n = bytes_to_gl(tmp, 8, m + offset, chunk);
            for (i = 0; i < n && i < POSEIDON_RATE; i++)
                state[i + POSEIDON_CAPACITY] =
                    gl_add(state[i + POSEIDON_CAPACITY], tmp[i]);
            poseidon_permute(state);
            offset += chunk;
        }
        if (mlen == 0) {
            poseidon_permute(state);
        }
    }

    /* Squeeze SPX_N bytes */
    gl_to_bytes(R, SPX_N, &state[POSEIDON_CAPACITY],
                (SPX_N + 7) / 8);
}

/*
 * Hash message to get FORS digest, tree index, and leaf index.
 */
void hash_message(unsigned char *digest, uint64_t *tree, uint32_t *leaf_idx,
                  const unsigned char *R, const unsigned char *pk,
                  const unsigned char *m, unsigned long long mlen,
                  const spx_ctx *ctx)
{
    (void)ctx;

#define SPX_TREE_BITS (SPX_TREE_HEIGHT * (SPX_D - 1))
#define SPX_TREE_BYTES ((SPX_TREE_BITS + 7) / 8)
#define SPX_LEAF_BITS SPX_TREE_HEIGHT
#define SPX_LEAF_BYTES ((SPX_LEAF_BITS + 7) / 8)
#define SPX_DGST_BYTES (SPX_FORS_MSG_BYTES + SPX_TREE_BYTES + SPX_LEAF_BYTES)

    unsigned char buf[SPX_DGST_BYTES];
    unsigned char *bufp = buf;
    uint64_t state[POSEIDON_WIDTH];
    unsigned int i;

    /* Initialize sponge with domain tag */
    memset(state, 0, sizeof(state));
    state[0] = DOMAIN_HASH_MESSAGE;

    /* Absorb R */
    {
        uint64_t tmp[SPX_N / 8 + 1];
        unsigned int n = bytes_to_gl(tmp, SPX_N / 8 + 1, R, SPX_N);
        for (i = 0; i < n && i < POSEIDON_RATE; i++)
            state[i + POSEIDON_CAPACITY] =
                gl_add(state[i + POSEIDON_CAPACITY], tmp[i]);
        poseidon_permute(state);
    }

    /* Absorb pk */
    {
        uint64_t tmp[SPX_PK_BYTES / 8 + 1];
        unsigned int n = bytes_to_gl(tmp, SPX_PK_BYTES / 8 + 1, pk, SPX_PK_BYTES);
        for (i = 0; i < n && i < POSEIDON_RATE; i++)
            state[i + POSEIDON_CAPACITY] =
                gl_add(state[i + POSEIDON_CAPACITY], tmp[i]);
        poseidon_permute(state);
    }

    /* Absorb message in chunks */
    {
        unsigned long long offset = 0;
        while (offset < mlen) {
            unsigned int chunk = (mlen - offset > 64) ? 64 : (unsigned int)(mlen - offset);
            uint64_t tmp[8];
            unsigned int n = bytes_to_gl(tmp, 8, m + offset, chunk);
            for (i = 0; i < n && i < POSEIDON_RATE; i++)
                state[i + POSEIDON_CAPACITY] =
                    gl_add(state[i + POSEIDON_CAPACITY], tmp[i]);
            poseidon_permute(state);
            offset += chunk;
        }
        if (mlen == 0) {
            poseidon_permute(state);
        }
    }

    /* Squeeze enough bytes for the digest */
    gl_to_bytes(buf, SPX_DGST_BYTES, &state[POSEIDON_CAPACITY],
                (SPX_DGST_BYTES + 7) / 8);

    memcpy(digest, bufp, SPX_FORS_MSG_BYTES);
    bufp += SPX_FORS_MSG_BYTES;

#if SPX_TREE_BITS > 64
    #error For given height and depth, 64 bits cannot represent all subtrees
#endif

    if (SPX_D == 1) {
        *tree = 0;
    } else {
        *tree = bytes_to_ull(bufp, SPX_TREE_BYTES);
        *tree &= (~(uint64_t)0) >> (64 - SPX_TREE_BITS);
    }
    bufp += SPX_TREE_BYTES;

    *leaf_idx = (uint32_t)bytes_to_ull(bufp, SPX_LEAF_BYTES);
    *leaf_idx &= (~(uint32_t)0) >> (32 - SPX_LEAF_BITS);
}
