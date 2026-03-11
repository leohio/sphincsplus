#include <stdint.h>
#include <string.h>

#include "thash.h"
#include "address.h"
#include "params.h"
#include "utils.h"
#include "poseidon_goldilocks.h"

#define DOMAIN_THASH UINT64_C(0x04)

/*
 * Convert bytes to Goldilocks field elements (little-endian, 8 bytes per element).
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
        if (val >= GL_PRIME) val -= GL_PRIME;
        out[count] = val;
    }
    return count;
}

/*
 * Convert Goldilocks field elements to bytes (little-endian).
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

/**
 * Tweakable hash: hash inblocks*SPX_N bytes to SPX_N bytes.
 * Uses Poseidon sponge with domain separation.
 *
 * Input format: domain_tag || pub_seed || addr || in
 * The address and pub_seed serve as the tweak.
 */
void thash(unsigned char *out, const unsigned char *in, unsigned int inblocks,
           const spx_ctx *ctx, uint32_t addr[8])
{
    uint64_t state[POSEIDON_WIDTH];
    unsigned int i;

    memset(state, 0, sizeof(state));
    state[0] = DOMAIN_THASH;

    /* Convert pub_seed to GL elements and absorb */
    {
        uint64_t tmp[SPX_N / 8 + 1];
        unsigned int n = bytes_to_gl(tmp, SPX_N / 8 + 1, ctx->pub_seed, SPX_N);
        for (i = 0; i < n && i < POSEIDON_RATE; i++)
            state[i + POSEIDON_CAPACITY] =
                gl_add(state[i + POSEIDON_CAPACITY], tmp[i]);
    }

    /* Convert address to GL elements and absorb into remaining rate slots */
    {
        uint64_t tmp[SPX_ADDR_BYTES / 8 + 1];
        unsigned int n = bytes_to_gl(tmp, SPX_ADDR_BYTES / 8 + 1,
                                     (const unsigned char *)addr, SPX_ADDR_BYTES);
        /* pub_seed used SPX_N/8 slots (for SPX_N=16, that's 2).
         * Address has 32 bytes = 4 GL elements.
         * Total: 2 + 4 = 6 <= 8 (rate). Fits in one block. */
        unsigned int offset = (SPX_N + 7) / 8;
        for (i = 0; i < n && (i + offset) < POSEIDON_RATE; i++)
            state[i + offset + POSEIDON_CAPACITY] =
                gl_add(state[i + offset + POSEIDON_CAPACITY], tmp[i]);
    }

    poseidon_permute(state);

    /* Absorb input data in chunks of POSEIDON_RATE GL elements */
    {
        unsigned int total_in_bytes = inblocks * SPX_N;
        unsigned int in_offset = 0;

        while (in_offset < total_in_bytes) {
            unsigned int chunk = total_in_bytes - in_offset;
            if (chunk > POSEIDON_RATE * 8) chunk = POSEIDON_RATE * 8;

            uint64_t tmp[POSEIDON_RATE];
            unsigned int n = bytes_to_gl(tmp, POSEIDON_RATE,
                                         in + in_offset, chunk);
            for (i = 0; i < n; i++)
                state[i + POSEIDON_CAPACITY] =
                    gl_add(state[i + POSEIDON_CAPACITY], tmp[i]);
            poseidon_permute(state);
            in_offset += chunk;
        }
    }

    /* Squeeze SPX_N bytes from rate portion */
    gl_to_bytes(out, SPX_N, &state[POSEIDON_CAPACITY], (SPX_N + 7) / 8);
}
