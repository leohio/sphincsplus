#ifndef POSEIDON_GOLDILOCKS_H
#define POSEIDON_GOLDILOCKS_H

#include <stdint.h>

/* Goldilocks prime: p = 2^64 - 2^32 + 1 */
#define GL_PRIME UINT64_C(0xFFFFFFFF00000001)

/* Poseidon parameters (Plonky2 compatible) */
#define POSEIDON_WIDTH 12
#define POSEIDON_RATE 8
#define POSEIDON_CAPACITY 4
#define POSEIDON_HALF_FULL_ROUNDS 4
#define POSEIDON_FULL_ROUNDS 8
#define POSEIDON_PARTIAL_ROUNDS 22
#define POSEIDON_TOTAL_ROUNDS 30

/* Goldilocks field arithmetic */
uint64_t gl_add(uint64_t a, uint64_t b);
uint64_t gl_sub(uint64_t a, uint64_t b);
uint64_t gl_mul(uint64_t a, uint64_t b);
uint64_t gl_pow7(uint64_t x);

/* Poseidon permutation: in-place on state[12] */
void poseidon_permute(uint64_t state[POSEIDON_WIDTH]);

#endif /* POSEIDON_GOLDILOCKS_H */
