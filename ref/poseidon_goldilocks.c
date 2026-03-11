#include "poseidon_goldilocks.h"
#include <string.h>

/*
 * Goldilocks field arithmetic: p = 2^64 - 2^32 + 1
 * Key identity: 2^64 ≡ 2^32 - 1 (mod p)
 */

uint64_t gl_add(uint64_t a, uint64_t b)
{
    uint64_t sum = a + b;
    if (sum < a) {
        /* Overflow: true sum is sum + 2^64 ≡ sum + (2^32 - 1) (mod p) */
        return sum + UINT64_C(0xFFFFFFFF);
    }
    if (sum >= GL_PRIME) {
        sum -= GL_PRIME;
    }
    return sum;
}

uint64_t gl_sub(uint64_t a, uint64_t b)
{
    uint64_t diff = a - b;
    if (a < b) {
        /* Underflow: adding p wraps correctly */
        diff += GL_PRIME;
    }
    return diff;
}

/* Reduce a 128-bit value mod p using the identity 2^64 ≡ 2^32-1 (mod p) */
static uint64_t gl_reduce128(__uint128_t x)
{
    uint64_t lo, hi;

    /* Iteration 1: ~128 bits -> ~97 bits */
    lo = (uint64_t)x;
    hi = (uint64_t)(x >> 64);
    x = (__uint128_t)lo + ((__uint128_t)hi << 32) - hi;

    /* Iteration 2: ~97 bits -> ~66 bits */
    lo = (uint64_t)x;
    hi = (uint64_t)(x >> 64);
    x = (__uint128_t)lo + ((__uint128_t)hi << 32) - hi;

    /* Iteration 3: ~66 bits -> ~65 bits */
    lo = (uint64_t)x;
    hi = (uint64_t)(x >> 64);
    /* hi <= 3 here, so (hi<<32)-hi fits in 64 bits */
    lo = lo + ((uint64_t)hi << 32) - hi;
    /* If the above overflows (lo wrapped), it means we need to add 2^32-1 */
    /* But hi<=3, (hi<<32)-hi <= 3*2^32, and lo was < 2^64, so lo + 3*2^32
       can overflow only if lo > 2^64 - 3*2^32. In that case the wrapped
       result is small and we add the overflow correction. */
    /* Actually let's just do one more 128-bit step for safety */

    /* Re-do iteration 3 properly with 128-bit */
    lo = (uint64_t)x;
    hi = (uint64_t)(x >> 64);
    if (hi) {
        __uint128_t t = (__uint128_t)lo + ((__uint128_t)hi << 32) - hi;
        lo = (uint64_t)t;
        hi = (uint64_t)(t >> 64);
        if (hi) {
            lo = lo + ((uint64_t)hi << 32) - hi;
        }
    }

    if (lo >= GL_PRIME) lo -= GL_PRIME;
    return lo;
}

uint64_t gl_mul(uint64_t a, uint64_t b)
{
    return gl_reduce128((__uint128_t)a * b);
}

uint64_t gl_pow7(uint64_t x)
{
    uint64_t x2 = gl_mul(x, x);
    uint64_t x3 = gl_mul(x, x2);
    uint64_t x4 = gl_mul(x2, x2);
    return gl_mul(x3, x4);
}

/*
 * MDS matrix: Circulant(v) + Diag(d)
 * v = [17, 15, 41, 16,  2, 28, 13, 13, 39, 18, 34, 20]
 * d = [ 8,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0]
 * M[r][c] = v[(c - r) mod 12] + (r == c ? d[r] : 0)
 */
static const uint64_t MDS_CIRC[POSEIDON_WIDTH] = {
    17, 15, 41, 16, 2, 28, 13, 13, 39, 18, 34, 20
};
static const uint64_t MDS_DIAG[POSEIDON_WIDTH] = {
    8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
};

static void mds_multiply(uint64_t state[POSEIDON_WIDTH])
{
    uint64_t result[POSEIDON_WIDTH];
    int r, c;

    for (r = 0; r < POSEIDON_WIDTH; r++) {
        __uint128_t acc = 0;
        for (c = 0; c < POSEIDON_WIDTH; c++) {
            /* index into circulant row: (c - r) mod 12 */
            int idx = (c - r + POSEIDON_WIDTH) % POSEIDON_WIDTH;
            acc += (__uint128_t)MDS_CIRC[idx] * state[c];
        }
        acc += (__uint128_t)MDS_DIAG[r] * state[r];
        result[r] = gl_reduce128(acc);
    }
    memcpy(state, result, sizeof(result));
}

/*
 * ALL_ROUND_CONSTANTS: 12 constants per round x 30 rounds = 360 values
 * Transcribed from Plonky2 poseidon_goldilocks.rs (Plonky2 compatible)
 */
static const uint64_t ALL_ROUND_CONSTANTS[POSEIDON_TOTAL_ROUNDS * POSEIDON_WIDTH] = {
    /* Round 0 (full) */
    UINT64_C(0xb585f766f2144405), UINT64_C(0x7746a55f43921ad7),
    UINT64_C(0xb2fb0d31cee799b4), UINT64_C(0x0f6760a4803427d7),
    UINT64_C(0xe10d666650f4e012), UINT64_C(0x8cae14cb07d09bf1),
    UINT64_C(0xd438539c95f63e9f), UINT64_C(0xef781c7ce35b4c3d),
    UINT64_C(0xcdc4a239b0c44426), UINT64_C(0x277fa208bf337bff),
    UINT64_C(0xe17653a29da578a1), UINT64_C(0xc54302f225db2c76),
    /* Round 1 (full) */
    UINT64_C(0x86287821f722c881), UINT64_C(0x59cd1a8a41c18e55),
    UINT64_C(0xc3b919ad495dc574), UINT64_C(0xa484c4c5ef6a0781),
    UINT64_C(0x308bbd23dc5416cc), UINT64_C(0x6e4a40c18f30c09c),
    UINT64_C(0x9a2eedb70d8f8cfa), UINT64_C(0xe360c6e0ae486f38),
    UINT64_C(0xd5c7718fbfc647fb), UINT64_C(0xc35eae071903ff0b),
    UINT64_C(0x849c2656969c4be7), UINT64_C(0xc0572c8c08cbbbad),
    /* Round 2 (full) */
    UINT64_C(0xe9fa634a21de0082), UINT64_C(0xf56f6d48959a600d),
    UINT64_C(0xf7d713e806391165), UINT64_C(0x8297132b32825daf),
    UINT64_C(0xad6805e0e30b2c8a), UINT64_C(0xac51d9f5fcf8535e),
    UINT64_C(0x502ad7dc18c2ad87), UINT64_C(0x57a1550c110b3041),
    UINT64_C(0x66bbd30e6ce0e583), UINT64_C(0x0da2abef589d644e),
    UINT64_C(0xf061274fdb150d61), UINT64_C(0x28b8ec3ae9c29633),
    /* Round 3 (full) */
    UINT64_C(0x92a756e67e2b9413), UINT64_C(0x70e741ebfee96586),
    UINT64_C(0x019d5ee2af82ec1c), UINT64_C(0x6f6f2ed772466352),
    UINT64_C(0x7cf416cfe7e14ca1), UINT64_C(0x61df517b86a46439),
    UINT64_C(0x85dc499b11d77b75), UINT64_C(0x4b959b48b9c10733),
    UINT64_C(0xe8be3e5da8043e57), UINT64_C(0xf5c0bc1de6da8699),
    UINT64_C(0x40b12cbf09ef74bf), UINT64_C(0xa637093ecb2ad631),
    /* Round 4 (partial) */
    UINT64_C(0x3cc3f892184df408), UINT64_C(0x2e479dc157bf31bb),
    UINT64_C(0x6f49de07a6234346), UINT64_C(0x213ce7bede378d7b),
    UINT64_C(0x5b0431345d4dea83), UINT64_C(0xa2de45780344d6a1),
    UINT64_C(0x7103aaf94a7bf308), UINT64_C(0x5326fc0d97279301),
    UINT64_C(0xa9ceb74fec024747), UINT64_C(0x27f8ec88bb21b1a3),
    UINT64_C(0xfceb4fda1ded0893), UINT64_C(0xfac6ff1346a41675),
    /* Round 5 (partial) */
    UINT64_C(0x7131aa45268d7d8c), UINT64_C(0x9351036095630f9f),
    UINT64_C(0xad535b24afc26bfb), UINT64_C(0x4627f5c6993e44be),
    UINT64_C(0x645cf794b8f1cc58), UINT64_C(0x241c70ed0af61617),
    UINT64_C(0xacb8e076647905f1), UINT64_C(0x3737e9db4c4f474d),
    UINT64_C(0xe7ea5e33e75fffb6), UINT64_C(0x90dee49fc9bfc23a),
    UINT64_C(0xd1b1edf76bc09c92), UINT64_C(0x0b65481ba645c602),
    /* Round 6 (partial) */
    UINT64_C(0x99ad1aab0814283b), UINT64_C(0x438a7c91d416ca4d),
    UINT64_C(0xb60de3bcc5ea751c), UINT64_C(0xc99cab6aef6f58bc),
    UINT64_C(0x69a5ed92a72ee4ff), UINT64_C(0x5e7b329c1ed4ad71),
    UINT64_C(0x5fc0ac0800144885), UINT64_C(0x32db829239774eca),
    UINT64_C(0x0ade699c5830f310), UINT64_C(0x7cc5583b10415f21),
    UINT64_C(0x85df9ed2e166d64f), UINT64_C(0x6604df4fee32bcb1),
    /* Round 7 (partial) */
    UINT64_C(0xeb84f608da56ef48), UINT64_C(0xda608834c40e603d),
    UINT64_C(0x8f97fe408061f183), UINT64_C(0xa93f485c96f37b89),
    UINT64_C(0x6704e8ee8f18d563), UINT64_C(0xcee3e9ac1e072119),
    UINT64_C(0x510d0e65e2b470c1), UINT64_C(0xf6323f486b9038f0),
    UINT64_C(0x0b508cdeffa5ceef), UINT64_C(0xf2417089e4fb3cbd),
    UINT64_C(0x60e75c2890d15730), UINT64_C(0xa6217d8bf660f29c),
    /* Round 8 (partial) */
    UINT64_C(0x7159cd30c3ac118e), UINT64_C(0x839b4e8fafead540),
    UINT64_C(0x0d3f3e5e82920adc), UINT64_C(0x8f7d83bddee7bba8),
    UINT64_C(0x780f2243ea071d06), UINT64_C(0xeb915845f3de1634),
    UINT64_C(0xd19e120d26b6f386), UINT64_C(0x016ee53a7e5fecc6),
    UINT64_C(0xcb5fd54e7933e477), UINT64_C(0xacb8417879fd449f),
    UINT64_C(0x9c22190be7f74732), UINT64_C(0x5d693c1ba3ba3621),
    /* Round 9 (partial) */
    UINT64_C(0xdcef0797c2b69ec7), UINT64_C(0x3d639263da827b13),
    UINT64_C(0xe273fd971bc8d0e7), UINT64_C(0x418f02702d227ed5),
    UINT64_C(0x8c25fda3b503038c), UINT64_C(0x2cbaed4daec8c07c),
    UINT64_C(0x5f58e6afcdd6ddc2), UINT64_C(0x284650ac5e1b0eba),
    UINT64_C(0x635b337ee819dab5), UINT64_C(0x9f9a036ed4f2d49f),
    UINT64_C(0xb93e260cae5c170e), UINT64_C(0xb0a7eae879ddb76d),
    /* Round 10 (partial) */
    UINT64_C(0xd0762cbc8ca6570c), UINT64_C(0x34c6efb812b04bf5),
    UINT64_C(0x40bf0ab5fa14c112), UINT64_C(0xb6b570fc7c5740d3),
    UINT64_C(0x5a27b9002de33454), UINT64_C(0xb1a5b165b6d2b2d2),
    UINT64_C(0x8722e0ace9d1be22), UINT64_C(0x788ee3b37e5680fb),
    UINT64_C(0x14a726661551e284), UINT64_C(0x98b7672f9ef3b419),
    UINT64_C(0xbb93ae776bb30e3a), UINT64_C(0x28fd3b046380f850),
    /* Round 11 (partial) */
    UINT64_C(0x30a4680593258387), UINT64_C(0x337dc00c61bd9ce1),
    UINT64_C(0xd5eca244c7a4ff1d), UINT64_C(0x7762638264d279bd),
    UINT64_C(0xc1e434bedeefd767), UINT64_C(0x0299351a53b8ec22),
    UINT64_C(0xb2d456e4ad251b80), UINT64_C(0x3e9ed1fda49cea0b),
    UINT64_C(0x2972a92ba450bed8), UINT64_C(0x20216dd77be493de),
    UINT64_C(0xadffe8cf28449ec6), UINT64_C(0x1c4dbb1c4c27d243),
    /* Round 12 (partial) */
    UINT64_C(0x15a16a8a8322d458), UINT64_C(0x388a128b7fd9a609),
    UINT64_C(0x2300e5d6baedf0fb), UINT64_C(0x2f63aa8647e15104),
    UINT64_C(0xf1c36ce86ecec269), UINT64_C(0x27181125183970c9),
    UINT64_C(0xe584029370dca96d), UINT64_C(0x4d9bbc3e02f1cfb2),
    UINT64_C(0xea35bc29692af6f8), UINT64_C(0x18e21b4beabb4137),
    UINT64_C(0x1e3b9fc625b554f4), UINT64_C(0x25d64362697828fd),
    /* Round 13 (partial) */
    UINT64_C(0x5a3f1bb1c53a9645), UINT64_C(0xdb7f023869fb8d38),
    UINT64_C(0xb462065911d4e1fc), UINT64_C(0x49c24ae4437d8030),
    UINT64_C(0xd793862c112b0566), UINT64_C(0xaadd1106730d8feb),
    UINT64_C(0xc43b6e0e97b0d568), UINT64_C(0xe29024c18ee6fca2),
    UINT64_C(0x5e50c27535b88c66), UINT64_C(0x10383f20a4ff9a87),
    UINT64_C(0x38e8ee9d71a45af8), UINT64_C(0xdd5118375bf1a9b9),
    /* Round 14 (partial) */
    UINT64_C(0x775005982d74d7f7), UINT64_C(0x86ab99b4dde6c8b0),
    UINT64_C(0xb1204f603f51c080), UINT64_C(0xef61ac8470250ecf),
    UINT64_C(0x1bbcd90f132c603f), UINT64_C(0x0cd1dabd964db557),
    UINT64_C(0x11a3ae5beb9d1ec9), UINT64_C(0xf755bfeea585d11d),
    UINT64_C(0xa3b83250268ea4d7), UINT64_C(0x516306f4927c93af),
    UINT64_C(0xddb4ac49c9efa1da), UINT64_C(0x64bb6dec369d4418),
    /* Round 15 (partial) */
    UINT64_C(0xf9cc95c22b4c1fcc), UINT64_C(0x08d37f755f4ae9f6),
    UINT64_C(0xeec49b613478675b), UINT64_C(0xf143933aed25e0b0),
    UINT64_C(0xe4c5dd8255dfc622), UINT64_C(0xe7ad7756f193198e),
    UINT64_C(0x92c2318b87fff9cb), UINT64_C(0x739c25f8fd73596d),
    UINT64_C(0x5636cac9f16dfed0), UINT64_C(0xdd8f909a938e0172),
    UINT64_C(0xc6401fe115063f5b), UINT64_C(0x8ad97b33f1ac1455),
    /* Round 16 (partial) */
    UINT64_C(0x0c49366bb25e8513), UINT64_C(0x0784d3d2f1698309),
    UINT64_C(0x530fb67ea1809a81), UINT64_C(0x410492299bb01f49),
    UINT64_C(0x139542347424b9ac), UINT64_C(0x9cb0bd5ea1a1115e),
    UINT64_C(0x02e3f615c38f49a1), UINT64_C(0x985d4f4a9c5291ef),
    UINT64_C(0x775b9feafdcd26e7), UINT64_C(0x304265a6384f0f2d),
    UINT64_C(0x593664c39773012c), UINT64_C(0x4f0a2e5fb028f2ce),
    /* Round 17 (partial) */
    UINT64_C(0xdd611f1000c17442), UINT64_C(0xd8185f9adfea4fd0),
    UINT64_C(0xef87139ca9a3ab1e), UINT64_C(0x3ba71336c34ee133),
    UINT64_C(0x7d3a455d56b70238), UINT64_C(0x660d32e130182684),
    UINT64_C(0x297a863f48cd1f43), UINT64_C(0x90e0a736a751ebb7),
    UINT64_C(0x549f80ce550c4fd3), UINT64_C(0x0f73b2922f38bd64),
    UINT64_C(0x16bf1f73fb7a9c3f), UINT64_C(0x6d1f5a59005bec17),
    /* Round 18 (partial) */
    UINT64_C(0x02ff876fa5ef97c4), UINT64_C(0xc5cb72a2a51159b0),
    UINT64_C(0x8470f39d2d5c900e), UINT64_C(0x25abb3f1d39fcb76),
    UINT64_C(0x23eb8cc9b372442f), UINT64_C(0xd687ba55c64f6364),
    UINT64_C(0xda8d9e90fd8ff158), UINT64_C(0xe3cbdc7d2fe45ea7),
    UINT64_C(0xb9a8c9b3aee52297), UINT64_C(0xc0d28a5c10960bd3),
    UINT64_C(0x45d7ac9b68f71a34), UINT64_C(0xeeb76e397069e804),
    /* Round 19 (partial) */
    UINT64_C(0x3d06c8bd1514e2d9), UINT64_C(0x9c9c98207cb10767),
    UINT64_C(0x65700b51aedfb5ef), UINT64_C(0x911f451539869408),
    UINT64_C(0x7ae6849fbc3a0ec6), UINT64_C(0x3bb340eba06afe7e),
    UINT64_C(0xb46e9d8b682ea65e), UINT64_C(0x8dcf22f9a3b34356),
    UINT64_C(0x77bdaeda586257a7), UINT64_C(0xf19e400a5104d20d),
    UINT64_C(0xc368a348e46d950f), UINT64_C(0x9ef1cd60e679f284),
    /* Round 20 (partial) */
    UINT64_C(0xe89cd854d5d01d33), UINT64_C(0x5cd377dc8bb882a2),
    UINT64_C(0xa7b0fb7883eee860), UINT64_C(0x7684403ec392950d),
    UINT64_C(0x5fa3f06f4fed3b52), UINT64_C(0x8df57ac11bc04831),
    UINT64_C(0x2db01efa1e1e1897), UINT64_C(0x54846de4aadb9ca2),
    UINT64_C(0xba6745385893c784), UINT64_C(0x541d496344d2c75b),
    UINT64_C(0xe909678474e687fe), UINT64_C(0xdfe89923f6c9c2ff),
    /* Round 21 (partial) */
    UINT64_C(0xece5a71e0cfedc75), UINT64_C(0x5ff98fd5d51fe610),
    UINT64_C(0x83e8941918964615), UINT64_C(0x5922040b47f150c1),
    UINT64_C(0xf97d750e3dd94521), UINT64_C(0x5080d4c2b86f56d7),
    UINT64_C(0xa7de115b56c78d70), UINT64_C(0x6a9242ac87538194),
    UINT64_C(0xf7856ef7f9173e44), UINT64_C(0x2265fc92feb0dc09),
    UINT64_C(0x17dfc8e4f7ba8a57), UINT64_C(0x9001a64209f21db8),
    /* Round 22 (partial) */
    UINT64_C(0x90004c1371b893c5), UINT64_C(0xb932b7cf752e5545),
    UINT64_C(0xa0b1df81b6fe59fc), UINT64_C(0x8ef1dd26770af2c2),
    UINT64_C(0x0541a4f9cfbeed35), UINT64_C(0x9e61106178bfc530),
    UINT64_C(0xb3767e80935d8af2), UINT64_C(0x0098d5782065af06),
    UINT64_C(0x31d191cd5c1466c7), UINT64_C(0x410fefafa319ac9d),
    UINT64_C(0xbdf8f242e316c4ab), UINT64_C(0x9e8cd55b57637ed0),
    /* Round 23 (partial) */
    UINT64_C(0xde122bebe9a39368), UINT64_C(0x4d001fd58f002526),
    UINT64_C(0xca6637000eb4a9f8), UINT64_C(0x2f2339d624f91f78),
    UINT64_C(0x6d1a7918c80df518), UINT64_C(0xdf9a4939342308e9),
    UINT64_C(0xebc2151ee6c8398c), UINT64_C(0x03cc2ba8a1116515),
    UINT64_C(0xd341d037e840cf83), UINT64_C(0x387cb5d25af4afcc),
    UINT64_C(0xbba2515f22909e87), UINT64_C(0x7248fe7705f38e47),
    /* Round 24 (partial) */
    UINT64_C(0x4d61e56a525d225a), UINT64_C(0x262e963c8da05d3d),
    UINT64_C(0x59e89b094d220ec2), UINT64_C(0x055d5b52b78b9c5e),
    UINT64_C(0x82b27eb33514ef99), UINT64_C(0xd30094ca96b7ce7b),
    UINT64_C(0xcf5cb381cd0a1535), UINT64_C(0xfeed4db6919e5a7c),
    UINT64_C(0x41703f53753be59f), UINT64_C(0x5eeea940fcde8b6f),
    UINT64_C(0x4cd1f1b175100206), UINT64_C(0x4a20358574454ec0),
    /* Round 25 (partial) */
    UINT64_C(0x1478d361dbbf9fac), UINT64_C(0x6f02dc07d141875c),
    UINT64_C(0x296a202ed8e556a2), UINT64_C(0x2afd67999bf32ee5),
    UINT64_C(0x7acfd96efa95491d), UINT64_C(0x6798ba0c0abb2c6d),
    UINT64_C(0x34c6f57b26c92122), UINT64_C(0x5736e1bad206b5de),
    UINT64_C(0x20057d2a0056521b), UINT64_C(0x3dea5bd5d0578bd7),
    UINT64_C(0x16e50d897d4634ac), UINT64_C(0x29bff3ecb9b7a6e3),
    /* Round 26 (full) */
    UINT64_C(0x475cd3205a3bdcde), UINT64_C(0x18a42105c31b7e88),
    UINT64_C(0x023e7414af663068), UINT64_C(0x15147108121967d7),
    UINT64_C(0xe4a3dff1d7d6fef9), UINT64_C(0x01a8d1a588085737),
    UINT64_C(0x11b4c74eda62beef), UINT64_C(0xe587cc0d69a73346),
    UINT64_C(0x1ff7327017aa2a6e), UINT64_C(0x594e29c42473d06b),
    UINT64_C(0xf6f31db1899b12d5), UINT64_C(0xc02ac5e47312d3ca),
    /* Round 27 (full) */
    UINT64_C(0xe70201e960cb78b8), UINT64_C(0x6f90ff3b6a65f108),
    UINT64_C(0x42747a7245e7fa84), UINT64_C(0xd1f507e43ab749b2),
    UINT64_C(0x1c86d265f15750cd), UINT64_C(0x3996ce73dd832c1c),
    UINT64_C(0x8e7fba02983224bd), UINT64_C(0xba0dec7103255dd4),
    UINT64_C(0x9e9cbd781628fc5b), UINT64_C(0xdae8645996edd6a5),
    UINT64_C(0xdebe0853b1a1d378), UINT64_C(0xa49229d24d014343),
    /* Round 28 (full) */
    UINT64_C(0x7be5b9ffda905e1c), UINT64_C(0xa3c95eaec244aa30),
    UINT64_C(0x0230bca8f4df0544), UINT64_C(0x4135c2bebfe148c6),
    UINT64_C(0x166fc0cc438a3c72), UINT64_C(0x3762b59a8ae83efa),
    UINT64_C(0xe8928a4c89114750), UINT64_C(0x2a440b51a4945ee5),
    UINT64_C(0x80cefd2b7d99ff83), UINT64_C(0xbb9879c6e61fd62a),
    UINT64_C(0x6e7c8f1a84265034), UINT64_C(0x164bb2de1bbeddc8),
    /* Round 29 (full) */
    UINT64_C(0xf3c12fe54d5c653b), UINT64_C(0x40b9e922ed9771e2),
    UINT64_C(0x551f5b0fbe7b1840), UINT64_C(0x25032aa7c4cb1811),
    UINT64_C(0xaaed34074b164346), UINT64_C(0x8ffd96bbf9c9c81d),
    UINT64_C(0x70fc91eb5937085c), UINT64_C(0x7f795e2a5f915440),
    UINT64_C(0x4543d9df5476d3cb), UINT64_C(0xf172d73e004fc90d),
    UINT64_C(0xdfd1c4febcc81238), UINT64_C(0xbc8dfb627fe558fc),
};

/*
 * Poseidon permutation (non-optimized reference implementation)
 * 4 full rounds -> 22 partial rounds -> 4 full rounds
 */
void poseidon_permute(uint64_t state[POSEIDON_WIDTH])
{
    int round, i;
    const uint64_t *rc;

    /* First 4 full rounds */
    for (round = 0; round < POSEIDON_HALF_FULL_ROUNDS; round++) {
        rc = &ALL_ROUND_CONSTANTS[round * POSEIDON_WIDTH];
        for (i = 0; i < POSEIDON_WIDTH; i++)
            state[i] = gl_add(state[i], rc[i]);
        for (i = 0; i < POSEIDON_WIDTH; i++)
            state[i] = gl_pow7(state[i]);
        mds_multiply(state);
    }

    /* 22 partial rounds */
    for (round = POSEIDON_HALF_FULL_ROUNDS;
         round < POSEIDON_HALF_FULL_ROUNDS + POSEIDON_PARTIAL_ROUNDS;
         round++) {
        rc = &ALL_ROUND_CONSTANTS[round * POSEIDON_WIDTH];
        for (i = 0; i < POSEIDON_WIDTH; i++)
            state[i] = gl_add(state[i], rc[i]);
        state[0] = gl_pow7(state[0]); /* S-box only on element 0 */
        mds_multiply(state);
    }

    /* Last 4 full rounds */
    for (round = POSEIDON_HALF_FULL_ROUNDS + POSEIDON_PARTIAL_ROUNDS;
         round < POSEIDON_TOTAL_ROUNDS;
         round++) {
        rc = &ALL_ROUND_CONSTANTS[round * POSEIDON_WIDTH];
        for (i = 0; i < POSEIDON_WIDTH; i++)
            state[i] = gl_add(state[i], rc[i]);
        for (i = 0; i < POSEIDON_WIDTH; i++)
            state[i] = gl_pow7(state[i]);
        mds_multiply(state);
    }
}
