# Poseidon Backend Implementation Review

I reviewed this branch against the original task requirements and checked implementation/requirement alignment.

## Overall assessment

- The branch includes the main deliverables: Poseidon (Goldilocks) core implementation, SPHINCS+ hash interface integration, parameter addition, and related tests. It builds and tests successfully with `PARAMS=sphincs-poseidon-128s THASH=simple`.
- However, it is **not fully compliant with the original constraint**: “do not modify existing files under `ref/` (add-only),” because `ref/Makefile` was modified.
- Also, based on the requirement wording, there is a possible interpretation gap: **domain tag usage does not cover the full `0x01..0x06` range**.

## Requirement compliance check

### Phase 1: Poseidon core

- `ref/poseidon_goldilocks.h` and `ref/poseidon_goldilocks.c` were added.
- `gl_mul` uses `__uint128_t`, matching the overflow-safety requirement.
- `poseidon_permute` vector tests are present (`ref/test/poseidon.c`).

### Phase 2: SPHINCS+ interface

- `ref/hash_poseidon.c` and `ref/thash_poseidon_simple.c` were added.
- `hash.h` / `thash.h` interface requirements are implemented.
- Domain tags currently use `0x01..0x04`; `0x05` and `0x06` are not used.

### Phase 3: Params + Makefile

- `ref/params/params-sphincs-poseidon-128s.h` was added with `SPX_N=16`.
- `ref/Makefile` includes support for `sphincs-poseidon-128s`.

### Phase 4: Tests

- Poseidon permutation compatibility tests are included.
- Sign/verify round-trip can be exercised through `test/spx`.
- KAT generation is available through `PQCgenKAT_sign`.

## Findings / review notes

1. **Constraint mismatch (requirement-level)**
   - The original rule said add-only under `ref/`, but `ref/Makefile` is modified.
   - If strict compliance is required, integration should be reworked without editing existing `ref/` files (e.g., separate build wiring).

2. **Domain-tag interpretation risk**
   - The requirement states distinct domain tags in the range `0x01..0x06`.
   - Current implementation uses only `0x01..0x04`; depending on interpretation, this may be considered incomplete.
   - To avoid ambiguity, either clarify the requirement (“unique tags for currently implemented functions only”) or provide an explicit 0x01..0x06 allocation plan.

3. **Implementation note (future robustness)**
   - `poseidon_hash_bytes()` caps internal element buffering at 256 and truncates beyond that.
   - This likely does not affect current SPHINCS+ internal paths, but safer options are explicit error handling or true streaming absorption.

## Validation commands

- `make -C ref tests PARAMS=sphincs-poseidon-128s THASH=simple`
- `make -C ref test PARAMS=sphincs-poseidon-128s THASH=simple`

These commands succeeded in local verification.
