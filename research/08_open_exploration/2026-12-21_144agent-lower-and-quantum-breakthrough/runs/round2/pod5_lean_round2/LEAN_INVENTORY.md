# Pod 5 Round-2 clean Lean inventory (R2-7)

Timeline `tree-cf3b9aaf4be9b9c1` · tasks `lq-pod5,lq-reallocate` · shared `task-34`

- Agents: **24** (1 lead + 23 workers)
- Complete clean agent dirs: **24/24**
- Primary modules compiled/kernel-clean: **24**
- Declarations with `#print axioms`: **391** (68 axiom-free)
- Axiom union: `['Classical.choice', 'Quot.sound', 'propext']` (allowed `['propext', 'Classical.choice', 'Quot.sound']`)
- Forbidden static hits: **0**; non-Init imports: **0**; `#eval` lines in primaries: **0**
- Shared verifier v1.1.0 on 24 manifests (lead run): **{'accepted_as_certificate': 24, 'checked': 24, 'failed': 0, 'passed': 24}**
- w23 fix: single-prime `Pod5.p5FloorLemma_indep'` present = **True**, double-prime present = **False**

| agent | primary | decls | axiom-free | axioms | static hits | #eval in primary | verifier | complete |
|---|---|---:|---:|---|---:|---:|---|---|
| `lq-pod5` | `Pod5Master.lean` | 32 | 1 | Classical.choice, Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w01` | `lq-p5-w01.lean` | 10 | 1 | Classical.choice, Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w02` | `lq-p5-w02.lean` | 17 | 1 | Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w03` | `lq-p5-w03.lean` | 13 | 0 | Classical.choice, Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w04` | `lq-p5-w04.lean` | 13 | 0 | Classical.choice, Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w05` | `lq-p5-w05.lean` | 10 | 1 | Classical.choice, Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w06` | `lq-p5-w06.lean` | 6 | 0 | Classical.choice, Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w07` | `lq-p5-w07.lean` | 6 | 0 | Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w08` | `lq-p5-w08.lean` | 11 | 0 | Classical.choice, Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w09` | `lq-p5-w09.lean` | 12 | 0 | Classical.choice, Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w10` | `lq-p5-w10.lean` | 12 | 4 | Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w11` | `lq-p5-w11.lean` | 19 | 0 | Classical.choice, Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w12` | `lq-p5-w12.lean` | 36 | 2 | Classical.choice, Quot.sound, propext | 0 | 0 | verified | yes |
| `lq-p5-w13` | `lq-p5-w13.lean` | 32 | 32 | none | 0 | — | verified | yes |
| `lq-p5-w14` | `lq-p5-w14.lean` | 14 | 0 | Classical.choice, Quot.sound, propext | 0 | 0 | verified | yes |
| `lq-p5-w15` | `lq-p5-w15.lean` | 2 | 0 | Classical.choice, Quot.sound, propext | 0 | 0 | verified | yes |
| `lq-p5-w16` | `lq-p5-w16.lean` | 17 | 0 | Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w17` | `lq-p5-w17.lean` | 24 | 1 | Classical.choice, Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w18` | `lq-p5-w18.lean` | 10 | 5 | Quot.sound, propext | 0 | 0 | verified | yes |
| `lq-p5-w19` | `lq-p5-w19.lean` | 16 | 0 | Classical.choice, Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w20` | `lq-p5-w20.lean` | 21 | 1 | Classical.choice, Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w21` | `lq-p5-w21.lean` | 25 | 14 | propext | 0 | — | verified | yes |
| `lq-p5-w22` | `lq-p5-w22.lean` | 20 | 4 | Quot.sound, propext | 0 | — | verified | yes |
| `lq-p5-w23` | `lq-p5-w23.lean` | 13 | 1 | Quot.sound, propext | 0 | — | verified | yes |

## Per-agent details

### `lq-pod5`
- primary `agents/lq-pod5/Pod5Master.lean` sha256 `a9ca1957c7b0d847…`
- declarations 32; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w01`
- primary `agents/lq-p5-w01/lq-p5-w01.lean` sha256 `25dcd25b3d5fedcf…`
- declarations 10; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w02`
- primary `agents/lq-p5-w02/lq-p5-w02.lean` sha256 `4a64a108c96fb07c…`
- declarations 17; axiom union `['Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w03`
- primary `agents/lq-p5-w03/lq-p5-w03.lean` sha256 `5fb05c00ccdeffd4…`
- declarations 13; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w04`
- primary `agents/lq-p5-w04/lq-p5-w04.lean` sha256 `4365d7251e6d1d23…`
- declarations 13; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w05`
- primary `agents/lq-p5-w05/lq-p5-w05.lean` sha256 `74a1c7d828cd728b…`
- declarations 10; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w06`
- primary `agents/lq-p5-w06/lq-p5-w06.lean` sha256 `00b12f6e6650180c…`
- declarations 6; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w07`
- primary `agents/lq-p5-w07/lq-p5-w07.lean` sha256 `566b814be48c73b9…`
- declarations 6; axiom union `['Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w08`
- primary `agents/lq-p5-w08/lq-p5-w08.lean` sha256 `cd7774d270d36486…`
- declarations 11; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w09`
- primary `agents/lq-p5-w09/lq-p5-w09.lean` sha256 `d6e03e73c412a33c…`
- declarations 12; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w10`
- primary `agents/lq-p5-w10/lq-p5-w10.lean` sha256 `a593f7a25314c185…`
- declarations 12; axiom union `['Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w11`
- primary `agents/lq-p5-w11/lq-p5-w11.lean` sha256 `131d46947122d85b…`
- declarations 19; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w12`
- primary `agents/lq-p5-w12/lq-p5-w12.lean` sha256 `841fe89e1aa09f3a…`
- declarations 36; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True
- non-proof diagnostics moved to `agents/lq-p5-w12/diagnostics/eval_receipts.lean`

### `lq-p5-w13`
- primary `agents/lq-p5-w13/lq-p5-w13.lean` sha256 `4261ba9a484e1e75…`
- declarations 32; axiom union `[]`; imports `['Init']`
- manifest declarations match compile log: True

### `lq-p5-w14`
- primary `agents/lq-p5-w14/lq-p5-w14.lean` sha256 `aab7ab7cce0573e4…`
- declarations 14; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True
- non-proof diagnostics moved to `agents/lq-p5-w14/diagnostics/eval_receipts.lean`

### `lq-p5-w15`
- primary `agents/lq-p5-w15/lq-p5-w15.lean` sha256 `1124dca9a0eba3bc…`
- declarations 2; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True
- non-proof diagnostics moved to `agents/lq-p5-w15/diagnostics/eval_receipts.lean`

### `lq-p5-w16`
- primary `agents/lq-p5-w16/lq-p5-w16.lean` sha256 `8e9d3c9b220893e9…`
- declarations 17; axiom union `['Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w17`
- primary `agents/lq-p5-w17/lq-p5-w17.lean` sha256 `5ec11c6be011bc4b…`
- declarations 24; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w18`
- primary `agents/lq-p5-w18/lq-p5-w18.lean` sha256 `56930193c521413f…`
- declarations 10; axiom union `['Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True
- non-proof diagnostics moved to `agents/lq-p5-w18/diagnostics/eval_receipts.lean`
- honest scope: 100-point kernel subset p5SeedD5Sub_packing only; full 367-point decide NOT claimed; #eval receipts moved to diagnostics (non-proof).

### `lq-p5-w19`
- primary `agents/lq-p5-w19/lq-p5-w19.lean` sha256 `222119b79cffb368…`
- declarations 16; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w20`
- primary `agents/lq-p5-w20/lq-p5-w20.lean` sha256 `9bea4eb4ff79f731…`
- declarations 21; axiom union `['Classical.choice', 'Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w21`
- primary `agents/lq-p5-w21/lq-p5-w21.lean` sha256 `2c2d43b33b1a7ea7…`
- declarations 25; axiom union `['propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w22`
- primary `agents/lq-p5-w22/lq-p5-w22.lean` sha256 `a5440d66a9bebd7b…`
- declarations 20; axiom union `['Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True

### `lq-p5-w23`
- primary `agents/lq-p5-w23/lq-p5-w23.lean` sha256 `b3b3065d3f8d410d…`
- declarations 13; axiom union `['Quot.sound', 'propext']`; imports `['Init', 'Init.Omega']`
- manifest declarations match compile log: True
- fix: Round-1 parser artefact Pod5.p5FloorLemma_indep'' (double prime) removed; manifest now declares actual Pod5.p5FloorLemma_indep' (single prime).

