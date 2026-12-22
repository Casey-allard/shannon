# Phase 53 / Pod S / worker `c7-s-w1` — broadcast n21 shears from n18 n9phi²

**Write scope:** only `runs/phase53/pod_s_spectral/w1_n21_from_bestn18/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Set up the n21 rank-1 shear family from the n18 best record **n9bestRphi²**:
K18 = block diag of n9bestRphi rows (rank6, D=1681); K21 rows `[K18_i | s_i,0,0] i=1..6 + [0_18|1,2,3]`, s∈F7^6 (117649 effective shears). Factored preimages make D21 cheap: D21 = D9_kernel×D9_kernel×{0} ∪ pre(sA)×pre(sB)×{+v} ∪ pre(−sA)×pre(−sB)×{−v}; D9 kernel=41, preimage counts39–64, **D21=1681+2 c(sA)c(sB)** (sampled D range4723–9873).
**Evaluated 3354 unique s of 117649** in broad structured/random parallel scan (114.32 s, 8 CPUs): **best R_phi remains s=0 baseline 1.011856245252067**; no sampled shear lower than s0, none below current n21 best `.998936099358`, n18 `.859365582278`, or n12 `.569253308209`; no R_phi≤0.
- s0 D=5043, R2=.604154186391844, R_J=.486510357364016, R_full=−.013037673952462, E[a]=6.566823679618614, target=3.866956903557718, C_full=.021196499484249 (matches lead additive baseline within ~2e−11; validated).
- Best R2 in sampled set **.539781145691350** at s=[0,0,0,1,4,5], D=5945, R_phi=1.098003548235195, RJ=.402254925119, Rfull=−.175628283895, Ea6.902660643227,target4.064718733059,Cfull.020463950579 (no Rphi beat).
- Best K21 witness (s0) validated: **rank7, hitting all823542 nonzero bad0**; full rows in `outputs/02_validate_best_n21.json`.

## 1. Construction/factorization

- K9=n9bestRphi rows; K18=diag(K9,K9); its D18 kernel size41²=1681.
- D9all=3^9=19683 map under K9 to F7³; kernel preimage41; all343 syndrome counts39–64.
- For s=(sA,sB)∈F7³×F7³: K21 δ+φδ3=0 with δ3∈D3∩L3⊥={0,±v}; preimage under K18 factors as product of n9 preimages; D21 sizes exact formula; max/min sampled above.
- Fast vectorized stats from Phase52 (`fast_stats.py` validated against Phase36 `p36.stats` at s0/random n18) used. Parallel `multiprocessing` fork over8 CPUs.

## 2. Scan coverage (`outputs/01_n21_broad_scan.json`, 3354 evals, 114.32 s)

Candidate families (all deduped):
- s0; all 6×6 single-coordinate nonzero directions (30);
- all s∈{0,±1}^6 (729);
- block-diagonal families varying one n9 block alone (sA,0)/(0,sB), sA=sB, sA=−sB for all343 values each (~1372);
- 1100 uniform random F7^6 +500 random sparse-support1–4 values1..6.
Total **3354 unique**; top20 R_phi all ≥ s0; none below `.998936099358` or `.859365582278` or `.569253308209`. All R_phi positive; R2 positive all rows? best R2 .53978; no negative R2 observed? likely R2 positive in sampled; report no R_phi≤0; R_full negative at s0 allowed relaxation.

## 3. Best K21 witness rows (s=[0,0,0,0,0,0], L=(1,2,3))

```
[6,4,4,4,2,1,3,6,0, 0,0,0,0,0,0,0,0,0, 0,0,0]
[6,6,1,4,2,2,0,3,4, 0,0,0,0,0,0,0,0,0, 0,0,0]
[0,0,0,0,0,0,1,2,3, 0,0,0,0,0,0,0,0,0, 0,0,0]
[0,0,0,0,0,0,0,0,0, 6,4,4,4,2,1,3,6,0, 0,0,0]
[0,0,0,0,0,0,0,0,0, 6,6,1,4,2,2,0,3,4, 0,0,0]
[0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,1,2,3, 0,0,0]
[0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0, 1,2,3]
```
rank7; all7^7=823543 coefficients checked: 823542 nonzero, **hitting_bad=0**; D=5043; values above. This is the direct product n9bestRphi²⊗H3 baseline, not a new lower shear.

## 4. Limits / wrap status

- Coverage **3354/117649** (2.85%) broad structured+random; full sweep not completed (estimated ~17min on8 cores even with vectorized stats; no long run after wrap). No local coordinate orders/permutations/signs/hermitian edits or L-line rescans on n21 due wrap. L-choice equivalence (hitting L, v_L; v0≠0 gives same syndrome collection as s runs allF7^6, v0=0 only syndrome0=s0) noted not rescanned.
- No beat of `.998936099358`, `.859365582278`, or `.569253308209`; no R_phi≤0; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/01_n21_broad_scan.py` — factored D21 construction + parallel structured/random scan (3354 evals,114.32 s); uses copied/imported Phase52 `fast_stats.py`.
- `outputs/01_n21_broad_scan.json` (3354 rows+top20), `02_validate_best_n21.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
