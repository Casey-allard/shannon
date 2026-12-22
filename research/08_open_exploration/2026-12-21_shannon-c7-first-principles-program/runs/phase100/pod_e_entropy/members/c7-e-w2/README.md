# p100-w2 — independent H_B / c12 certificates and counterexample search for B=n21,n24new,n30new

**Member:** c7-e-w2 (Pod E, Phase 100). **Scope:** recurrence-only; no Θ(C7) claim; EOH out of scope.
**Writes:** only under `runs/phase100/pod_e_entropy/members/c7-e-w2/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 0. Crucial corrected scope (W vs V)

`D_B` (the signed-kernel support) does **not** span `V=ker K_B`:

| B | n | rank K_B | dim V | |D_B| | dim W=span D_B | codim_V W |
|---|---:|---:|---:|---:|---:|---:|
| n21 | 21 | 7 | 14 | 7721 | **13** | 1 |
| n24new | 24 | 8 | 16 | 22755 | **14** | 2 |
| n30new | 30 | 10 | 20 | 355543 | **19** | 1 |

Therefore the **literal** `max_{a∉rowspace K_B} P_B(a·y=0)=1`: any functional vanishing on W but nonzero on V annihilates the whole support. This is *not* the useful H_B. We explicitly restrict to **a nonzero on W** (equivalently a not in the annihilator of D_B). All statements below use this corrected H_B. The pure-annihilator functionals must be handled separately; for rank(U|_W)≤1 see §5.

## 1. Exact constants / thresholds

Using the Phase98 tokens (`delta12=0.0035518952554370999029...`, `loss_min12=0.04854721834766851`; `delta21=0.0005953362599038391942...`, `loss_min21=0.05588606702367638`):

- `c12 = delta12/(delta12+loss_min12) = 0.06817573294040581425003844344166...`
- `H_thr12 = 1-c12 = 0.931824267059595949...`
- `c21 = delta21/(delta21+loss_min21) = 0.0105403942765867886621298737936...`
- `H_thr21 = 1-c21 = 0.9894596057234132...`

Values are in `outputs/consts_*.json`, `outputs/04_exact_H.json` (105-digit Decimal u computed from π/7 cos series, **Z includes the zero row and both signs**: `Z = 1 + 2 Σ_pairs u^{wt}`).

## 2. Counterexample search: none; Hmax = 0.909081019973525 for all three B

Independent hill-climb / ILS over projectivized W functionals (`scripts/02_H_search.py`, pure NumPy, fresh seed 1000201). All three B give the **same** maximum:

```
B=n21    H_B=0.9090810199735249   a_support physical coords {(1,1),(6,1)}
B=n24new H_B=0.9090810199735250   physical supports in n24: {(4,1),(9,1)}  (A-block coords 1,6)
B=n30new H_B=0.9090810199735250   physical supports in n30: {(10,1),(15,1)} (A-block coords 1,6)
```

The residue-weight distribution is identical across all three B: mass at 0 = 0.909081019973525, at ±1 = 0.029235..., at ±2 = 0.016224..., at ±3 = 0. Since each functional is `a=e_i+e_j` on two signed coordinates, only residues in {-2,-1,0,1,2} occur. Exact Decimal evaluation of the best candidates is in `outputs/04_exact_H.json`; exact `P_bad = 0.090918980026475... = 0.90908... complement`, identical for all B, exceeding c12 by `0.022743247086...`. **No counterexample** to H_B < H_thr12 was found. The max is far below both H_thr12 and H_thr21. (Search is heuristic evidence; rigorous certificates are below.)

## 3. Rigorous forced-zero branch-and-bound certificate for c12

Method (`scripts/03_forced_dfs.py`, C++ `scripts/dfs.cpp`, `scripts/dfs_coord.cpp`):
collapse ±pairs to one representative with pair mass `q(y)=2u^{wt(y)}/Z`; zero row contributes constant `1/Z` and is irrelevant to outside mass. Along a node, F = pairs forced zero (span basis), M = mass of pairs already chosen nonzero. Seeking `P_bad<c`, any undecided pair with `q>=c-M` must be zero, so force all such pairs into F. If `dim span F=dim W`, only the zero functional vanishes on F, contradiction → closed. Otherwise branch zero/nonzero. Add S-consistency pruning (if a pair chosen nonzero lies in span F, branch is impossible) and leaf enumeration: when codim `e=dim W - dim span F ≤ emax`, enumerate all projective functionals in F^⊥, check consistency with S, and evaluate exact weighted outside mass; if none has mass<c, close branch. A sound certificate requires `closed_end=0` and no counterexample.

### Results (c = c12, independent C++ implementation, own D/Z and own projected W coordinates)

| B | emax | nodes | closed_rank | closed_leaf | closed_end | pruned_S | counterexample | proved | elapsed |
|---|---:|---:|---:|---:|---:|---:|---|---|---:|
| n21 | 3 | 3205 | 0 | 74 | 0 | 1529 | none | **true** | 0.032 s |
| n24new | 3 | 15239 | 0 | 284 | 0 | 7336 | none | **true** | 0.248 s |
| n30new | 3 | ≥4.0M (in progress / capped) | — | — | 0 | — | none found | **not closed by this member at finalize** | — |

Outputs `outputs/06_coord_n21_c12_w3order.json`, `outputs/06_coord_n24new_c12.json`; n30 run log/output `outputs/06_coord_n30new_c12_emax3.json` (may be empty/in-progress). `min_gap_force` / `min_gap_prune` are >1e-5 for n21/n24, so long-double comparison is harmless; exact Decimal values are in `consts_*.json` and `04_exact_H.json`. Note: an earlier C++ run for n21 (own pair order, no S-skip bug fixed) also proved `P_bad>=c12` with 787255 nodes, closed_end=0, stored in `outputs/03_dfs_n21_c12.json`.

**Rigorous conclusion available from this member:** for B=n21 and B=n24new, every nonzero functional on `W=span(D_B)` has `P_B(a·y≠0) >= c12 = 0.06817573294...`, hence `H_B <= H_thr12 = 0.931824267...`. For B=n30new the same inequality is supported by heuristic max H=0.909081 and an unfinished forced-zero run; **not certified here**.

## 4. Rank≥2 outer-map theorem using these bounds

Let `K_new=[[U,K_A],[K_B,0]]`, y=B first, x=A last, and `T=U|_W`. If `rank(T)≥2`:
- Choose `β` annihilating `t_A` (a hyperplane in F7^{rA}); the image of `β↦U^Tβ` has dimension at least rank(T)−1≥1, so some such β gives `a=U^Tβ` nonzero on W.
- For every y∈D_B with `a·y≠0`, `β·Uy≠0`, so target `−Uy ∉ span(t_A)`; outer loss ≥ `loss_min_A`.
- For y with `a·y=0`, target is 0, and in fact target in `{0,±t_A}` only matters; gain ≤δ_A.
- Thus expected gain `G ≤ δ_A(1−P_bad) − loss_min_A P_bad`, which is <0 whenever `P_bad > δ_A/(δ_A+loss_min_A)=c_A`. This holds for outer A=n21 (`c21=.010540...`) and A=n12 (`c12=.0681757...`) whenever the B bound holds.

Consequently if `H_B≤H_thr12` (proved for n21,n24new; evidence/not closed for n30new), **no rank(T)≥2 map with these B and outer A∈{n21,n12} can improve the additive value** `R_B(0)+R_A(0)` (gain strictly negative). This is the rigorous H_B use requested.

## 5. rank(U|_W)≤1 — separate handling (not covered by H bound)

Since D_B spans W, Uy depends only on `T=U|_W`.

- **rank T=0:** `Uy=0` for all y∈D_B, hence every target is 0 and `R_new=R_B+R_A(0)` exactly (additive baseline). No change, no p-raise.
- **rank T=1:** `Uy = φ(y)·v` for a nonzero functional φ∈W* and nonzero vector v∈F7^{rA}. If `v∉span(t_A)`, all nonzero targets lie outside the only low coset pair; `R_new≥` additive baseline (nonpositive gain). If `v∈span(t_A)`, `Uy` is always inside `span(t_A)`; the map is an effective rank-1 functional on W (possibly with scaled `t_A` direction), so its gain is bounded by a rank-1 optimization over W* (not by P_bad). This is the **p-raise / effective rank-1 channel** case; the pure-annihilator functionals `a∈W^⊥` lie here (U(D_B)⊂span(t_A)). It must be analyzed separately via rank-1 fixed-point/p* invariance (Phase98/99 found no rank1 map raising effective p beyond p*=0.5260475418; best coordinate gain on n21 was 0.00029579490119 <δ21). We make no claim that the H_B certificate rules this case out.

No counterexample candidate was constructed because search found H_B≈0.909081 well below both thresholds; hence no new rank/D/hit/Decimal/rate candidate.

## Files

- Scripts: `scripts/01_build_D.py` (independent signed-kernel construction), `02_H_search.py` (hill-climb/ILS), `03_forced_dfs.py` (Python forced-zero), `03_export_dfs_inputs.py`, `03_export...` helper, `dfs.cpp` (C++ early forced-zero), `dfs_coord.cpp` (C++ coordinate+S-pruning+leaf certificate), `04_exact_H.py`, `w3copy_06.py` (peer-script diagnostic, not used for final claims).
- Outputs: `outputs/01_build_D.json`, `02_H_search.json`, `04_exact_H.json`, `06_coord_n21_c12_w3order.json`, `06_coord_n24new_c12.json`, `06_coord_n30new_c12_emax3.json`/log, `03_dfs_n21_c12.json`, D/H npz caches, `dfs_input_*`, `meta_*`, `consts_*`.
- `submission.json`, `submission.md`.

**Caveat:** recurrence-only; finite B certificates; n30new c12 remains open within this member; no global Theta/EOH claim.
