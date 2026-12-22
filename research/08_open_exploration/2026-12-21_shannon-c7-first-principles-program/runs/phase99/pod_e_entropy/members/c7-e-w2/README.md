# p99-w2 — actual structured n63 spectrum/min/rate, n42/n21 conditional optimization, multi-column p*>p* search

**Member:** c7-e-w2 (Pod E, Phase 99). **Status:** FINALIZED. **Scope:** recurrence-only; no Θ(C7) claim; EOH out of scope.
**Writes:** only under `runs/phase99/pod_e_entropy/members/c7-e-w2/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Bottom line

1. **Baseline reproduced.** The Phase97 n63 record `F2[A=n21](B=n42,k=13,pmax_j=55)` is realized with **U column j=34** in B=n42 (the pmax coordinate of n42; `k=13` is the new A-block pmax coordinate, not the U column). Its actual structured `R63(0)=2.8400864301790019...` reproduces the Phase97 exact Decimal record to `3.76e-157` (150-digit token precision). The earlier preliminary j=13 reading (`2.840119953...`) was the wrong U column and is corrected/superseded.
2. **Actual n63 structured min (baseline j42=10,j63=34):** `R63_min=2.839491093919098...` at `t=±t*`, `s=0`, `u=0`, giving **`delta63=delta21=0.000595336259903839...` exactly**, ideal rate `0.045071287205065...<gamma21`, but **effective rate at actual p*_63=p*21 is `0.0450757659524275... > gamma21` by `3.07143282e-7`**, and required p is `0.558550226556... > p*`.
3. **Optimized over all single-column constructions** (all 21 n42 coupling columns j42 × all 42 n63 U columns; full structured minima over all `(u,s,t)∈F7^21` reduced exactly to scalar candidates via the loss gap): no strict improvement over `gamma21` exists. Several candidates beat `gamma21` **ideally** (e.g. n63 tie below has ideal `0.0450699649...`), but every candidate has `p*_A=p*21` and effective rate at p* `>=gamma21`. Best effective is an **exact tie** at `gamma21` (200-digit diff `0E-199`), not a strict beat.
4. **Multi-coset / multi-column:** no map raising effective p>p* was found. Rank-1 ILS (240+ starts on n21 coset0), sparse multi-column ILS (supports 2–4), and all single-column n42/n63 q-vector fixed points give `p*_A=p*21` (float diff 1e-16), `H(p*21)=p*21`. Best pmax13 found is `0.52546900161<p*`. Rigorous rate bound: any map placing probability mass `>0.00530336` outside `{0,±t*}` cannot beat the best coordinate gain on n21 coset0.

## 1. Structure and exact reduction

For `K_new=[[U,K_A],[K_B,0]]`, `U[:,j]=-t*`, `y∈D_B`:
`R_new(tA,tB)=R_B(tB)+Σ_v P_{tB}(y_j=v) R_A(tA+v t*)`.
For n42 (`A=n21,B=n21,j42`): `(s,t)` target, `z~π_t`, `x|z~π_{s+z_{j42}t*}`; `R42(s,t)=R21(t)+Σ_w P_t(z_{j42}=w)R21(s+w t*)`. `Z21` is constant across cosets (hit), so `Z42,Z63` are constant by recursion and `z` has marginal `π_t` independent of s.

For n63 (`A=n21,B=n42,j63`): `R63(u,s,t)=R21(t)+H_{j42}(t,s)+M_{j42,j63}(t,s,u)`, where
`H=Σ_w P_t(z_{j42}=w)R21(s+w t*)`, `M=Σ_v P_{(s,t)}(y^{n42}_{j63}=v)R21(u+v t*)`.
n21 spectrum has only `±t*` below `R0`, all other cosets `≥R0+0.055886`; hence for fixed t the minimizers in s and u lie in `{a t*: a=-2..2}` (outside, every shifted argument is a high-loss coset and the value exceeds `R0≥` the a=0 value). This makes the minimum over the full `7^21` coset space exact and tractable. Group-algebra coordinate marginals `W_v(t)` were validated against MITM coset tables to `8.9e-16`.

## 2. Baseline n63 (Phase97 record) and correction

- n42 pmax coordinate is `j=34` (`21+13` in x-block), pmax `0.5227389042557563`; DP op `k=13` is `argmax` over A coordinates and `pmax_j=42+13=55` in n63. U column must be B's pmax coordinate `j=34`; using `j=13` (z-block) gives `R63(0)=2.840119953...`, the preliminary discrepancy flagged by PodV/parent.
- Baseline calculations: `R63(0)=2.840086430179001913...` (exact tokens), `R63_min=2.839491093919098074...`, `delta63=delta21=0.000595336259903839...`.
- Baseline q-vectors: `p*_63=p*21=0.526047541800843515...`, `H(p*21)=p*21`, max q0 `=0.5256725652747726` equals Phase97 DP pmax. Effective rate `(R63(0)-delta63*p*)/63=0.045075765952427533...`, gap to gamma21 `+3.071432822e-7`; required p for gamma21 `0.558550226556`, ideal `0.0450712872050650`, gap `-4.17160408e-6`.

## 3. Optimized candidates and tie family

Exact Decimal identities (200-digit) were computed from 150-digit Phase97 tokens.

| candidate | R(0) | Rmin | delta | ideal rate / gap to gamma21 | effective at p* / gap | required p |
|---|---:|---:|---:|---|---|---|
| n63 baseline j42=10,j63=34 | 2.840086430179001913 | 2.839491093919098074 | 0.000595336259903839 | 0.0450712872050650 / -4.1716e-6 | 0.0450757659524275 / +3.0714e-7 | 0.558550226556 |
| n63 z j42=10,j63=13 | 2.840119953386941 | 2.839457146115314 | 0.0006628072716266 | 0.0450707483510371 / -4.7105e-6 | 0.0450757346865240 / +2.7588e-7 | 0.552269756919 |
| n63 z j42=10,j63=15 | 2.84016492965697 | 2.839471218078987 | 0.000693711577982 | gap -4.4871e-6 | 0.0450761905... / +7.32e-7 | 0.5925 |
| n42 j42=13 | 1.893517938120029375 | 1.892855130848405233 | 0.000662807271624142 | 0.0450679793059144 / -7.4795e-6 | **equals gamma21 exactly** (diff 0E-199) | =p* exactly |
| n63 z tie j42=13,j63=13 | 2.840138066071939542 | 2.839407787788595098 | 0.000730278283344445 | 0.0450699648855333 / -5.4939e-6 | **equals gamma21 exactly** | =p* exactly |
| n63 x tie j42=13,j63=34 | 2.840106595621832260 | 2.839436141684400635 | 0.000670453937431624 | gap -5.04386e-6 | **equals gamma21 exactly** | =p* exactly |

All 21 n42 j and all 231 n63 z-block pairs were scanned analytically/vectorized; x-block full minima were computed for j42∈{13,10,9,15,4,8,12}×all 21 l. Only ties with exact identity (`q0/(1-lambda)=p*`) occur at j=13 compositions; no strict effective rate <gamma21 was found. Example exact tie identity: for j42=j63=13, `R0=3R0_21-2δ21 q0_13`, `Rmin=3R0_21-δ21(1+2 qt_13)`, `delta63=δ21(1+2λ)`, and `R0-delta63 p* = 3(R0_21-δ21 p*)=63 gamma21` exactly.

## 4. Multi-coset / multi-column maps and p>p* bounds

- Single-column all j: `p*_A=p*21` (within 1e-16), `H(p*21)=p*21`, max q0<p*; no effective-p raise.
- n21 coset0 `D0` size 7721, `R0=.9468978101681138`, best coordinate gain j=10 `0.000295794901190844`, `loss_min(other cosets)=0.05588606702368182`.
- **Rigorous threshold:** any map U with `P(Uy∉{0,±t*}) ≥ 0.005303362546` cannot beat coordinate gain at zero coset (since `G≤δ(1-Pout)-(Δ)Pout`).
- **Rank-1 ILS** (240 random + coordinate starts on n21 coset0): best gain `0.000295794901190845` = coordinate10, no beat; best `pmax13=0.5254690016112022<p*`.
- **Sparse multi-column ILS** (supports 2–4, 42 starts): best gain equals rank-1/coordinate; best `pmax13=0.5254690016<p*`; no multi-column map raised p above p* or beat coordinate gain.
- **Caveat:** per-coordinate max marginal over all n21 cosets can exceed p* (e.g. coord11/16/17 up to .77048; 436,978 cosets have q13>p*), but all such cosets lie in the high-loss region (R≥R0+0.055886), so pmax alone is not a rate bound. Our global-map negative is heuristic+threshold, not a proof over all maps.

## 5. Exact validation

- Ranks (exact F7 RREF): n21 rank7; n42 j10/j13 rank14; n63 baseline and scanned candidates rank21 (=n/3).
- D sizes exact integer: n21 cosets 7721 (0),7517(±t*); n42 size 58,460,833 (matches Phase97); n63 baseline j42=10,j63=34 size 443,581,757,513 (matches Phase97 record); tie j42=13,j63=13 size 442,708,930,457; all scanned counts in `outputs/11_exact_rank_D.json`.
- Hit/Z: n21 `Z` constant across cosets to rel 8.2e-160 between exact Decimal R0/Rt tokens, group-algebra Pall rel spread 4.54e-16; n42/n63 Z constant by recursion. Thus constructed codes are hitting to audited precision.
- Decimal: baseline exact R63(0) vs Phase97 exact record diff `-3.759e-157`; all tie effective differences `0E-199`.

## Files

Scripts: `scripts/01_n63_probe.py`, `02_n63_min.py` (preliminary z-block diagnostic), `03_n63_xblock.py` (corrected baseline j=34 + z-block), `04_scan_j.py`, `05_scan_n42_pairs.py`, `06_qvectors_pstar.py`, `07_qmax_all.py`, `08_exact_decimal.py`, `09_baseline_q.py`, `10_multimap.py`, `11_exact_rank_D.py`, `12_xblock_fullscan.py`, `13_bounds.py`, `14_hit_and_xblock_tie.py`, `probe0.py`.
Outputs: matching `outputs/*.json` plus cached group-algebra arrays `outputs/n21_*.npy`; `submission.json`, `submission.md`. All writes confined here. Recurrence-only caveat: this is not a Θ(C7) result.
