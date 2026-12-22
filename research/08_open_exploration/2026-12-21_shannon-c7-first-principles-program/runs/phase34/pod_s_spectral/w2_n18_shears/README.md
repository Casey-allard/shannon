# Phase 34 / Pod S / c7-s-w2 — n18 rank-1 shears of n15 block hitting K15

**Write scope:** this directory only (`runs/phase34/pod_s_spectral/w2_n18_shears/`).
No git/installs/pycache/other-pod writes.  Correct Phase29 D-trie; numpy-vectorized
evaluation validated against generic eval_D to ~1e-13 and baseline additivity.

## Construction / hitting / exact s-reduction

K15 is block-diagonal `K6 ⊕ K9` (basis rows length15).  K18 generator rows:
`(v_i | φ_i)` i=1..5 with `φ_i∈F7^3`, plus `(0_15 | L)`, `L=(1,2,3)`.
Every shear is hitting: t≠0 last block is nonzero multiple of L, hits {3,4};
t=0 nonzero K15 hits.  Full 6×18 witnesses brute-verified rank6 and hitting True
(vectorized all 7^6−1=117648 combinations).

**Exact reduction:** D18=K⊥∩{0,±1}^18 uses only d3∈D3∩L⊥={0,±v}, v=(1,1,6).
Hence D18 and all values depend on φ only through **s_i=φ_i·v ∈F7 (i=1..5)**:
`s∈F7^5` (16,807 possibilities) not F7^15; `φ_i=(s_i,0,0)` realizes it.  For each
s, D18 is union over d3=0,±v of syndrome-solution products S6[t6]×S9[t9]×{d3}
(syndrome maps precomputed on729/19683 ternary vectors).  φ=0 is direct split.

## K15 keys / baselines (φ=0)

| key | D18 | R2 | Rphi | R_J | Rfull | Ea |
|---|---:|---:|---:|---:|---:|---:|
|n6bestR2⊕n9bestR2|1287|.109497402081|.996344287930|.048859725646|.132598107036|5.335883476|
|n6bestR2⊕n9bestRphi|1353|.364658130966|.909595504277|.272311868883|.082277879647|5.435927379|
|n6lead⊕n9bestR2|1521|.277795442882|.997742288312|.166077407888|.019079995139|5.577779108|
|n6lead⊕n9bestRphi|1599|.532956171766|.910993504660|.389529551126|-.031240232250|5.677823010|

First key baseline matches n15 R2 .028246190993+line .081251211089=.109497402081 and
Rphi additive; other direct sums similarly validated.

## Search: sparse + random + hillclimb over s (not exhaustive all16807)

Per key: all s with support≤2 (390 vectors), 600 random s, R2/Rphi hillclimb via
single-coordinate s edits; total **4,064 evaluations** (1066/1008/1002/988 per key).

| key | best R2 (s) | R2 | Rphi at best | best Rphi (s) | best Rphi | R2 at best |
|---|---:|---:|---:|---|---:|---:|
|n6bestR2⊕n9bestR2|[6,2,0,0,0]|**.040016962912**|1.005353456| [0,0,2,4,4]|.951217313831|.218168086332|
|n6bestR2⊕n9bestRphi|[6,2,0,0,0]|.295177691796|.9186046727| [0,0,0,0,0]|**.909595504277**|.364658130966|
|n6lead⊕n9bestR2|[0,0,0,6,4]|.239928773922|.9855923185| [0,0,2,5,6]|.964863406380|.449119300056|
|n6lead⊕n9bestRphi|[0,0,5,5,0]|.494356954352|.9647110511| [0,0,0,0,0]|.910993504660|.532956171766|

**Global found minima:**
- **R2 = .0400169629121061** at key n6bestR2⊕n9bestR2, s=[6,2,0,0,0]
  (Rphi=1.005353456356, R_J=-.041023530671, R_full=-.013928892929,
  Ea=5.647011636426, Dsize=1521; drop from split .109497 to .040017 but **still
  above n9 R2 .006290758767 and direct n9best² .012581517534**).
- **Rphi = .9095955042771373** at key n6bestR2⊕n9bestRphi, s=0 baseline
  (R2=.364658130966, R_J=.272311868883, R_full=.082277879647, Ea=5.435927378971,
  Dsize=1353) >0.
- **No R2<=0, no Rphi<=0, and no drop below the n9 R2 minimum .00629076.**
  Shears lower R2 relative to split baselines (up to2.7x for key1; also lower some
  Rphi), but not below the known n9 direct-sum/n9 minima.  R_J/R_full negative at
  some shears (already-known relaxations; not R2/Rphi).
- Other bests per key recorded in `03_search_shears.json` / `05_summary.json`;
  best R_full down to -.5572 (key4 s=[4,5,6,5,6]), not target.

## Witnesses (`04_witnesses.json`)

For each key/best R2,Rphi,Rfull,RJ: full 6×18 generator rows, Φ, s, rank6, hitting
True verified; Dsize and all values.  Example global best R2 witness rows are listed
in `04_witnesses.json` (`keys.n6bestR2_n9bestR2.best_R2.rows_6x18`), built from
K15 basis and φ_i=(s_i,0,0).

## Coverage/caveats

Search is **not exhaustive** over all16,807 s (390 sparse+600 random+hillclimb per
key), so lower values may exist; no global minimum claim.  D depends only on s exactly.
All numeric; no exact rational certificate; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_setup_bench.py`, `02_np_eval.py`, `03_search_shears.py`, `04_witnesses.py`
- `outputs/03_search_shears.json`, `04_witnesses.json`, `05_summary.json`,
  `search.log`, `witnesses.log`
