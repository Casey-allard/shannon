# lq-pod2 — Round-2 lead (task-30, R2-2/R2-3): direct discrete d=5 push

**Scope:** `runs/round2/pod2_d5_push/` only. No git, no protected/old paths.
All 23 existing Round-1 workers reallocated from the closed continuous-torus
route (half-grid rounding lemma `M_torus(d)=alpha(C7^⊠d)`) to direct discrete
`Z_7^5` search for M>=368 from `seeds/d5_M367.txt`.

## Lead result: exhaustive k=2 linear-quotient coset search

All **140,050** 2-dimensional F7-subspaces `H <= F7^5` were enumerated in RREF
(`lead_k2_quotient.py`, `lead_k2_collect.py`). For each H:

- `H ∩ B = {0}` tested via `pi(B)` for `B={-1,0,1}^5` (243 cube vectors);
  **97,240** subspaces are valid (matches w05 independent enumeration exactly).
- `F = pi(B)\{0}` on `G=F7^5/H ≅ F7^3` (343 cosets), `|F|` in [122,228], mean
  188.363; independent `I` in `Cay(G,F)` gives `C=pi^{-1}(I)`, `M=49|I|`.
- Single-priority randomized greedy per H: best `|I|=7` (M=343), reached by
  62 H; no `|I|=8` (M=392) found in that pass. The vartheta bound
  `floor(vartheta(C7)^5/49)=floor(401.9/49)=8` caps `|I|<=8`.
- Full table saved: `lead_k2_all_valid.npz` (pivot index, r1/r2, |F|, greedy
  size) and `lead_k2_collect.log`. Stronger exact MIS/MILP on the 62 promising
  greedy-7 H remained unfinished at hard stop (no witness found).

Product rate check: `M=368` in d=5 gives `M^(1/5)=3.259639438693` > certified
baseline, and d10 `368^2=135424 > 135093`; none found here, so the corridor
remains unmoved (`3.2588407547461085 <= Theta(C7)` unchanged).

## Verification

`tools/pod2_exact.py` (copied from Round 1) provides exact `verify_discrete`,
`check_bound`, `sha256_file`. No Round-2 witness M>=368 exists to verify; all
Round-2 candidate JSONs and the seed are in `ROUND2_WITNESS_LEDGER.json`.
The two intentional bad fixtures under `agents/lq-p2-w22/fixtures/` are
negative controls, not records.
