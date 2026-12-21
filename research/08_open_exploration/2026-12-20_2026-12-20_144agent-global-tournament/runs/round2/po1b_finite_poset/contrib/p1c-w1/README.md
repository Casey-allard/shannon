# p1c-w1 — PO-1b Round-2: co-homomorphism side of POD1C-FINITE-POSET-ANSATZ

**Verdict:** **no explicit co-homomorphism/product value violation found in the screened family; POD1C is not refuted on the tested finite set; PO-1b remains an open global-definition / closure obligation.**

- Parameter: `c=0.30685`, `x=1/c=3.258921297050676` on `C7`, `y=7c=2.14795` on `Cbar7`; θ-values on unmodified graphs; multiplicative on strong products, additive on disjoint unions.
- Order: `G <= H` iff there is a graph homomorphism `bar(G) -> bar(H)`.

## Artifacts
- `script.py` (runs in ~7.5 s, exit 0, `-W error` clean, no `__pycache__`)
- `output.json` = `output.txt` (exact stdout; 258-graph universe, 61 value-danger pairs)
- `stderr.txt` (empty)
- this `README.md`, `submission.json`

## What was computed
Universe of **258** graphs on ≤49 vertices: 19 base controls (`K2,K3,K4,Kbar2,Kbar3,Kbar4,P3,C4,C5,P6,C6,C7,Cbar7,C8,C9,Pet,Cbar5,Cbar9,Pbar6`), **161 strong products** (all 2-factor products from the base list; products with `Kbar_m` realise repeated disjoint unions such as `3C9=C9⊠Kbar3`, `4C7=C7⊠Kbar4`, `3C7=C7⊠Kbar3`) and **78 disjoint unions** of two poset/control components.

1. **Base co-homomorphism table:** exact bitset backtracking with necessary α/ω/χ_f filters over the 19 base graphs; **131** nontrivial ordered co-hom edges in `output.json:base_cohom_table`.
2. **Value-monotonicity screen:** 61 ordered pairs satisfy `phi(G)>phi(H)` while still passing the necessary `theta(G)<=theta(H)` and `alpha(G)<=alpha(H)` conditions (the only pairs that could violate Vrana S3). Every one was tested:
   - **34** killed by the fractional-chromatic obstruction `chi_f(bar G) >= |V(G)|/omega(G) > chi_f(bar H)` (upper bounds from product/sum rules; includes all `Cbar7⊠Cbar7 -> {P3⊠C5, C4⊠C5, ...}` pairs: `49/9=5.444>5`);
   - **19** certified **no co-homomorphism** by exact bounded backtracking (`hom_status="no"`);
   - **8** hit the search node limit with **no map found** (`hom_status="limit"`):
     `Kbar3⊠C9 -> Kbar4⊠C7` (i.e. `3C9 -> 4C7`, the tightest numeric candidate, `phi 13.08027 > 13.03569`, `chi_f` lb/ub `13.5 <= 14`),
     `C5⊔Cbar7 -> K4⊠C9`, `C5⊔C9 -> C4⊠C7`, `C5⊔C9 -> C7⊠Pbar6`,
     `P6⊔C9 -> C5⊠C7`, `P6⊔C9 -> C7⊠Cbar5`,
     `C9⊔Kbar3 -> C5⊠C7`, `C9⊔Kbar3 -> C7⊠Cbar5`.
     For `3C9 -> 4C7` my local search stagnates at 3 violated edges and MILP (HiGHS, 90–120 s) timed out without a feasible witness; the lead's independent MILP/backtracking screen reports co-hom-infeasible. No explicit witness is claimed here.
   - **0 value violations found.**
3. **Body contravariance:** all defined bodies are valid (`⊆ STAB(G)^circ`). For any co-hom `f:G<=H` and `b∈C(H)`, independent sets of `G` map injectively to independent sets of `H`, so `Σ_{v∈I} b_{f(v)} ≤ 1` automatically; only the stricter `C(Cbar7)` sum-cut/`TH(C7)` and the `C(C7)` bulge/apex are non-automatic. No new violation found in the screened family; direct `Cbar7->C7` co-homs were verified by the lead (`max weighted theta support = 3.0 < 1/c`). No product/body violation witness produced.
4. **Controls checked:** complete/empty `K_m,Kbar_m` (`phi(K_m)=1`, `phi(Kbar_m)=m`), even cycles `C6,C8`, complements `Cbar5,Cbar9,Pbar6`, and H with `theta(H)` near `theta(Cbar7)` were included; no monotonicity witness found there (no graph in the tested family with `theta(H)∈[theta(Cbar7), y)` gave a co-hom from a raised graph).

## Status
`numerical` (finite screen only; no proof of global V1–V4). **PO-1b remains open:** the ansatz is not refuted on the tested finite set, but no global definition/closure for all finite graphs is proved.
