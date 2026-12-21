# c7-l-w4 — Phase 4: independent certification of `α(Q²) ≤ 22`

**Worker:** `c7-l-w4` (Pod L, task `task-66`). **Result (independently certified):**

```
21 <= alpha(Q^2) <= 22,      20 <= alpha(G') <= 21.     Exact alpha(Q^2) in {21,22}.
```

All computations use exact integers, rationals, or exact finite exhaustive
search; MILP excludes are HiGHS with exact row-fibre constraints. No
binaries remain (`scratch/` empty).

## Files

- `scripts/01_phase4_certify.py` — full independent verification chain below.
- `outputs/phase4_certify.json/.txt`, `outputs/01_run.log`.

## 1. Independent proof chain for the upper bound 22

1. **Maximal cliques of Q.** Bron–Kerbosch on Q (49 vertices, 26-regular)
   gives exactly **1379 maximal cliques**: **49 of size 8 + 1330 of size 7**.
   `Aut(Q)` has order **294** (49 translations × linear stabilizer 6).
2. **Row-fibre ILP.** For an independent `S⊂Q²`, `m_x=|S_x|` satisfies
   `Σ_{x∈C} m_x ≤ α(Q)=4` for every maximal clique C (union of row fibres
   over C is independent in Q). `max Σ m_x` with `m_x∈{0,..,4}` is
   **23** (`HighsModelStatus.kOptimal`).
3. **No optimal `m` has `m_x≥2`.** Maximizing with `m_0≥2` gives optimum
   **22 < 23**. Since Q is vertex-transitive (translations), this applies
   to every x; hence every size-23 row-fibre solution is binary (a 0/1
   support of size 23).
4. **Unique orbit, 147 supports, complete.** An optimal witness support has
   **Aut(Q)-orbit size 147**; all 147 orbit members satisfy the clique
   constraints. Adding no-good cuts `Σ_{i∈S0} m_i ≤ 22` for all 147 and
   re-maximizing gives optimum **22 < 23**. Therefore the 147 supports in
   this single orbit are **all** optimal row-fibre supports (no other size-23
   support exists).
5. **No support is realizable.** For a 0/1 support S0, a lift to an independent
   23-set `{(x,f(x)): x∈S0}` in Q² is exactly a graph homomorphism
   `Q[S0] → complement(Q)` (edge differences must be in the 22 allowed
   non-relations). Fixing one image to 0 (target vertex-transitive), exhaustive
   AC-3 arc-consistency + backtracking (MAC) returns **no homomorphism**,
   search tree **23 nodes**. All supports are Aut(Q)-translates of this one
   and homomorphism existence is Aut-invariant, so none is realizable.
   Hence no independent 23-set exists: **α(Q²) ≤ 22**.
   Support graph data: **128 edges**, degree distribution `{10:5, 11:10,
   12:8}`, **204 triangles**, **101 K4s** (matches w3).

Thus **every chain step is independently reproduced**; the earlier `≤23`
bound is superseded by **`≤22`** (not merely `≤26`).

## 2. Lower bound 21 independently re-verified

Decode the Phase-3 w1 `q2_ils_cpp.json` set (w1 `allowed` order equals our
G′ ordering) `{origin} ∪ 20 G′-vertices`: **21 vertices, 210 pairs,
0 conflicts** in Q². Hence **α(Q²)≥21**, and after translating a maximum
set to contain 0, **α(G′)≥20**.

## 3. Audits of phase-4 sibling outputs

- **w3 (`supports_and_hom.json`):** matches our independent chain exactly:
  opt23; all optimal m are 0/1 (their binary maximization gives 0≥2);
  unique Aut(Q)-orbit size147; Q[S0] 128 edges, 204 triangles, 101 K4s;
  MAC homomorphism refutation with 23 nodes; upper22. Representative
  `S0=[0,2,3,6,8,11,13,14,15,18,21,23,25,29,30,33,34,36,37,40,42,45,48]`
  is in our orbit (verified). No error found.
- **w1 phase4:** `qh_rowlp.json` LP 24.5/ILP23/witness agrees.
  `enumerate_supports.txt` reports `TOTAL SOLUTIONS 78` and an `orbit size
  78` after a time limit; this is an **incomplete partial enumeration** —
  the true exhaustive count is **147 in one orbit** (our orbit-cut
  maximization gives 22<23). Do not cite 78/78 as complete counts.
  `csp_realize_partial.txt` only reached testing the rep (no result);
  `five_cliques` output is unrelated to this bound.
- **w5 phase4:** `rowfibre.json` supports all lie in the 147 orbit; its
  support-lift heuristic found no homomorphism for the partial supports,
  consistent with our exhaustive refutation; its MILP timeout and
  no-22-set search are honestly reported. Its README's interval `[21,23]`
  is outdated vs the newly certified `[21,22]`; no false bound.
- **w2 phase4:** adapted isotypic bases claim (1672 columns, orthonormality
  6.36e-14; 27 irreps, Σd·m=1672, Σm²=42816) is recorded as numerical
  linear algebra; `theta(G')` is **not solved** (barrier only reached a
  weak feasible y≈1915; no theta value claimed). Fractional-Haemers
  inequalities `Theta(Q)≥√21=4.5826` and `H_f(Q;F)≤49/ω(Q)=49/8=6.125`
  are valid but strict improvement below `θ(Q)=5.21675` is open. No
  erroneous claim found.
- **Lead:** `csp_hom_result.txt` independently reports INFEASIBLE (C++ MAC);
  `rowfibre_enum` stopped at52 (time limit) but correctly computed orbit
  size147; consistent with our complete proof.

## 4. Honest status / limits

- Exact value remains open in `{21,22}`. We exhaustively rule out only size
  **23**; size-22 row-fibre supports include vectors with `m_x=2` (max with
  `m_0≥2` is indeed 22), so the size-22 realizability case is not exhausted
  here. No 22-set was found by our random-support checks or sibling searches.
- `G'`: `α(G')∈[20,21]`; no `θ(G')` value; phase-3/4 theta SDP remains
  unsolved (42,816 pair-orbit variables / 27 PSD blocks).
- No all-`n` capacity consequence: finite-level only.
- No binaries or scratch files remain; only `scripts/01_phase4_certify.py`
  and outputs above.
