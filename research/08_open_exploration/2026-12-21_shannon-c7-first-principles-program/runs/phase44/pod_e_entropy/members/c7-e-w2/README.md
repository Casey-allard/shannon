# c7-e-w2 — Phase 44: flattening/MI tests of known n6/n9/n12/n15/n18/n21 minimizers — all semigroup minima are literal tensor products

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-200`) |
| Target | independent flattening/MI/SVD/support-rectangle tests for known n12/15/18/21 R2 minimizers and tensor products; reconstruct uniform K⊥ from rows; test all splits; verify semigroup matches; seek equal-value non-product alternatives |
| Status | **all known semigroup minima are literal tensor products (rank1 flattening) under an appropriate coordinate partition; no non-product equal-value alternative found among known minimizers.** n6/n9 primitives are non-product under every contiguous split (rank7/49, positive MI); n15/n18/n21 have product contiguous splits at block boundaries; n12 order-minimized K*⊕K* is product only under a noncontiguous partition and has no product contiguous split. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_flattening.py`, `outputs/01_flattening.json` |

---

## 0. Exact criterion used (verified densely on n6)

For `p=uniform` on `H=K⊥`, arranged as matrix over split `A|B` (a+b=n):
`rank_R(M_{A|B}) = 7^{rank(K_A)+rank(K_B)-rank(K)}`, where `K_A`/`K_B` are
the coordinate-column submatrices of a basis of K. Support is a rectangle
iff exponent0 iff `rank_R=1`; mutual information
`MI = (rank K_A + rank K_B − rank K) ln7 = ln rank_R`.
For `K=K1⊕K2`, rankK=rankK_A+rankK_B → rank1, MI0, literal product
`p=p1⊗p2`.

Dense n6 check (uniform K⊥ size2401, exact SVD/MI):
split1+5: SVD rank7, MI1.945910149=ln7; split2+4,3+3,4+2: rank49,
MI3.891820298=ln49; split5+1: rank7; all match formula to ~1e−14.

## 1. Known minimizers and all contiguous splits

| crystal | n | rankK | product contiguous splits | rank_R range | value |
| :--- | ---: | ---: | :--- | :--- | ---: |
| n6 R2-min `a` | 6 | 2 | none | 7–49 | a=.021955432225 |
| n9best `b` | 9 | 3 | none | 7–49 | b=.006290758767 |
| n12 order-minimized K*⊕K* | 12 | 4 | none | 7–2401 | .043910864451 |
| n15 `a⊕b` | 15 | 5 | **(6,9)** | 1–49 | .028246190993 |
| n18 `b⊕b` | 18 | 6 | **(9,9)** | 1–49 | .012581517534 |
| n21 `b⊕a⊕a` | 21 | 7 | **(9,12), (15,6)** | 1–49 | .050201623218 |

- n6/n9 are primitive non-product states under every contiguous split
  (positive MI, flattening ranks7 or49; not outer products).
- n15/n18/n21 are literal tensor products at block boundaries; at those
  splits flattening rank **1**, MI **0**, support is a true rectangle
  `H1×H2`. Other splits remain non-product (rank7–49).
- n12 order-minimized K*⊕K* rows were reconstructed from Phase29 basis
  `kstar_plus_kstar` with order `[6,9,7,0,8,3,4,5,2,11,10,1]`; the
  underlying K*⊕K* blocks become **noncontiguous partition**
  positions `block0={0,3,5,8,9,10}` (from order<6) and
  `block1={1,2,4,6,7,11}`. No contiguous prefix split is product (min
  rank7; rank up to2401); it is still a literal product under that
  noncontiguous coordinate partition. Value `.043910864451` equals `2a`
  numerically, but its components are order-minimized K* (R2 `.030747`),
  not the n6 `a` crystal; matching is numeric/order optimization, not the
  `a⊕a` construction.

## 2. Semigroup matches

- n15 `a+b=.028246190993` at `n6 R2-min ⊕ n9best` (direct sum, product
  split6|9).
- n18 `2b=.012581517534` at `n9best⊕n9best` (product split9|9).
- n21 `2a+b=.050201623218` at `n9best⊕n6 R2-min⊕n6 R2-min` (product splits
  9|12 and15|6).
- n12 best `.043910864451` matches `2a` numerically but is
  order-minimized K*⊕K* (noncontiguous product partition), not literal
  a⊕a.
- No known semigroup minimum is a non-product under **some** coordinate
  partition; no equal-value non-product alternative found among the known
  minimizers. Search is limited to known minimizers; no exhaustive
  counterexample search for other equal-value states; no lower value found;
  no KKT proof that optimality forces product; no unconditional Theta
  claim; EOH out of scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase44/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_flattening.py
```

| file | content |
| :--- | :--- |
| `scripts/01_flattening.py` → `outputs/01_flattening.json` | formula; all contiguous split ranks/MI/product flags for n6/n9/n12/n15/n18/n21; dense n6 SVD/MI verification; n12 block partition and semigroup table |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- Known n12/15/18/21 R2 minima are **literal tensor products** under
  appropriate coordinate partitions; flattening ranks/MIs computed for all
  contiguous splits. Product contiguous splits: n15 6|9, n18 9|9, n21 9|12
  and15|6; n12 only noncontiguous blocks `{0,3,5,8,9,10}|{1,2,4,6,7,11}`.
- n6/n9 primitives non-product (rank7/49); dense n6 SVD/MI matches formula.
- No equal-value non-product alternative and no lower state found among
  known minimizers; no KKT proof; no exact certificate; no unconditional
  Theta claim; EOH out of scope; corridor unchanged.
