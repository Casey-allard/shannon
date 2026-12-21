# qd-p3-w04 — Round 2 (d=10): algebraic/RS outer codes over larger coset partitions, safe subspaces, weighted/added-constraint LP bounds

- **Agent:** `qd-p3-w04` (Pod 3, d=10 push, Round 2)
- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Write scope:** this directory only (`runs/round2/pod3_d10_push/agents/qd-p3-w04/`); Round-1 dir read-only.
- **State:** verified d10 best is **134753** (canonical PS, prior); target **135093**; baseline B=3.2588407547461085. Round-1 qd-p3-w04 facts: `θ(C7)^5=401.9426585`, `θ(C7)^10=161557.9007`, `Delsarte LP(C7^5)=401.9426585` (`α(C7^5)≤401`), translate-concatenation ceiling `367²=134689`, 42 block compositions.
- **Environment:** `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error`.

## Status

**No new record / no witness >134753 / no baseline beat.** Best candidate in this round: none materialized above 134753. Exact ceilings below are for the stated algebraic families; several structural obstructions are new.

## Results (Round 2)

### 1. Safe subspaces of F7^5 and full-coset unions in Z7^10

Let `B5={−1,0,1}^5` and call a subspace `H ≤ F7^5` **safe** if `H∩B5={0}`
(a coset of `H` is then an independent set in `C7^5`). Exact/sampled census
(`round2_algebraic.py`, `round2_algebraic.json`):

- all **2801** lines of `F7^5`: **2680 safe** (121 hit B5); on the first 400
  safe lines the quotient image size `|π_H(B5)|` ranges 189–243 (243 for 199/400);
- random 2-dim subspaces: **66%** safe (60/101 in the deterministic sample);
  quotient image sizes `|π_H(B5)|` range **123–227** (out of 343);
- random 3-dim subspaces: **≈1%** safe (8/482 sampled); **all 8 had
  `|π_H(B5)|=49`** (full quotient), so a safe dim-3 subspace gives a complete
  quotient factor K49 in the constructions below;
- random 4-dim subspaces: **0 safe in 2000 samples** (expected ≈e^-34.5
  hits; consistent with no safe dim-4 subspace; not a proof).

**Construction A — union of cosets of a 5-dim subgroup H ≤ F7^10.**
If `H∩(B5×B5)={0}`, a union of m cosets `C=π^{-1}(S)` is independent iff S
is independent in the quotient Cayley graph `Q_H = Cay(F7^10/H, π(B10)\{0})`;
size `M = m·7^5 = m·16807`. **m≥9 is needed to exceed 134753** (9·16807=151263,
within the global Delsarte ceiling 161557).

- **Block-split H = H3 × H2** (safe dim3 in the first block, safe dim2 in the
  second; H dim5): the quotient is the strong product `K49 ⊠ Q2`, where Q2 is
  the quotient graph of `F7^5/H2` on 343 vertices (degree 122–228 from
  `|π_{H2}(B5)|-1`). Any independent set with two different K49 coordinates is
  adjacent, hence S lies in a single K49-fibre and
  `m = α(Q2) ≤ ⌊α(C7^5)/49⌋ ≤ ⌊401/49⌋ = 8`.
  **Exact family ceiling: `M ≤ 8·16807 = 134456 < 134753`** (strictly below the
  best verified d10 code, so this entire block-split family cannot beat it).
  Observed `α(Q2)=7` for several MILP-solved safe H2 samples (343-vertex MILPs,
  gap 0; degrees 121–145 gave α∈{3,7}); 8 was not attained in samples.
- **Pure linear / affine subspace codes:** a linear (or affine) subspace of
  F7^10 of dimension k has size 7^k and must avoid B10\{0}. The Delsarte
  ceiling `α(C7^10) ≤ θ(C7)^10 → floor 161557` forces `k ≤ 6`
  (`7^7 = 823543 > 161557`), hence **M ≤ 7^6 = 117649 < 134753**. All pure
  linear/affine subspace constructions are therefore strictly below the record.

### 2. General rank-(3,3) safe 5-dim subgroups H (not block-diagonal)

Construction: let K1,K2 ≤ F7^5 be safe dim-3 subspaces; choose two independent
functionals ℓ1,ℓ2 vanishing on K1 and one more functional ℓ3 completing a rank-3
map A1 (image in `span(e1,e2,e3)`), and analogously m1,m2,m3 for K2 with image
in `span(e3,e4,e5)`. Then `A=[A1|A2]: F7^10→F7^5` has rank 5, kernel H dim 5,
and `H∩B10={0}` because `S1∩(−S2)={0}` (both intersect the shared line
`span(e3)` only in 0, by safety of K1,K2). Quotient connection set is
`D=A(B10)\{0}=S1+S2`. For the sample in `round2_algebraic.json`:
`|S1|=175` or `197`, `|S2|=185`; `|D|=15476` (or 15626 for the script sample),
Hoffman bound 583–859, greedy independent set **max size 6** (25–30 randomized
greedy trials). 120 random choices of safe K1,K2,ℓ3,m3 gave minimum `|D|=12806`.
**No m≥9 independent set was found; no large-α quotient candidate emerged.**
These quotients are very dense (degree ~13k–16k on 16807 vertices), so the
obvious Hoffman/greedy routes do not reach m=9; no exact α is claimed.

### 3. Invertible + rank-2 family (H dim5, non-product)

Take A1 invertible with `A1^{-1}(U2)=K` for a safe dim-2 K (U2=span(e1,e2)),
and A2 rank 2 with safe dim-3 kernel L and image U2. Then
`H=ker[A1|A2]` is safe (any `A1u+A2v=0` forces `u∈K∩B5={0}`, `v∈L∩B5={0}`),
and `A(B10)=S1+U2` with `|S1|=243, |S2|=49`; for the sample `|D|=9064` (or
9554), Hoffman 1622–1863, randomized greedy independent set **max size 6**
(5 in script sample). Quotient-by-U2 is a 343-vertex graph with connection set
size 195; an exact MILP α run was started at wrap-up (`bash` background) but
not closed before the lead's wrap-up; the greedy lower bound is 5–6, so no
m≥9. No witness >134753.



### 5. Exact Delsarte LP ceiling for the invertible+rank2 family (`inv_rank2_lp.py`)

For the invertible+rank2 H family in section 3, `D=S1+U2` is saturated by
`U2`, so quotienting by `U2` is exact: an independent set in `Q_H` is an
independent set in the 343-vertex Cayley graph `G343` on `F7^5/U2` with
connection set `T=π_{U2}(S1)\{0}` (`|T|=184`). Exact orbit-reduced Delsarte LP
(172 pair orbits, `h(d)=h(-d)`):
**LP bound `7.275256243854882` → integer ceiling `α(G343) ≤ 7`**.
Hence for this family every full-coset union has
**`M = m·16807 ≤ 7·16807 = 117649 < 134753`** (exact, proven by LP).
(Observed greedy lower bound was 5–6; exact α not needed.)

### 6. d=10 orbit-reduced Delsarte LP + block-slicing Cauchy cuts (`delsarte_d10_added.py`)

- Reproduced the 286-orbit-type Delsarte LP for `Z7^10` (10 forbidden types):
  **base optimum `161557.90072291213`** (= `θ(C7)^10`), integer ceiling
  **161557**.
- Added 9 valid block-slicing inequalities, obtained by averaging over all
  coordinate subsets `S` of size k the Cauchy fibre bound
  `Σ_{d: supp(d)⊆S} h(d) ≥ |C|/7^{10-k}` (k=1..9):
  **augmented optimum `161557.90072291787`** — unchanged (diff −5.7e−9,
  solver noise). These cuts do **not** sharpen the ceiling below 161557; it
  remains far above 134753/135093. Honest conclusion: simple block/Cauchy
  LP cuts are slack at the theta optimum; sharper ceilings need non-LP
  structural constraints.

### 4. Ceiling summary (honest)

| family | exact / proven ceiling | status |
|---|---:|---|
| pure linear/affine subspace, any dim | **117649** (=7^6) | proven (θ(C7)^10) |
| full-coset union, H=H3×H2 block split | **134456** (=8·16807) | proven using α(C7^5)≤401; below best 134753 |
| full-coset union, invertible+rank2 safe H dim5 | **117649** (=7·16807) | proven by Delsarte LP on 343-vertex quotient (bound 7.275→7) |
| full-coset union, rank-(3,3) safe H dim5 | ≤161557 global; greedy α≤6 | no candidate ≥9 cosets; exact α not computed |
| Delsarte LP(Z7^10) + 9 block-slicing Cauchy cuts | **161557** | proven; no sharpening vs base theta^10 |
| Round-1 translate-concatenation RS (367-code) | 134689 | proven round 1 |
| Round-1 full-inner phase, 367-code | ≤147167 (needs α(C7^5)≥369) | proven round 1 |
| global Delsarte/θ ceiling | 161557 | proven |

No materialized witness in this round; the best verified d10 remains the prior
**134753** (canonical PS). No new record, no baseline-beating witness.

## Files

- `round2_algebraic.py` — runnable script for sections 1–5 above.
- `round2_algebraic_out.txt` — captured stdout (stderr empty).
- `round2_algebraic.json` — machine-readable results.
- `inv_rank2_lp.py` / `inv_rank2_lp_out.txt` / `inv_rank2_lp.json` — exact Delsarte LP ceiling 7.275256→7 for the invertible+rank2 family (ceiling 117649).
- `delsarte_d10_added.py` / `delsarte_d10_added_out.txt` / `delsarte_d10_added.json` — d=10 orbit Delsarte LP (base 161557.9007229, augmented with block-slicing Cauchy cuts same value).
- `submission.json` — summary record.
- `hashes.txt` — SHA-256 of files.

## Exact command

```text
cd runs/round2/pod3_d10_push/agents/qd-p3-w04
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error round2_algebraic.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error inv_rank2_lp.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error delsarte_d10_added.py
```

## Honest limitations

- The `α(Q2)` MILP values on 343-vertex quotient graphs are exact where run
  (HiGHS gap 0), but only a sample of safe H2 was tested; the ceiling
  `m≤8` is exact for every H2 because `49·m ≤ α(C7^5) ≤ 401`.
- No safe dim-4 subspace was found, but this is a sampled negative, not a proof.
- Rank-(3,3) and inv+rank2 quotient graphs: greedy lower bounds only (≤6);
  exact α not computed (MILP on 16807-vertex dense Cayley graphs not closed).
- Round-1 LP work is in `runs/round1/pod3_lower_bound/agents/qd-p3-w04/` (read-only).
