# c7-e-w1 — Phase 24: exact/high-precision `B1` on `P2`, vertex/mixture search

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 24 (`task-141`) |
| Target | Exact/high-precision `B1=Σ_i(1−E C_i)−target` on P2; recompute Phase23 LP vertices; new vertices/mixtures/lines/SLSQP; seek `B1<0` or below current min `.17877708` |
| Status | **No `B1<0` and no negative B1/B2 found.** New 900-vertex sample finds a support25 vertex with **`B1=.1725107027`** (below prior min `.17877708`), but its `B2=.25454354`, `R_J=.28302427` are above p2 (`.22611467`,`.23469653`); **p2 remains minimum R_J/B2**. 1500 mixtures min `.18262228`; 100 lines concave-like, min at endpoint `.17251070`; 18-start SLSQP reproduces `.17251070`; no below-zero. No proof over all P2; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior reports: [README_phase23.md](README_phase23.md),
[README_phase22.md](README_phase22.md).
Natural logs. `B1=2−EC_0−EC_1−target`, `B2=B1+½[(1−EC_0)²+(1−EC_1)²]`,
`R_J=Σ_i−ln(EC_i)−target`, `target=2Λln(1/u1)`, `P2=ker R2∩Δ`,
`W_{u1}^{⊗2}p=θ^{-2}1`.

---

## 0. Outcome in one screen

1. **Exact/high-precision B1 evaluator verified.**
   From the exact Q(u) collisions of Phase 23, at p2 (70-digit Decimal):
   `EC0=.7397222877822244`, `EC1=.8506666526062364`,
   `target=.22851885825988036`,
   **`B1=.1810922013516589`**, `B2=.2261146694122318`,
   `B2/.R_J` values match Phase 23. Fast evaluator `fast_rj.py` validated on
   all vertices/mixtures (`B2≥B1`, `R_J≥B2` checked on 1200/1200 rows).
2. **Recomputed the Phase-23-style 1200 LP vertices** (same seed/objective
   construction, read-only reference plus regeneration; 1200 unique):
   - min B1 **`.1788669385`** at regenerated vertex index739, support25,
     `EC=[.64074169,.84537219]`, `B2=.25535509`, `R_J=.27808799`;
   - no negative B1; `B2≥B1` and `R_J≥B2` on 1200/1200;
   - note this regeneration gives min `.17886694`; the lead's read-only
     Phase-23 sample min `.17877708` (other LP sample) is also positive and
     consistent; both are below p2 B1 `.18109220`.
3. **New 900 random LP vertices (fresh seed):** 900 unique; min B1
   **`.1725107027`** at index370, support25, `EC=[.61120895,.88639018]`,
   `B2=.25454354`, `R_J=.28302427`. **No negative B1**; this lowers the
   sampled B1 minimum but does **not** lower B2/R_J: p2 remains minimum
   B2 `.22611467` / R_J `.23469653`.
4. **1500 random convex mixtures** of low/high-B1 vertices and uniform:
   min B1 `.1826222781` (EC `[.73881875,.84870031]`, B2 `.22817590`,
   R_J `.23689314`), no negatives. **100 random vertex-to-vertex lines**
   (11 points each): all 100 are concave-like (`f(mid)≥(f0+f1)/2`), minimum
   occurs at an endpoint `.17251070`; no interior lower point.
5. **SLSQP multistart B1 optimization over P2** (18 starts, `p=uniform+B y`,
   constraints `p≥0`): minimum `.1725107027` (same support25 vertex, minp
   `−1.7e−16` boundary), no below-zero; all feasible results ≥ new vertex.
6. **No counterexample and no global certificate.** All sampled P2 points have
   B1>0; current sampled min `.17251070`. The B2/R_J min remains p2
   (`.2261146694`/`.2346965315`); B1 is a weaker lower bound and its minimum
   occurs elsewhere. No analytic concavity proof (only 100/100 sampled lines
   concave-like), no SOS/Handelman/interval certificate; all finite/empirical.

---

## 1. Values and searches

Artifacts: `outputs/b1_p2_search.json`, `scripts/b1_p2_search.py`.

### Exact/high precision
```
p2: EC0=.7397222877822244, EC1=.8506666526062364
    target=.22851885825988036
    B1=.1810922013516589
    B2=.2261146694122318
    R_J=.2346965314568119 (Phase 23), R2=.311468746
```
Checks: B2−B1 = ½[(.2602777122)²+(.1493333474)²]=.023022468; R_J−B2=.00858186; R2−R_J=.0767722; all positive.

### Vertex/mixture summary

| sample | count | min B1 | where / values |
|---|---:|---:|---|
| Phase-23-style regenerated LP vertices | 1200 unique | **.1788669385** | index739, support25, B2 .25535509,RJ .27808799 |
| New random LP vertices (seed2401) | 900 unique | **.1725107027** | index370, support25, B2 .25454354,RJ .28302427 |
| Random mixtures | 1500 | .1826222781 | EC [.73881875,.84870031], B2 .22817590,RJ .23689314 |
| Vertex-pair lines | 100 lines | .1725107027 | endpoint t=1; all 100 concave-like |
| SLSQP multistart | 18 starts | .1725107027 | same support25 vertex; minp −1.7e−16 |
| p2 exact | — | .1810922014 | B2 .2261146694,RJ .2346965315 (min B2/RJ) |
| uniform n2 | — | .65447267 | R_J 1.40719882,B2 1.06024939 |

**No negative B1 anywhere.** B1 ranking: new support25 vertex (.17251) <
regenerated Phase-23 min (.17887) < p2 (.18109) < mixtures etc. B2/RJ ranking:
p2 (.22611/.23470) < mixtures (.22818/.23689) < new vertex
(.25454/.28302); p2 remains the R_J/B2 minimum in all sampled points.

Concavity line result: for `f(t)=B1((1−t)p_a+t p_b)`, 100/100 random pairs
had midpoint above chord endpoint average; min at endpoints in those lines.
This is numeric evidence, not a proof of concavity/min-at-vertices.

---

## 2. Status / missing lemma

**Verified:** exact/high-precision p2 B1/B2; B1 positive on 1200+900 vertices,
1500 mixtures, 100 lines, 18 SLSQP starts; no B1<0; no below-zero. New B1
sampled min `.1725107027` at support25 LP vertex; does not change R_J/B2 min
at p2.

**Open:** proof that `B1≥0` on all P2 (affine dim24), or exact min-at-vertex;
no SOS/interval certificate; B1 is rational in p plus linear `Λ` term; no
concavity proof. Even `B1≥0` on P2 would only imply B2,R_J>0 on P2, not on
all P3/n6 window points (B1 fails at H n3, H×H). Missing all-n/window lemma
remains uniform R_J/B2/R2/Rfull positivity; no unconditional Theta claim;
EOH out of scope.

---

## 3. Reproduction

From `runs/phase24/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-24 script:
- `b1_p2_search.py` -> `outputs/b1_p2_search.json`
Uses copied Phase-23 `p2_exact_search.json`, `exact_p2_weights.json`,
`fast_rj.py`, `optimize_rj.py`. Copied Phase-0..23 scripts/outputs remain;
no pycache/network/installs/git; writes only this member directory.

---

## 4. Handoff to lead

- Exact p2 B1 `.1810922013516589`, B2 `.2261146694122318` (high precision).
- Phase23-style 1200 vertices min B1 `.1788669385`; new 900 vertices min
  **`.1725107027`** (support25, index370; B2 .25454354,RJ .28302427); no
  negative. Mixtures min `.18262228`; 100 lines all concave-like, min
  endpoint; SLSQP 18 starts same `.17251070`.
- p2 remains minimum R_J `.2346965315` / B2 `.2261146694`; B1 new minimum
  does not lower them.
- No proof/certificate over P2; no B1<0; no unconditional Theta claim.
