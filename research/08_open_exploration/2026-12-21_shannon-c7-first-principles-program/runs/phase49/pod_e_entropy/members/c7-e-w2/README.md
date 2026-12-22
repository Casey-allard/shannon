# c7-e-w2 — Phase 49: conditional row shapes/transitions for n6–n21 Rphi minimizers — 30 fine shapes, no four-shape exact closure

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-215`) |
| Target | extract conditional row supports/probability patterns/prefix transitions for n6,n9,n12,n15,n18,n21 Rphi minimizers; test four-shape closure; compare per-type Rphi contributions |
| Status | **extraction complete; observed transition closure holds trivially, but exact four-shape closure is FALSE** — union of fine probability patterns is **30 shapes** (support sizes: 1→1, 2→6, 3→23; no support≥4), with **75 observed transitions**. Support-size coarse closure holds (all supports≤3); no finite four-pattern state set closes the observed graph. Rphi reconstructions match minima. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_shapes.py`, `outputs/01_shapes.json` |

---

## 0. Minimizers used (verified via reconstructed Rphi)

| crystal | rows/construction | D | R2 | R_phi target | reconstructed Rphi |
| :--- | :--- | ---: | ---: | ---: | ---: |
| n6 | Rphi-min rows `[[1,0,3,4,6,2],[0,1,0,3,2,0]]` | 11 | .021955432225? (orbit note) | .296847404341 | **.296847404341** |
| n9 C1 | `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]` | 41 | .261451487651 | .429682791149 | **.429682791149** |
| n12 | Phase47 D141 base×best order `[0,1,8,4,5,2,3,6,7,9,10,11]` | 141 | .341589235681 | .569253308209 | **.569253308209** |
| n15 | n6 Rphi-min ⊕ n9 C1 | 451 | .433406277601 | .726530195485 | **.726530195490** |
| n18 | n9 C1 ⊕ n9 C1 | 1681 | .522902975303 | .859365582278 | **.859365582298** |
| n21 | n9 C1 ⊕ n9 C1 ⊕ line3 | 5043 | — | 1.011856245252 | **1.011856245252** |

(Minor ~1e−11 differences are float64 D-trie rounding; all targets match.)
Matching confirms extraction is exact (row = uniform K⊥, weights W_d/Z, prefix
conditional distributions over next coordinate in `{−1,0,1}`).

## 1. Shape extraction / classification

Fine shape = (support size, sorted-next-coordinate probability multiset),
rounded 12 decimals. Extracted counts:
- n6: 5 shapes (1 det,1 two-point,3 three-point); 7 transitions
- n9: 13 shapes (1 det,3 two-point,9 three-point); 23 transitions
- n12: 28 shapes (1 det,6 two-point,21 three-point); 59 transitions
- n15: 16 shapes (1 det,3 two-point,12 three-point); 29 transitions
- n18: 13 shapes (1 det,3 two-point,9 three-point); 24 transitions
- n21: 14 shapes (1 det,3 two-point,10 three-point); 26 transitions
- **Global union: 30 distinct fine shapes** (support1:1, support2:6,
  support3:23), **75 distinct observed transitions**; all observed
  transitions stay inside the 30-shape union.

**Four-shape closure verdict:** no four-shape exact probability-pattern
state set generates the observed graph; 30 distinct fine patterns occur.
Coarse support-size closure holds trivially (all conditional supports are
≤3; no support≥4 observed/hole). If the hypothesized four shapes were
coarser KKT classes, no explicit definition was found in the brief/prior
outputs; with the natural fine probability patterns the answer is **not
closed under four states** — new shapes appear already inside n9 (13) and
n12 (28). This is an explicit counterexample to exact four-shape closure at
the probability-pattern level (not to support-size≤3).

## 2. Per-type R_phi contributions (Σ mass*phi(C), before target subtraction)

| crystal | target | Σ support1 | Σ support2 | Σ support3 | Rphi=Σ−target |
| :--- | ---: | ---: | ---: | ---: | ---: |
| n6 | 1.042517 | 0 | .106754 | 1.232611 | .296847 |
| n9 | 1.708460 | 0 | .167124 | 1.971019 | .429683 |
| n12 | 2.244910 | 0 | .135852 | 2.678312 | .569253 |
| n15 | 2.750977 | 0 | .273877 | 3.203630 | .726530 |
| n18 | 3.416920 | 0 | .334247 | 3.942038 | .859366 |
| n21 | 3.866957 | 0 | .334247 | 4.544566 | 1.011856 |

- Support1 (deterministic) contributes **zero phi** at every prefix, but
  appears with huge weighted mass (n6 3.836, n9 5.635, n12 7.581, n15
  9.471, n18 11.269, n21 13.269).
- Support3 dominates φ-contribution (>90% of Σφ for all crystals);
  support2 contributions modest (n6 .107, n9 .167, n12 .136, n15 .274,
  n18/.334, n21/.334).
- Dominant shared shapes (φ_mass per crystal):
  `(3,(0.698361081436,.150819459282,.150819459282))` (n9 .65957, n12
  .65957, n18 1.31914 =2×);
  `(3,(0.719228915505,.140385542247,.140385542247))` (n6 .63532, n15
  .63532); symmetric two-small-probability shapes dominate.
- Full per-shape counts, masses, φ contributions, depths and all 75
  transitions are in `outputs/01_shapes.json`.

## 3. Coverage / limits

- 6 Rphi minimizers; D-trie exact conditional extraction over all nodes
  (root-to-leaf); D sizes11–5043; elapsed seconds. Direct D product used
  for n15/n18/n21; n6/n9/n12 direct cube filter.
- Shape classification uses fine rounded probability patterns; no support≥4
  nodes observed. Coarse closure trivial; no exact four-state closure.
- No exact algebraic/rational pattern classification (float rounded12);
  no proof relating closure to KKT; no lower bound; no unconditional Theta
  claim; EOH out of scope; corridor unchanged.

## 4. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase49/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_shapes.py
```

| file | content |
| :--- | :--- |
| `scripts/01_shapes.py` → `outputs/01_shapes.json` | minimizer D kernels/trie; conditional supports/prob patterns; shapes/counts/masses/phi contributions; transitions; global union and closure verdict |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 5. Handoff

- Extracted 30 global fine shapes (support1:1, support2:6, support3:23) and
  75 transitions; **no exact four-shape probability-pattern closure**;
  support-size≤3 coarse closure holds trivially.
- φ contributions dominated by symmetric 3-support patterns; support1
  deterministic mass large but φ=0. Rphi values reconstructed exactly for
  n6/n9/n12/n15/n18/n21.
- Coverage six minimizers; float rounded patterns; no exact proof; no
  unconditional Theta claim; EOH out of scope; corridor unchanged.
