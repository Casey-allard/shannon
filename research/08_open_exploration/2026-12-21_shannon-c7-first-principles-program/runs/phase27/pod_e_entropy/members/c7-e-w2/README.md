# c7-e-w2 — Phase 27: n6 hitting-plane scan — **R_J negative** at a u1-face crystal; R2/R_phi still positive

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-149`) |
| Target | verify lead n6 hitting-plane K; scan hitting 2D K≤F7^6; compute uniform K⊥ R_full,R_J,R2,R_phi; seek R_J/R2/R_phi≤0 or further negative R_full |
| Status | **REFUTATION of R_J positivity on P6** — verified K* gives `R_J=−.02039811996<0` with `R2=+.03074711`, `R_phi=+.32819458`, `R_full=+.04817111`, actual `H−L=.58806927>0`. Lead K verified `R_full=−.0653470008, R_J=.1056487669, R2=.1902534730, R_phi=.3288200506`. Scan 647 hitting planes: 96 negative R_full, min R_full lead K −.065347 (not beaten); min R2 +.0219554, min R_phi +.2968474 (both positive). |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_scan_hitting_planes.py`, `scripts/02_verify_negative_rj.py`, `outputs/01_scan_hitting_planes.json`, `outputs/02_verify_negative_rj.json` |

---

## 0. Lead K verification (exact structure)

`v1=(1,1,2,4,6,4)`, `v2=(5,3,2,1,5,6)`; K=span(v1,v2)⊂F7^6.
- Hitting: all 48 nonzero combinations have a coordinate in `{3,4}`;
  `K∩{0,±1,±2}^6={0}`; hence `K⊂A6` and `p=uniform on K⊥` (|K⊥|=2401) lies
  in P6 (exact global u1 minimizer).
- `H∩{0,±1}^6` has size **13**, wt counts `{0:1,4:4,5:8}`.
- Values reproduced: `E[a]=2.0122871890`, `Λ=.3353811982`,
  target=`1.1849606776`, `C_full=.3264058684`, **`R_full=−.0653470008`**,
  **`R_J=.1056487669`**, `R2=.1902534730`, `R_phi=.3288200506`.
- Actual entropy gap `H−L=ln2401−6lnθ≈4.47989>0`; R_full negative only
  reflects its Jensen/Rényi relaxation weakness, not H−L.

## 1. NEW: R_J negative hitting plane K* (independently verified)

`v1=(4,2,1,4,3,0)`, `v2=(4,3,1,1,0,2)`.
- Hitting all 48 nonzero combos; `K∩{0,±1,±2}^6={0}`; |K⊥|=2401.
- `H∩{0,±1}^6` size **11**, wt counts `{0:1,3:2,4:2,5:4,6:2}`;
  row `q_h∝u1^{wt(h)}`.
- Values (independent script `02_verify_negative_rj.py`):
  - `E[a]=1.7703915576`, `Λ=.2950652596`, target=`1.0425173858`
  - `C_full=.33598508936`, `R_full=+.04817111108`
  - `EC=[.7346970641,.7376848874,.6928428331,.9582643319,1,1]`
  - **`R_J=−.02039811995969 < 0`**
  - `R2=+.03074710797`, `R_phi=+.32819457847`
  - actual `H−L=ln2401−6lnθ=.5880692707>0`.
- Hence **R_J is NOT a valid positive bound on u1 face P6**: `R_J≤R2` but R2
  remains positive here; this does not refute H−L/TRMI or R2/R_phi positivity.
  It kills the R_J route as a uniform-bound candidate at u1, unless the
  R_J/U1-specific lower bound is restricted.

## 2. Scan of 647 hitting 2D subspaces

Enumerated distinct GL2/RREF representatives (not quotient by signed
permutations): all 64 direct sums of two stable 3-block lines, lead K, plus
random pairs (40,000 tries) → **647 distinct hitting subspaces**.
For each uniform K⊥, computed R_full,R_J,R2,R_phi from H∩cube row weights.

- **R_full:** 96/647 negative. Minimum `−.0653470008` = lead K
  (`v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6)`); no further negative below lead.
- **R_J:** minimum **`−.02039811996`** at K* above; multiple R_J<0 planes
  found (e.g. `v1=(1,2,2,2,2,4),v2=(4,2,6,4,1,0)` R_J≈−.0009008;
  `v1=(5,6,4,6,0,6),v2=(6,0,1,5,6,4)` R_J≈−.0097613;
  `v1=(1,0,5,5,1,4),v2=(1,1,5,6,3,0)` R_J≈−.0115689).
- **R2:** minimum `+.0219554322` (`v1=(1,0,5,5,1,4),v2=(1,1,5,6,3,0)`);
  no R2≤0.
- **R_phi:** minimum `+.2968474043`; no R_phi≤0.
- **R_J≤0 exists but R2/R_phi don't**: at K*, `R_J<0<R2<R_phi`; at some
  other planes R2 is small positive while Rphi large positive.
- Orbit/Symmetry caveat: 647 are distinct RREF subspaces, not complete
  orbits under GL2/permutation/signs; random sampling not exhaustive.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase27/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_scan_hitting_planes.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_verify_negative_rj.py
```

| file | content |
| :--- | :--- |
| `scripts/01_scan_hitting_planes.py` → `outputs/01_scan_hitting_planes.json` | lead K verification; 647 hitting subspaces scan; minima and negative R_full/R_J examples |
| `scripts/02_verify_negative_rj.py` → `outputs/02_verify_negative_rj.json` | independent verification of K*: hitting, Hcube, EC, R_J=−.02039811996, R2/Rphi |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- **R_J positivity REFUTED on u1 face P6:** K* gives `R_J=−.02039812`,
  `R2=+.03074711`, `R_phi=+.32819458`, `R_full=+.04817111`; verified
  independently. `R_J≤R2` still holds; actual H−L positive.
- **R2/R_phi still positive on all 647 hitting planes:** min R2 +.0219554,
  min R_phi +.2968474; no R2/Rphi≤0.
- **R_full:** 96/647 negative; lead K min −.0653470008; no further negative
  below lead. Lead values reproduced.
- Scan not orbit-exhaustive; no n9 scan done here; no unconditional Theta
  claim; EOH out of scope; corridor unchanged.
