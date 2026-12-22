# c7-e-w2 — Phase 31: all 342 pairwise coset mixtures at n9 best-R2 plane — R2/R_phi positive, minima at vertices

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-161`) |
| Target | scan all 342 pairwise mixtures `q=(1−t)δ0+tδ_g`, `g∈F7³\0`, on n9 best-R2 slab K, dense t grid + 1D optimize each g; quotient trie; R2/Rphi |
| Status | **negative for R2/R_phi** — no `R2≤0`/`R_phi≤0`; per-g minima all at t=0 vertices; min R2 `+.0062907587671`, min R_phi `+.516431574789`; interior mixture values strictly higher; max R2 `1.00120475` (g=(3,5,6),t=.5), max R_phi `1.36142311` (g=(1,0,0),t=.5) |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_coset_mixture_scan.py`, `outputs/01_coset_mixture_scan.json` |

---

## 0. Quotient reduction / vertex verification

K rows `(4,5,0,2,5,1,1,0,0)`, `(5,3,4,5,5,6,6,1,1)`,
`(0,0,0,0,0,0,1,2,3)`, `H=K⊥`, quotient `G/H≅F7³` via syndrome
`s=Kd∈F7³`.
- D9 = `{−1,0,1}^9`, **19,683 offsets**, all **343 syndromes represented**
  (avg 57 offsets/syndrome); `D0=H∩D9` size **39**.
- H-periodic `p_q(x)=q([x])/|H|`, `q∈Δ343`, is in P9 for every q
  (`K⊂A9`). For row at x-coset `s`, conditional leaf weights are
  `P(Y=x+d|s)=q(s+Kd)W_d/Z0` with `Z0=2.41597735261586` constant; collision
  sequence is computed over the quotient trie for each row `s` and averaged
  over X syndromes with weights `q(s)`.
- **Verified correct mixture X-average (w3 correction):** for
  `q=(1−t)δ0+tδg`, `F=R2` or `R_phi` is
  `(1−t)F(row μ_{(1−t)0+t g}) + t F(row μ_{t0+(1−t)(−g)})`:
  row s=0 uses `D0*(1−t)+Dg*t`, row s=g uses `D0*t+D_{−g}*(1−t)`, and
  the two rows are averaged with weights `(1−t),t`. A single trie
  `q(Kd)W_d/Z0` equals only row s=0, **not** the general q; our scan uses
  the two-row X-average explicitly (not the single-trie shortcut).
- For a vertex `q=δ_s`, only `D0` appears, so **all 343 vertices have
  the same values** (translation invariance; verified via `D0` row).
- At this **best-R2** plane:
  `R2=.006290758767103`, `R_phi=.516431574789007`,
  `R_J=−.020822570099734`, `R_full=.003175784868794`,
  `E[a]=2.801243955546`, target `1.649547815037`; actual `H−L=.882103906111`.
  *Note:* `R_phi=.516431574789` is the vertex value at this R2-min plane
  (matches Phase-29/30 n9 shear row); the separate Phase-29 n9 **R_phi**
  minimum `.429682791149` lies at a different shear plane, not this K.

## 1. Pairwise mixture scan (all 342 g)

Grid `t∈{0,.05,.1,…,.95,1}` (21 points) plus 1D bounded Brent optimization
of R2 and R_phi per g (xatol2e−5, maxiter18; 36 extra evals/g) →
**19,494 mixture evaluations**. Full per-g table `g_minima` in JSON.

- **any_R2_le_0=false; any_Rphi_le_0=false.**
- **Per-g minima all at `t=0` (or endpoint t=1, same vertex):**
  `R2_min=.0062907587671`, `R_phi_min=.516431574789` for every g; no
  interior minimum lower than the vertex was found (`R2 interior minima=0`,
  `Rphi interior minima=0`).
- **Per-g maxima on grid:** R2 max overall **`1.001204752295`** at
  `g=(3,5,6)`, `t=.5`; R_phi max overall **`1.361423107694`** at
  `g=(1,0,0)`, `t=.5`. Other per-g maxima vary (see JSON); endpoints are
  vertices (baseline).
- Pairwise mixtures are therefore **not** lowering R2 or R_phi below the
  vertex baseline; they are above at interior t (consistent with convex/
  concave barrier at vertices in this family).
- Full 343-simplex multi-start optimization was **not** completed here
  (pairwise 342-family only); no exact algebraic certificate; scan
  nonexhaustive; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.

## 2. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase31/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_coset_mixture_scan.py
```

| file | content |
| :--- | :--- |
| `scripts/01_coset_mixture_scan.py` → `outputs/01_coset_mixture_scan.json` | D9 syndrome trie (343 syndromes, D0=39), quotient evaluator, all342 g ×21 t grid +1D Brent per g, per-g min/max table, vertex verification |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 3. Handoff

- **No R2/R_phi≤0 among all 342 pairwise coset mixtures**; minima remain at
  vertices: R2 `+.006290758767`, R_phi `+.516431574789`; every sampled
  interior t raises both; max R2 `1.001204752` at g=(3,5,6),t=.5; max R_phi
  `1.361423108` at g=(1,0,0),t=.5.
- Per-g minima/maxima full table stored in
  `outputs/01_coset_mixture_scan.json` (`g_minima`); all 343 vertex values
  equal baseline (translation invariance).
- Note: `.429682791149` is the separate n9 R_phi minimum from another shear,
  not the R2-min plane's vertex R_phi `.516431574789`.
- Full simplex optimization not done; pairwise family nonexhaustive; no exact
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
