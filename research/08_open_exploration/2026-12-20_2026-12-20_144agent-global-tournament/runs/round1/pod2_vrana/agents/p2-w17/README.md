# p2-w17 — `nonconvex_union`: non-convex unions and graph-selected families of anti-blocking corners

**Agent:** `p2-w17` · **Pod:** `pod2_vrana` · **Subteam:** `nonconvex_union`
**Gate version used:** `2026-12-20-v5` (14 Species-2 keys)

## 0. Bottom line

- **New mechanism tested:** drop convexity of Vrana's anti-blocking dual corner by allowing
  (i) a non-convex union `C(G)=∪_i C_i(G)` of valid corners, or (ii) a graph-selected choice among
  known valid corners `STAB(Ḡ) ⊆ TH(Ḡ) ⊆ STAB(G)°` and box/threshold corners.
- **Closest closed bucket:** **Bucket 7** (Entropic / Chain-Rule / Non-Shannon), secondary 1 (volume/
  fractional-cover cone) and 24 (non-self-dual cone functors). New assumption: the corner need not be
  one convex set—convexity is replaced by a union/min over several cones.
- **No new upper bound or spectral point is claimed.** All quantitative candidates are retained as
  kill records or as finite-gate-passing candidates that are **structurally refuted** by explicit
  Kronecker-closure witnesses.
- **Two v5 gate passes, both structurally killed:**
  `P2-W17-BULGE-THRESH` and `P2-W17-RAW-UNION` emit all 14 keys and pass v5 (`passed: true`,
  exit 0). They are **not** Vrana spectral points: C2 fails on `C7⊗C7→C7^2` and
  `C7⊗C̄7→C7⊠C̄7` with explicit 7-vertex fiber witnesses.
- **Three v5 gate failures (kill records):**
  `P2-W17-UNION-CHAIN`, `P2-W17-UNION-THETA-FRAC`, `P2-W17-SELECT-ALPHA-COVER`.
- **Exhaustive graph-dependent selection kill:** all `729` assignments of
  `{α,θ,χ̄_f}` to the nine core gate graphs: `0` pass the gate; the obstruction is
  `φ(C7)<θ(C7) ⇒ φ(C7)=α(C7)=3 ⇒ φ(C7^2)≤9`, contradicting validity/α(C7²)=10.

## 1. Required prior-art check

Read: `COMMON_BRIEF.md`, `MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Buckets 1–28),
`checks/README.md`, `checks/verify_candidate.py` (v5), all `templates/`, shared
`pod2_vrana/shared/graphlib.py`, and prior-art text:
`research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/{README.md,notes/theory_convex_corner.md,notes/literature.md}`,
`research/01_spectral_and_upper_atlas/c7_new_math/cycle8/banach/cycle8_banach.md`,
`cycle8/coder/probe_qbar_decay_and_vrana.py`.

`rg` searches over `research/` for `anti-blocking|antiblocking|convex corner|non-convex union|convex hull|threshold cone|rank-one cone|Vrana|concav` found:

- Vrana convex-corner characterization (Thm 5.10, Prop. 5.4): `C(G)` must be a **convex**
  anti-blocking corner, with `F=H_C`, `H-F` concave, Kronecker C2, direct-sum C3 and pullback C4.
- Prior campaign killed rank/reflection/local-saturation corners and proved known points cannot beat
  `θ(C7)` by convex interpolation. Rank-one PSD/Hilbert cones (Buckets 3/10), fixed-level
  Lasserre/Terwilliger (27), degree-2 RLT/Shor (25), field/fractional Haemers (2,16) and scalar
  3-tensor functors (14,24) are closed.
- No prior work in the archive tested **non-convex unions** or graph-selected valid corners.

Prior-art queries recorded in `output.json`:
`anti-blocking convex corner union nonconvex`, `min of concave functions convex corner entropy`,
`theta body box threshold corner graph-dependent selection`, `rank-one cone convex hull Lovasz theta`,
`Vrana P1 P2 P3 P4 co-homomorphism contravariance`.

## 2. Structural results (written proofs / exact arguments)

### 2.1 Union concavity: the real failure is convexification, not concavity of `F`

For anti-blocking sets `C_i(G)`:
`F_∪(G,P) = min_{b∈∪_i C_i(G)} Σ_v P_v log(1/b_v) = inf_{(i,b)} (affine function of P)`.
A pointwise infimum of affine functions is **concave**, so `P↦F_∪(G,P)` is **always concave**,
even for a non-convex union. (The caution “min of concave functions is not concave” does not apply
to these particular concave functions, which are themselves infima of affine functions.)

What fails for a non-convex union `A=∪A_i`:
1. `F_∪ = H_{conv(A)}` is generally **strict**; convexifying lowers entropy.
2. `H(P)-F_∪(P)=max_i(H(P)-F_i(P))` is generally **not concave**.
3. The tensor product of convex corners is a convex hull of products and does **not** distribute over
   a non-convex union (cross-hulls require a single convex component).

Numerical witnesses on `C7`, with `r=38/125=0.304`, `C_θ(C7)=TH(C̄7)`, `R_r={b≥0:b_v≤r}`:

| quantity | value (nats) |
|---|---:|
| convexification gap `F_∪(P_tilt) − H_conv(P_tilt)` | **0.0021603249** |
| `P_tilt = 0.9·u₇ + 0.1·[1,0,0,0,.5,0,.5]/2` | listed in `output.json` |
| `H − F_∪` concavity violation at midpoint of cands 2,6 | **0.0021787741** |
| uniform `F_∪` vs `H_conv` | equal (`1.1907275776`), gap ~ -8.6e-10 (solver) |
| `F_∪` concavity violation on 20 random lines | **0** |

Thus convexification restores the symmetric radial value `1/r` at uniform but the raw union is not
the entropy of any convex corner. A threshold box `R_r` is convex with validity limit
`r≤1/α(G)`; at the maximal valid radius it gives the known symmetric α-point (`f(G)=α(G)`), which
is not a new spectral point. Rank-one PSD fitting matrices have convex hull = PSD fitting cone with
SDP optimum `θ` (Bucket 3/10 duplicate; optimal θ-SDP ranks are 3 on C5 and C7, not rank-one).

### 2.2 Kronecker closure kills the bulged/threshold family

Take `r=38/125` (`x=1/r=125/38≈3.2894736842`, inside the target bulge window
`(1/θ(C7), 1/√10]` and `(0.301417,0.306858]`). Define the mixed convex-corner family used in
`P2-W17-BULGE-THRESH`:

- `C(C7)=conv↓(TH(C̄7) ∪ R_r)`, uniform radius `r` ⇒ `φ(C7)=1/r=x`;
- `C(C̄7)=TH(C7) ∩ {Σb≤x}`, uniform radius `1/(7r)` ⇒ `φ(C̄7)=7r=2.128`;
- `C(C7²)=conv↓(TH(overline{C7²}) ∪ R_{r²})`, value `x²≈10.8206371191`;
- `C(C7⊠C̄7)=TH(overline{C7⊠C̄7})`, value `7`;
- `C(C5)=TH(C5)`, `C(C5²)=TH(overline{C5²})` (values `√5,5`);
- `P3,C4,P6,C9,Pet`: theta corners (`2,2,3,θ(C9),4`); `K̄_m`: `STAB(K̄_m)°` (`m`).

It passes the v5 gate (strict margins `2.819e-2` below `θ(C7)` and `1.808e-2` above `θ(C̄7)`,
product exactly `7`). **C2 fails:**

1. **`C7⊗C7 → C7²` witness.** `b=e_0 ∈ TH(C̄7) ⊆ C(C7)` and `d=r·1 ∈ R_r ⊆ C(C7)`.
   Their product `c=e_0⊗(r1)` has value `r=0.304` on one 7-vertex fiber of `C7²`.
   Restriction of `TH(overline{C7²})` to a fiber lies in `TH(C̄7)` whose uniform radius is
   `1/θ(C7)=0.3014166<0.304`; the box `R_{r²}` has coordinate bound `r²=0.092416`. Any convex
   combination has fiber coordinate `≤max(0.3014166,0.092416)=0.3014166<0.304`, so
   `c∉C(C7²)`.
2. **`C7⊗C̄7 → C7⊠C̄7` witness.** `b=r·1 ∈ R_r ⊆ C(C7)` and `d=e_0 ∈ TH(C7)∩{Σ≤x} ⊆ C(C̄7)`.
   Their product `c=(r1)⊗e_0` has value `r=0.304` on a 7-vertex column of `C7⊠C̄7`. The target is
   `TH(overline{C7⊠C̄7})`; its restriction to the column induces `C̄7`, and `r·1₇ ∉ TH(C̄7)` since
   `r=0.304 > 1/θ(C7)=0.3014166`.

So the finite v5 pass is a **rounding-safe false positive for spectrality**: there is no global
convex-corner / Vrana completion.

### 2.3 Co-homomorphism contravariance and P3

Co-hom order rule used: `G≤H` iff there is a graph hom `Ḡ→H̄`. Verified maps:
`C5≤C7` (`[0,2,4,6,3]` into `C̄7`), `C̄7≤C5` (`[0,1,2,3,4,0,1]` into `C5`),
`C̄7≤C7` (`[0,2,4,6,1,3,5]` into `C̄7`).

For the bulge/threshold family the chain pullbacks pass (C4/P4):
- `C̄7≤C5`: max weighted sum over `TH(C5)` with preimage weights `[2,2,1,1,1]` is
  `3.1965576134 < x=3.2894736842`; θ-pullback holds by theta C4.
- `C̄7≤C7`: max sum over `TH(C̄7)` is `2.1099162663 < x`; ray sum `7r=2.128 < x`;
  `r·1∈TH(C7)` (GLS optimal).
- `C5≤C7`: pullback ray `r·1∈TH(C5)` verified by GLS; θ-pullback holds.

`P3` holds by direct-sum composition `C(G⊔H)=C(G)⊕C(H)`;
`F(G⊔H,pP_G⊕(1-p)P_H)=pF(G,P_G)+(1-p)F(H,P_H)+h(p)`. Numerical checks:
`K̄₂=K₁⊔K₁` gives `ln 2`; `C7⊔C̄7` at `p=1/2` gives `ln2+0.5ln(7)=ln(2√7)`.
So P3/C4 passing is not sufficient; Kronecker closure (C2) is the killer.

## 3. Exhaustive selection kill among known valid corners

Known valid corners form the chain `C_χ(G)=STAB(Ḡ) ⊆ C_θ(G)=TH(Ḡ) ⊆ C_max(G)=STAB(G)°`
(uniform values `χ̄_f(G) ≥ θ(G) ≥ α(G)`). Total known-corner assignments to the 9 core gate
graphs: `729`; passing full v5 gate: **0**.
Failure counts: `gate0.C7` 243, `gate1.sub.C7_sq` 324, `gate1.sub.C5_sq` 324,
`gate1.sub.C7×C̄7` 378, `gate2.C5` 243, `gate3.C7` 486, `gate3.C̄7` 486, duality 243.

Minimal argument: `φ(C7)<θ(C7)=3.317667` forces `φ(C7)=α(C7)=3`; submultiplicativity on `C7²`
forces `φ(C7²)≤9`, while validity forces `φ(C7²)≥α(C7²)=10`. Witness: explicit independent 10-set
`[0,2,12,15,17,26,29,31,41,46]` in `C7²` (MILP-exact). The tensor point
`(1/3)1₇⊗(1/3)1₇=(1/9)1₄₉` has mass `10/9>1` on it, so no valid corner contains it.

Ground values (MILP α; CLARABEL θ; HiGHS χ̄_f LP):
`α = {Kbar 2,3,4; P3 2; C4 2; P6 3; C9 4; Pet 4; C5 2; C7 3; Cbar7 2; C5² 5; C7² 10; C7×Cbar7 7}`.
`θ(C5)=√5`, `θ(C7)=3.317667207394096`, `θ(Cbar7)=2.109916264174742`,
`θ(C9)=4.360089581434065`, `θ(Pet)=4`.
`χ̄_f(C5)=5/2, χ̄_f(C7)=7/2, χ̄_f(Cbar7)=7/3, χ̄_f(C9)=9/2, χ̄_f(Pet)=5`.

## 4. Candidate ledger (v5 gate results)

| Candidate | Gate v5 | Failed checks / margins | Structural verdict |
|---|---:|---|---|
| `P2-W17-UNION-CHAIN` | **fail** (exit 2) | `gate0.C7, sub.C5_sq, sub.C7_sq, sub.C7xCbar7, gate2.C5, gate3.Cbar7, duality` | union collapses to `STAB(G)°` = α-point |
| `P2-W17-UNION-THETA-FRAC` | **fail** (exit 2) | `gate3.C7_below_vartheta` (margin 0), `gate3.Cbar7_above_vartheta` (margin 0) | union equals θ-corner; strict margin zero |
| `P2-W17-SELECT-ALPHA-COVER` | **fail** (exit 2) | `gate0.C7` (3 < 3.25884), `gate1.sub.C7_sq` (10>9) | killed by 10-set witness |
| `P2-W17-BULGE-THRESH` | **PASS** (exit 0) | none; C7 margin `+0.0281935`, Cbar7 margin `+0.0180837`, product 7 | **killed by C2 fiber witnesses** |
| `P2-W17-RAW-UNION` | **PASS** (exit 0) | same 14 values | **killed**: raw union ≠ convex-corner entropy (gap 0.0021603), H−F non-concave (violation 0.0021788) |

Exact nine-core values of both gate-passing candidates:
`C5=√5=2.23606797749979`, `C7=125/38=3.289473684210526`,
`Cbar7=266/125=2.128`, `C5_sq=5.0`, `C7_sq=(125/38)^2=10.820637119113576`,
`C7_x_Cbar7=7.0`; plus `Kbar 2,3,4`, `P3=2,C4=2,P6=3,C9=4.360089581434065,Pet=4`.
Safe strict margins vs `θ(C7)=3.317667207394096` and `θ(C̄7)=2.109916264174742`:
`+0.0281935232` and `+0.0180837358` (both `≫ 1e-9`).

## 5. Reproduction

```bash
cd <campaign root>/runs/round1/pod2_vrana/agents/p2-w17
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json

for c in candidates/*/; do
  (cd "$c" && CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error evaluate.py > output.json)
done

cd <campaign root>
for c in runs/round1/pod2_vrana/agents/p2-w17/candidates/*/; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
    --manifest "$c/manifest.json" --json-out "$c/gate_result.json"
done
```

`script.py` runs in ~17 s, deterministic, writes/prints `output.json`. All five evaluators run in
<0.2 s and emit all 14 v5 keys. No `__pycache__`, no protected-path writes, no commits.

## 6. Files

- `script.py`, `output.json` — full union/selection/structural study and exact values.
- `README.md`, `submission.json`.
- `candidates/P2-W17-UNION-CHAIN/{manifest.json,evaluate.py,output.json,gate_result.json}`
- `candidates/P2-W17-UNION-THETA-FRAC/{manifest.json,evaluate.py,output.json,gate_result.json}`
- `candidates/P2-W17-SELECT-ALPHA-COVER/{manifest.json,evaluate.py,output.json,gate_result.json}`
- `candidates/P2-W17-BULGE-THRESH/{manifest.json,evaluate.py,output.json,gate_result.json}` (v5 pass, structurally killed)
- `candidates/P2-W17-RAW-UNION/{manifest.json,evaluate.py,output.json,gate_result.json}` (v5 pass, structurally killed)
