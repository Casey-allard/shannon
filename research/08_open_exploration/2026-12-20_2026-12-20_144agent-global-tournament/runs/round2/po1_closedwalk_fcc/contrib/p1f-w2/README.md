# p1f-w2 — Round 2 / PO-1: `P2-W04-CLOSEDWALK-FCC` is REFUTED (exact)

**Agent:** `p1f-w2` · **Workstream:** PO-1 (`runs/round2/po1_closedwalk_fcc/contrib/p1f-w2/`)
**Object:** frozen Round-1 candidate `runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC`
**Verdict:** **REFUTED** — not a spectral point; fails Vrana (S3)/(C4) co-homomorphism
monotonicity on the gate graphs themselves **and** fails (C2) tensor closure on `C9 ⊠ C9`.
Both refutations are certified in exact integer/rational arithmetic.

Reproduce (`exit 0`, `run.log` empty, ~2 s):

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

---

## 1. Independent verification of the co-homomorphism refutation

Convention (Vrana, *Probabilistic refinement of the asymptotic spectrum of graphs*, (S3)):
`G ≤ H` iff there is a graph homomorphism `Ḡ → H̄`; every spectral point satisfies
`f(G) ≤ f(H)`. All maps below were found by exact backtracking and re-verified edge-by-edge
(`output.json: homomorphism_checks.pairs`).

| relation | hom | explicit map (vertex labels) |
|---|---|---|
| `C4 ≤ Kbar_2` | `C4̄ → K2` | `[0,0,1,1]` |
| `Kbar_2 ≤ C4` | `K2 → C4̄` | `[0,2]` |
| `P3 ≤ Kbar_2` | `P3̄ → K2` | `[0,0,1]` |
| `Kbar_2 ≤ P3` | `K2 → P3̄` | `[0,2]` |
| `P6 ≤ Kbar_3` | `P6̄ → K3` | `[0,0,2,2,1,1]` |
| `Kbar_3 ≤ P6` | `K3 → P6̄` | `[0,2,4]` |
| `P6 ≤ C7` | `P6̄ → C7̄` | `[0,0,4,4,2,2]` |

Hence every spectral point must satisfy (using `f(Kbar_m)=m`, since `Kbar_m = m·K1`):

- `P3 ≡ Kbar_2 ≡ C4` ⇒ `φ(P3)=φ(C4)=φ(Kbar_2)=2`;
- `P6 ≡ Kbar_3` ⇒ `φ(P6)=φ(Kbar_3)=3` and `φ(P6)=3 ≤ φ(C7)`.

Candidate values (independently recomputed from the definition; all 14 match the frozen
Round-1 `output.json` to `≤ 1.8e-15`):

| violation | required | candidate | excess |
|---|---|---|---|
| `P3 ≤ Kbar_2` | `φ(P3) ≤ 2` | `φ(P3) = 2.4369773604518072` | `+0.4369773605` |
| `C4 ≤ Kbar_2` | `φ(C4) ≤ 2` | `φ(C4) = 2.068510089292281` | `+0.0685100893` |
| `P6 ≤ Kbar_3` | `φ(P6) ≤ 3` | `φ(P6) = 3.373720863910995` | `+0.3737208639` |
| `P6 ≤ C7` | `φ(P6) ≤ φ(C7)` | `φ(P6)=3.373720864 > φ(C7)=3.278602262` | `+0.0951186018` |

Recomputed candidate table: `Kbar_2=2, Kbar_3=3, Kbar_4=4, P3=2.4369773604518072,
C4=2.068510089292281, P6=3.373720863910995, C9=4.2153457655663455, Pet=5.306768340168354,
C5=2.5516105845956156, C7=3.278602262107158, Cbar7=2.4062548822006633,
C5_sq=6.510716575420379, C7_sq=10.749232793094174, C7_x_Cbar7=7.889152699989488`.

### Exact-arithmetic certificate for the `C4` violation

For `C4` (2-regular, `N=I+A`, eigenvalues `3,1,1,-1`):
`c4(v)=21`, `c5(v)=61` (exact integers; also obtained by pure-Python integer matrix powers).
With `w0 = 21^3 · 61^(-223/100)` and `χ̄_f(C4)=2`:

```
φ_cand(C4) = 2 / w0 = 2 · 61^(223/100) / 21^3 = 2 · 61^(223/100) / 9261.
```

So `φ_cand(C4) > 2  ⇔  61^(223/100) > 9261  ⇔  61^223 > 9261^100`.

- Pure integer certificate: `61^223 > 9261^100` — **TRUE** (`61^223` has 1323 bits,
  `9261^100` has 1318 bits; `log10(61^223/9261^100) = 1.4627647872`).
- Certified rational bracket (`q = 10^12`):
  `L61 = 9578.235968467907 ≤ 61^(223/100) < 9578.235968467908 = U61`,
  verified exactly as `L61^100 < 61^223 < U61^100` in `Fraction` arithmetic.
- Therefore `φ_cand(C4) ∈ [2.068510089292280963..., 2.068510089292281179...]`, an interval
  entirely above `2` (lower excess `0.06851008929228096...`).
- Since `C4 ≤ Kbar_2` forces `φ(C4) ≤ φ(Kbar_2) = 2`, the candidate is not a spectral point.
  No floating-point step is used in this certificate.

---

## 2. Independent tensor-closure (Vrana C2) counterexample on `C9 ⊠ C9`

The candidate claims tensor closure of `C(G)=D_w QSTAB(G)° ∩ STAB(G)°` because `w` is
tensor-multiplicative and `QSTAB°` is tensor-closed. The intersection with `STAB°` is **not**
tensor-closed, and `(G,H)=(C9,C9)` gives an explicit counterexample.

For `C9`: `c4(v)=19`, `c5(v)=51` (exact integers), so
`w0 = 19^3 / 51^(223/100) = 6859 / 51^(223/100) = 1.0675280867251489...`.
Let

```
b = (2 w0 / 9) · 1_9 = 0.23722846371669976... · 1_9.
```

**`b ∈ C(C9)`:**

1. `b/w0 = (2/9)·1_9 = (1/9) Σ_{i=0}^{8} 1_{edge(i,i+1)} ∈ conv{1_C : C clique} = QSTAB(C9)°`,
   so `b ∈ D_w QSTAB(C9)°`.
2. `α(C9)=4` (exhaustive check over all 512 subsets; unique max sets given in output).
   Every independent set `I` of `C9` has `|I| ≤ 4`, so
   `b(I) ≤ 4·(2w0/9) = 8w0/9 < 1` because `w0 < 9/8`; exact integer certificate:
   `8^100 · 6859^100 < 9^100 · 51^223` — **TRUE**. Hence `b ∈ STAB(C9)°`.

**Explicit independent set `J ⊂ V(C9 ⊠ C9)` of size 18** (verified pairwise non-adjacent
exactly; `α(C9²)=18` also confirmed by MILP):

```
J = [(0,0),(0,4),(1,2),(1,6),(2,4),(2,8),(3,1),(3,6),(4,3),
     (4,8),(5,1),(5,5),(6,3),(6,7),(7,0),(7,5),(8,2),(8,7)]
```

Then with `b⊗b ∈ C(C9) ⊗ C(C9)`:

```
Σ_{(u,v) ∈ J} (b⊗b)_{(u,v)} = |J| · (2w0/9)^2 = 18 · 4 w0^2 / 81 = (8/9) w0^2
                            = 1.012992191952939659... > 1.
```

Exact certificate: `8^50 · 6859^100 > 9^50 · 51^223` — **TRUE**
(`log10` margin `0.2803048936`). Certified rational lower bound via `q=10^12`:
`(8/9)·w0_lower^2 = 1.012992191952939379... > 1`
(`w0_lower^2 > 9/8` verified with `Fraction`).

Since `STAB(C9 ⊠ C9)° = {c ≥ 0 : Σ_{v∈I} c_v ≤ 1 ∀ independent I}`, `b⊗b` is **not** in
`STAB(C9 ⊠ C9)°`, hence not in `C(C9 ⊠ C9) = D_{w(C9⊠C9)} QSTAB(C9⊠C9)° ∩ STAB(C9⊠C9)°`.
Therefore

```
C(C9) ⊗ C(C9)  ⊄  C(C9 ⊠ C9)      (Vrana C2 fails)
```

with both the corner element `b` (closed form) and the violating independent set `J`
explicit and independently verified. (For orientation: `φ_cand(C9)=4.2153457655663455`,
`φ_cand(C9)^2 = 17.7691399233 < 18 = α(C9²)`, so even the scalar `φ_cand` is not
submultiplicative on `C9²`; the vector witness above is the stronger corner-level statement.)

---

## 3. Status summary

| Item | Status |
|---|---|
| Co-homomorphism maps `C4≡Kbar_2`, `P3≡Kbar_2`, `P6≡Kbar_3`, `P6≤C7` | **proved/procedurally exact** (backtracking — written-proof level) |
| Candidate scalar values (14 keys) | recomputed; matches frozen output `≤1.8e-15` |
| `φ_cand(C4) > 2` | **computer-assisted (exact arithmetic)**: `61^223 > 9261^100`, rational bracket `[2.068510089292280963, 2.068510089292281179]` |
| `C(C9)⊗C(C9) ⊄ C(C9⊠C9)` with explicit `b`, `J` | **computer-assisted (exact arithmetic)**: `8^50·6859^100 > 9^50·51^223`, rational lower bound `1.012992191952939379 > 1` |
| Candidate `P2-W04-CLOSEDWALK-FCC` | **REFUTED / killed**; not a spectral point; no survivor |

**Files:** `script.py` (self-contained), `output.json` (full JSON), `run.log` (empty, exit 0),
`submission.json`, `ROUND2_REPORT.md`, `ROUND2_REPORT.json`.

**Closed-bucket note:** no new point is proposed. This is a candidate-specific refutation of
the Round-1 gate-only table `P2-W04-CLOSEDWALK-FCC`; it confirms that a 14-key numeric gate
pass does not witness Vrana's axioms. It is consistent with Buckets 1/3/10/16/24 (the
`QSTAB°∩STAB°` corner is not a valid tensor-closed convex-corner family; its scalar table
violates co-homomorphism monotonicity).

**Independent-audit hooks for Pod 4 / pod2-vrana:** verify integer inequalities
`61**223 > 9261**100` and `8**50 * 6859**100 > 9**50 * 51**223`; verify the 18-element set
`J` has no adjacent pair in `C9 boxtimes C9`; verify `b=(2w0/9)1` lies in `C(C9)` via the
edge-average identity and `α(C9)=4`, `w0<9/8`.
