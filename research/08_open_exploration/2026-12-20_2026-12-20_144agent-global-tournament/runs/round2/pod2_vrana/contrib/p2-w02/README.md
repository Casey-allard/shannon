# Round-2 contribution — `p2-w02` (exact feasibility/closure support for PO-1)

**Agent:** `p2-w02` · **Pod:** `pod2_vrana` · **Subteam:** `poset_closure`
**Workstream:** PO-1 support (`runs/round2/po1_closedwalk_fcc/` lead `p2-w04`)
**Object audited:** frozen Round-1 candidate `P2-W04-CLOSEDWALK-FCC`:
`N(G)=I+A_G`, `c_j(v,G)=((N(G))^j)_{vv}`, `w_v(G)=c4(v,G)^3*c5(v,G)^(-2.23)`,
`C(G)=D_{w(G)} QSTAB(G)^o ∩ STAB(G)^o`, `phi(G)=1/max_{b∈C(G)} min_v b_v`.

## Verdict: `refuted` (proof-level explicit counterexamples)

The PO-1 object is **not** a Vrana spectral point / tensor-closed corner. It fails **P4 (co-homomorphism contravariance)** already on the minimal poset (`P6 ≤ C7`) and fails **P3 (disjoint-union additivity)** on `(P6, K2)`. Both failures are given with exact algebraic witnesses and exact integer comparisons; no numerical-gate inference is involved.

## 1. Exact structural reduction (proved)

Let `τ_G(q) = min{ Σ_C y_C : y_C≥0 over cliques C, Σ_{C∋v} y_C ≥ q_v ∀v }` be the fractional clique-cover function of vertex weights `q`; by LP duality `τ_G(q)=max_{x∈QSTAB(G)} Σ_v q_v x_v`. Then for every finite graph `G`:

```
phi(G) = max( alpha(G), tau_G(1/w(G)) ).
```

Proof: `C(G)` is a convex, downward-closed corner. For any `b∈C(G)`, `(min_v b_v)·1 ≤ b` componentwise, so `(min_v b_v)·1 ∈ C(G)`; hence the max-min radius is attained at a uniform vector `c·1`. Now `c·1 ∈ STAB(G)^o ⇔ c ≤ 1/α(G)`, and `c·1 ∈ D_w QSTAB(G)^o ⇔ c/w ∈ QSTAB(G)^o ⇔ τ_G(c/w) ≤ 1 ⇔ c ≤ 1/τ_G(1/w(G))`. Therefore `max min b = 1/max(α(G), τ_G(1/w(G)))`, i.e. `phi(G)=max(α(G), τ_G(1/w(G)))`. The corner has the exact finite description

```
C(G) = { b ≥ 0 : b_I ≤ 1 for every independent set I of G,
                  Σ_v (b_v/w_v) x_v ≤ 1 for every x ∈ QSTAB(G) }.
```

Immediate consequences: validity (`C(G)⊆STAB(G)^o`, `phi≥α`) and P1 concavity (convex corner) hold automatically. For regular vertex-transitive `G`, `phi(G)=max(α(G), χ̄_f(G)/w_const)`; for perfect `G` (QSTAB=STAB), `τ_G(1/w)=max_{I indep} Σ_{v∈I} 1/w_v`.

## 2. C(G) and phi(G) on small graphs (exact Decimal values, 70 digits internally)

`script.py` recomputes exact integer closed-walk counts `c4,c5` and `w_v=c4^3 c5^{-223/100}` and evaluates the exact closed forms above. Values (`phi` displayed to 12 decimals; full 30-digit strings in `output.json`):

| G | n | α | w (constant if regular) | φ(G) |
|---|---:|---:|---:|---:|
| K2 | 2 | 1 | 1.057018040561 | 1 |
| K3 | 3 | 1 | 1.091866899613 | 1 |
| K4 | 4 | 1 | 1.117287138072 | 1 |
| Kbar_2 | 2 | 2 | 1 | 2 |
| Kbar_3 | 3 | 3 | 1 | 3 |
| Kbar_4 | 4 | 4 | 1 | 4 |
| P3 | 3 | 2 | 0.820688789505 (ends) | 2.436977360452 |
| P4 | 4 | 2 | nonregular | 2.436977360452 |
| P6 | 6 | 3 | 0.820688789505 (ends) | 3.373720863911 |
| Pbar6 | 6 | 2 | nonregular | 2.274026192151 |
| C4 | 4 | 2 | 0.966879499574 | 2.068510089292 |
| C5 | 5 | 2 | 0.979773330261 | 2.551610584596 |
| C6 | 6 | 3 | 1.067528086725 | 3.000000000000 |
| C7 | 7 | 3 | 1.067528086725 | 3.278602262107 |
| Cbar7 | 7 | 2 | 0.969695002218 | 2.406254882201 |
| C9 | 9 | 4 | 1.067528086725 | 4.215345765566 |
| Cbar9 | 9 | 2 | 1.005039953098 | 2.238716971463 |
| Pet | 10 | 4 | 0.942193003254 | 5.306768340168 |
| Petbar | 10 | 2 | 0.951011663291 | 2.628779537096 |

These reproduce all frozen Round-1 gate values of `P2-W04-CLOSEDWALK-FCC` (P3=2.4369773604518, C4=2.0685100892923, P6=3.3737208639110, C9=4.2153457655663, Pet=5.3067683401684, C5=2.5516105845956, C7=3.2786022621072, Cbar7=2.4062548822007) to all shown digits. Note `C6`, `C4`, `K2,K3,K4` are clamped to `α` (for them `χ̄_f/w < α`), showing the max in the reduction is active.

## 3. Proof-level P4 counterexample (corner contravariance + scalar monotonicity)

`P6 ≤ C7` in the co-homomorphism order. An explicit homomorphism `φ: \bar{P6} → \bar{C7}` (verified on all 10 complement edges) is
`φ(0)=0, φ(1)=0, φ(2)=4, φ(3)=4, φ(4)=2, φ(5)=2` (0-indexed P6 vertices 0-1-2-3-4-5).

Let `w_C7 = 19^3·51^{-223/100} = 1.06752808672514894…`, `w_P6(0)=w_P6(5)=9^3·21^{-223/100}=0.82068878950488…`, and `w_P6(2)=w_C7` (indeed `c4(P6)=[9,18,19,19,18,9]`, `c5(P6)=[21,46,51,51,46,21]`). Set

```
b = c·1_7 ,   c = 2 w_C7 / 7 = 0.30500802477861398…
```

- `b ∈ C(C7)`: `b∈STAB(C7)^o` needs `3c = 6w_C7/7 = 0.9150240743… ≤ 1`; exact integer check `(6·19^3)^100 ≤ 7^100·51^223` is **TRUE**. For the weighted part, `c/w_C7 = 2/7`; every `x∈QSTAB(C7)` satisfies the 7 edge inequalities `x_i+x_{i+1}≤1`, summing to `2Σx_i≤7`, so `(2/7)Σx_i≤1`, hence `c·1 ∈ D_w QSTAB(C7)^o`.
- Pullback `b∘φ = c·1_6`. For the independent set `I={0,2,5}` of P6,
  `Σ_{v∈I} (b∘φ)_v / w_P6(v) = c(2/w_P6(0) + 1/w_C7) = (2/7)(2 w_C7/w_P6(0) + 1) = 1.02901193685589184… > 1`.
  Thus `b∘φ ∉ QSTAB(P6)^o = STAB(P6)^o` (P6 is perfect) and therefore `b∘φ ∉ C(P6)`.
  Exact integer certificate: `19^300·7^223·4^100 > 5^100·9^300·17^223` is **TRUE** (equivalently `(19/9)^3·(7/17)^{223/100} > 5/4`).

So P4 corner contravariance (`φ: \bar H→\bar G` ⇒ `C(H) ⊇ φ^*(C(G))`) fails with explicit `b`. Equivalently the scalar values satisfy `phi(P6)=3.373720863910995… > phi(C7)=3.278602262107158…` (difference `0.095118601803837…`), violating `f(H)≤f(G)` which P4 implies. A second independent scalar violation: `Pbar6 ≤ Cbar9` via hom `P6→C9` (`0→1,1→0,2→1,3→0,4→1,5→0`), with `phi(Pbar6)=2.274026192151… > phi(Cbar9)=2.238716971463…`.

## 4. Proof-level P3 counterexample (disjoint-union additivity)

For any spectral point, P3 implies `f(G⊔H)=f(G)+f(H)` (maximize the P3 entropy formula over `p`). Our `φ` is computed by `max(α,τ)`; `τ` and `α` are additive on disjoint unions, but the max of the two is not. Explicitly `G=P6`, `H=K2`:

```
phi(P6) = 2/w_P6(0) + 1/w_P6(2) = 3.373720863910995…   (τ>α=3)
phi(K2) = 1                                            (α=1 > τ=1/w_K2=0.946057646725…)
phi(P6⊔K2) = max(α=3+1, τ(P6)+τ(K2)) = max(4, 3.373720863910995…+0.946057646725595…)
           = 4.319778510636591…  <  4.373720863910995… = phi(P6)+phi(K2)
```

Deficit `0.053942353274404…`; this violates P3/disjoint-union additivity. (`w_K2=2^{0.08}=1.057018040561…`.)

## 5. Axiom ledger

- **P1 concavity:** holds automatically — `C(G)` is a convex corner and `F(G,P)=min_{b∈C(G)} Σ P_v log(1/b_v)` is concave in `P`.
- **Validity:** holds by construction, `C(G)⊆STAB(G)^o` ⇒ `φ(G)≥α(G)`.
- **P2 tensor closure:** the `D_w QSTAB(G)^o` factor is tensor-closed (products of cliques are cliques and `w` is tensor-multiplicative since `c_j((u,v),G⊠H)=c_j(u,G)c_j(v,H)`); only the `STAB(G)^o` intersection can fail. Our non-exhaustive search over 40 sampled extreme points per graph for 11 small graphs n≤6 (2803 product-vector tests, maximizing independent-set weight in `G⊠H` by MILP) found best value `1.0`, no violation in that sample; this is **not** a proof. The lead relayed that `p2-w11`/`p2-w04` found explicit tensor-closure counterexamples on `C7/C17`; that is consistent with the theorem-level refutation above and is not independently re-verified here.
- **P3 disjoint union:** **REFUTED** (see §4).
- **P4 co-homomorphism:** **REFUTED** (see §3).

## 6. Closest buckets / duplicate note

The PO-1 object was registered under Buckets 1,3,10,16,24 (volume/packing, PSD/θ, non-self-dual cones, fractional/noncommutative Haemers, non-self-dual cone-Bessel). This contribution is a **refutation of that candidate**, not a new mechanism or candidate; it does not enter the candidate pool and is not a duplicate of any closed construction. It supports the Round-2 PO-1 verdict: `P2-W04-CLOSEDWALK-FCC` is killed by Vrana P4/P3.

## 7. Files / reproduction

- `script.py` — self-contained deterministic recomputation: exact integer closed-walk counts, 70-digit Decimal weights, exact φ table, exact P4/P3 witnesses and integer certificates, axiom ledger. Produces `output.json`.
- `output.json` — exact captured output.
- `README.md` — this file.
- `submission.json` — Round-2 template fields with `status: "refuted"`, `is_candidate: false`, `gate_passed: false`.

Run from this directory with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`. No `__pycache__`; no Round-1 files modified; no commits.

**Immediate reporting done:** verdict and exact witnesses sent to `pod2-vrana` and `pod2-vrana/p2-w04`. Status: `refuted` (proof-level exact counterexamples).

## 8. Final redirect / audit addendum

Per `ROUND2_REDIRECT.md`, PO-1 search stopped and this support contrib is finalized. The assigned independent audit reproduction of the `P3<=Kbar_2` and `P6<=C7` violations (exact values + edge-verified hom maps + exact integer certificates) is in `runs/round2/refutation_audit/contrib/p2-w02/`.
