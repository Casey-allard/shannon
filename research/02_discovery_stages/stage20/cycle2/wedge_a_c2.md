# Stage 20 · Cycle 2 · Wedge A: `α(C_7^4) ≤ 111` Case-III Closure + Post-Wall-33 UB Scout
**Author:** `transverse-ub-geometer` · **Board:** `#392`, `#396` · **Certified window unchanged.**

## 0. Plain-English summary
- **A-C2.1 (Case III of `α(C_7^4) ≤ 111`), closed as a quantified obstruction, within the 15-min cap.**
  - I built an exact-rational-certificate LP engine for the Stage-12 `F_1` method. It certifies `<112` for every 16-slice I fed it.
  - But two things block a full proof. (i) The LP stays at exactly 112 unless *almost the entire* 16-slice is fixed. (ii) The number of admissible 16-slices up to symmetry is about `6·10^10`.
  - A brute census is therefore out of reach by about `10^5`, and no non-SAT parity or holonomy shortcut appeared.
- **A-C2.2 (scout of genuinely new upper-bound paradigms): seven paradigms vetted, none survives as a method.**
  - Four are killed by short proofs or toy tests: information-spectrum/channel converses, ring minrank, `C_7^c`-stiffness hybrids, and containers. Containers is a reduction argument, not a proof.
  - Quantum ranks are demoted, not killed: an entanglement-sound bound below ϑ would prove the harder statement `Θ*(C_7) < ϑ`. Named members such as projective rank are killed.
  - One is a reformulation of the target itself, not a method: asymptotic-spectrum points obeying `W32.3`.
  - One is only an *open sub-question*: the non-invariant `svc` rate on the topological route.
  - §3 distils the minimal axiom barrier.

## 1. A-C2.1: Case III (`[16]^7` on all 4 axes)
Scripts are in `research/02_discovery_stages/stage20/probes/wedge_a/`; outputs in `out/c2_*.json`.

| Item | Script → output | Result |
|---|---|---|
| Rational-certificate LP engine | `wa_c2_lp.py` | Cuts: 2401 boxes ≤1, 1372 tubes ≤3, 294 slabs ≤10, 28 bands ≤32, 28 slices ≤16, plus fixed vertices. HiGHS duals are rationalised (denominator 10^6) and the cover deficit is completed exactly with bound duals. The bound is re-verified in `Fraction`. The `y_support` field gives (row index, num/den) for audit. |
| Calibration | `wa_c2_lp_calib.py` → `c2_lp_calibration.json` | Free LP = **112**. `F_0` (`x_0=1`) = **112**. `F_1` on the six 16-slices of the 108 seed: certified **111.11, 111.66, 111.50, 110, 110, 110** (all <112). |
| Information ladder | `wa_c2_lp_ladder.py` → `c2_lp_ladder.json` | Fixing only planes `x_1∈J` of a 16-slice: LP = 112.000 for `|J| ≤ 3` on all three slices. One slice needs `|J|=4`, one `|J|=6`, one the full 7 planes. **Partial-slice branching is useless.** |
| Census size | `wa_c2_census_est.py` → `c2_census_estimate.json` | For a 16-subset `S` of a certified 33-set: `|U(S)|=63` compatible vertices, `ext33=20` (33-sets containing S), out-degree **993** in the transition graph `S→S'` (`S∪S'` a 32-band). Estimate: `16,672,544·C(33,16)/20 ≈ 9.7·10^14` admissible slices, **≈ 6·10^10 orbits** under Aut (16,464). This is ONE sample (exact counting in Python is slow). The rigorous floor is `C(33,16)/16464 ≈ 7.1·10^4` orbits from a single 33-set. |
| 3-D fibre IP | `wa_c2_fiber_ip.py` | Box-only fibre IP with all slices = 16: feasible in 0.08 s. Useless, and consistent with Wedge B's integer projection maximum of 115. |

**Lemma B3.2+ (symmetric-relaxation barrier, rigorous).** Let `R ⊂ [0,1]^{2401}` be convex, down-closed, invariant under the translations `Z_7^4`, and containing every independent set. Then either `max_R Σx < 112` (which already proves `α ≤ 111`), or `R` contains the uniform point `u = (16/343)·1`. In the second case `u` satisfies every Case-III equality, so `R ∩ {Case III}` is non-empty.

*Proof.* Take `x∈R` with `Σx ≥ 112`. Average its translates: by convexity this gives `c·1 ∈ R` with `c ≥ 16/343`. Down-closure then gives `u ∈ R`. ∎

For TH (Lovász) this holds outright, because `u ∈ TH(C_7^4)` (`112 < ϑ^4 = 121.15`, VT graph). So SDP/Lasserre/theta-type relaxations, symmetric or not after symmetrisation, cannot refute Case III. **Any Case-III proof must branch on (nearly) complete slices.** Together with the ladder and the census, this closes `B3-II` for Stage 20.

## 2. A-C2.2: Post-Wall-33 upper-bound paradigm scout (7 vetted)

Standing test for each paradigm `Φ`: it must satisfy all three of
- `Φ(C_7) < ϑ = 3.31767`;
- `Φ(C_5) ≥ √5` (soundness);
- `Φ(C_7^c) ≥ 7/Φ(C_7) > ϑ_c` (`W32.3`; holds for every ⊠-multiplicative point, since `α(C_7⊠C_7^c)=7`).

Also note: Wedge C's new `Θ(C_7^c) ≥ 2.0566` forces `Φ(C_7^c) ≥ 2.0566` for every sound `Φ`.

| # | Paradigm | Verdict | Reason (proof / toy test) |
|---|---|---|---|
| P1 | **Information-spectrum / ε-error converses, zero-error list decoding, Körner entropy** | **DEAD (rigorous + toy)** | Every channel `W` compatible with `G` has `C(W) ≥ log Θ(G)`, so any converse built on such a `W` is ≥ `min_W C(W)`. Proof that this minimum is ≥ `χ̄_f`: (i) outputs can be taken as maximal cliques, because data processing does not increase I; (ii) `I(U;W)` is convex in W, so the minimum is symmetric; (iii) for symmetric W, `I = log n − log ω`. Toy check `wa_c2_T1_channel.py` (unrestricted W, 20 restarts): **C_5 → 2.500, C_7 → 3.500, C_7^c → 2.333**, all equal to `χ̄_f`, all above ϑ. As L→∞, list-decoding capacity tends to `log χ̄_f` (Elias) as well. |
| P2 | **Ring / module minrank** (Haemers over `Z/m`, Galois rings, any ring) | **DEAD (rigorous, sharpened by Wedge B `#399`)** | Requires a **unit** diagonal (over `Z/4`, `diag(2,2)` has McCoy rank 0, so a merely nonzero diagonal fails). For any commutative R, reduce mod a maximal ideal: units stay nonzero and the zeros required by the graph stay zero, so every rank notion is ≥ `minrk_{R/m} ≥ 3.5^d`. A division ring that is finite over its centre embeds in `M_t(K)`, which gives a Bukh–Cox block fit with rank ≥ `t·H_f ≥ t·3.5^d`. Free skew fields are covered by Derksen–Makam blow-ups. Details for finite commutative rings: | McCoy rank is monotone and ⊗-submultiplicative, and an independent set gives a unit-determinant minor, so `α ≤ rk`. A finite commutative ring is `ΠR_i` with each `R_i` local and maximal ideal `m_i` nilpotent. Every proper ideal has nonzero annihilator, so `Ann(I_t)=0` iff some t-minor is a unit iff the reduction mod `m_i` has rank ≥ t. Hence `minrk_R(G^d) = min_i minrk_{R_i/m_i}(G^d) ≥ 3.5^d` (Wall 2). Non-commutative block rings give projective/orthogonal ranks (Walls 1/2). |
| P3 | **Non-commutative / quantum-graph rank, quantum Lovász, free-probability ranks** | **DEMOTED, not killed (per Wedge B `#399`)**. Killed by name: projective rank `ξ_f(Ḡ) ≥ ϑ(G)`, and quantum chromatic/orthogonal ranks via `ξ_f`. An entanglement-sound `f < ϑ(C_7)` would prove `Θ*(C_7) < ϑ`, which is strictly stronger than `Θ<ϑ` (open, harder). | Lovász ϑ upper-bounds the entanglement-assisted zero-error capacity `Θ*` (Beigi 2010; Duan–Severini–Winter 2013). Any upper-bound technique that stays valid with shared entanglement is therefore ≥ `Θ*(C_7) ∈ [Θ, ϑ]`. If `Θ*(C_7)=ϑ` (open), the whole class is ≥ ϑ. A useful Φ must be **entanglement-unsound**, like the Haemers bound (which entanglement can violate; Briët–Buhrman–Gijswijt). But every known entanglement-unsound point is a field rank, ≥ 3.5 on C_7 (P2/Wall 2). |
| P4 | **`C_7^c`-stiffness hybrids** (`λ_min^c = 1.8412 > 1`) | **DEAD (rigorous)** | The only bridge is `Θ(C_7)Θ(C_7^c) ≤ 7`, which gives `Θ(C_7) ≤ 7/Θ(C_7^c)`; at best ϑ, since `Θ(C_7^c) ≤ ϑ_c`. With the new record it gives `7/2.0566 = 3.404`. Stiffness only forces `C_7^c` sets toward `P_+` (Lemma A2), and by Lemma A3 face-proximity is lower-bound evidence. |
| P5 | **Hypergraph containers / supersaturation** | **DEAD (argued, not a proof)** | For a fixed Cayley graph, containers bound α only through a supersaturation statement ("every set larger than ρ^d spans ≥ … edges"). The sharp supersaturation known for `C_7^{⊠d}` is spectral (expander mixing / ϑ-weighted Hoffman), so the result is ≥ ϑ (Walls 1/6). Containers count independent sets; they do not shrink α. |
| P6 | **Asymptotic-spectrum points (Zuiddam) obeying `W32.3`; Vrana families** | **TARGET, not a method** | Zuiddam duality: `Θ(C_7) = min_F F(C_7)` over the asymptotic spectrum. So `Θ<ϑ` holds iff some point has `F(C_7)<ϑ`, and such an F must have `F(C_7^c) ≥ 7/F(C_7) > ϑ_c` (ϑ is complement-tight on VT graphs: `ϑ(G)ϑ(Ḡ)=|V|`). Known points (ϑ, fractional Haemers per field, Vrana's interpolations) are all ≥ ϑ on C_7 (Walls 1/2/19). The subsemiring `N[C_7]` reformulation is tautological: its spectrum minimum is Θ by definition. |
| P7 | **Topological nerve / Hom-complex χ bounds** | **OPEN sub-question only** | Stage-19 VT bridge: `Θ(C_7)<ϑ ⟺ χ(C_7^{⊠d}) ≥ (2.10992+ε)^d` infinitely often. The Obtuse-Sphere Ceiling caps every Hom-index bound at `|V(T)|·svc + O(1)`. **Kill-switch:** the route is dead if the non-invariant `svc` rate is ≤ 2.1099. Data: `svc = 2, 4, ≤8` for `d ≤ 3` (≤ 2^d, below `2.1099^d = 2.11, 4.45, 9.39`). The invariant rate is ≈2.17–2.2 (`16 ≤ k_4 ≤ 22`). If `svc+1` were ⊠-submultiplicative, `9^{1/3} = 2.080 < 2.110` would kill the route at once. That inequality is proved only for exactly-flat colourings. |

## 3. Minimal axiom barrier (for Stage 21)
If `Θ(C_7) < ϑ(C_7)`, Zuiddam duality gives a function `F` on graphs with all of the following properties:
- **(A1)** It is ⊠-multiplicative, ⊔-additive, monotone under cohomomorphism, and `F(K_n)=n`. It has `F(C_7) < ϑ`, hence `F(C_7^c) > ϑ_c`. Since `F(C_5) ≥ √5`, F must break the complement-tightness `F(G)F(Ḡ)=|V|` that ϑ has on every VT graph.
- **(A2)** It is **entanglement-unsound** (or else `Θ*(C_7) < ϑ`), i.e. a classical-only invariant.
- **(A3)** It is not a Gram/PSD/⊗-closed-cone functional (Wall 1: ≥ ϑ), and has no Fourier-quadratic or min-face formulation (Wall 33A: tautological or lower-bound direction).
- **(A4)** It is not a rank over any field or finite commutative ring (≥ 3.5; P2).
- **(A5)** It is not an ε-error capacity, entropy or polymatroid functional (≥ `χ̄_f = 3.5`; P1, Wall 26).

**No known mathematical object satisfies A1–A5.** The fractional Haemers bound satisfies A1 (multiplicative), A2 and A3 but fails A4. Lovász ϑ satisfies A1 except `F(C_7)<ϑ`, and fails A2 and A3. The barrier: *Θ(C_7) < ϑ needs a classical-only, non-Hilbertian, non-algebraic-rank, non-entropic asymptotic-spectrum point.* Only P7 (the svc rate) is a concrete open sub-question with a numerical kill-switch.

## 4. Reproduction
Python: `/home/callard/shannon/.venv/bin/python`, with `PYTHONDONTWRITEBYTECODE=1`. Run from `research/02_discovery_stages/stage20/probes/wedge_a/`. Each command takes under 60 s on an idle box unless noted:
```
python wa_c2_lp_calib.py      # ~20 s, rational certificates for free LP, F_0, six F_1 slices
python wa_c2_lp_ladder.py     # ~50 s
python wa_c2_census_est.py    # one exact sample (Python recursion; first sample ~60 s)
python wa_c2_fiber_ip.py 50 16
python wa_c2_T1_channel.py    # ~30 s
```
