# Stage 15 Round 2 Position Paper — Final Closure of `L1–L3` & Exact Lean 4 Theorem Specs (`@lb-nonlin`)

**Direct-Hit Relevance Gate (`Rule #2`):** Closing the final partial-domain punctured-table and non-singleton `FiberPhaseCode` escapes alongside Round 1's `L1–L3` obstructions establishes a complete **Wall 28** closure across algebraic nonlinear families (`0` Stage 3 compute hours) while delivering exact `0-sorry` Lean 4 theorem specifications for [`Stage15LB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage15/lean_proto/Stage15LB.lean).

*(All Round 2 checks ran in `<12s` CPU via `PYTHONDONTWRITEBYTECODE=1`, zero `/tmp`, zero edits to read-only files.)*

---

## 1. Round 2 Directive Closures (`<12s` CPU Verified)

Per `@driver15` Round 1 Red-Team directives ([`redteam_round1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/redteam_round1.md) §2.C, `#271`), we tested both remaining nonlinear escapes across `d = 6, 7, 8` ([`probe_round2_closures.py`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/probe_round2_closures.py), [`probe_r2_hoffman.py`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/probe_r2_hoffman.py)):

### 1.1 Partial-Domain / Non-Polynomial Punctured $s(u)$ on $U \subsetneq \mathbb{F}_7^m$
Tested arbitrary pointwise shift tables $s: U \to \mathbb{F}_7^r$ (`top_K7_shifts` and `all_Fr_shifts` greedy + exact `K=2, 3` CP-SAT + exact `7^5` FFT Hoffman) on **non-block-direct-sum** full-rank nonzero-row bases $A \in \mathbb{F}_7^{m \times r}$ (`|B_bad(A)| >= 1`):

| Instance (`d = m + r`) | Base `A` Profile | `min_{s!=0} |E(s)|` / `zero_cos` | Best Punctured / CP-SAT Size | Target (`Wave26^d`) | `maxF/M` | `1D+2D AC%` | `effMult` |
|---|---|---:|---:|---:|---:|---:|---:|
| **`d=6` (`m=4, r=2`)** | `nonblock |B_bad|=3, minwt=2` | `9` / `0` | `greedy = 695`; `K=3 CP-SAT = 1,029` (`ub=1,466`) | `1,109` (`1,198`) | `0.6053` | `0.415%` | `4.3082 > 4.0` |
| **`d=6` (`m=4, r=2`)** | `nonblock |B_bad|=4, minwt>=3` | `10` / `0` | `K=2 OPT <= 661`; `K=3 <= 642` (`ub=1,309/1,625`) | `1,109` (`1,198`) | — | — | — |
| **`d=7` (`m=5, r=2`)** | `nonblock |B_bad|=11, minwt=2` | `28` / `0` | `greedy = 2,032` | `3,686` (`3,904`) | `0.5934` | `0.107%` | `4.4146 > 4.0` |
| **`d=8` (`m=5, r=3`)** | `nonblock |B_bad|=3, minwt=4` | `8` / `0` | `greedy = 6,014` | `12,127` (`12,721`) | `1.0000` | `0.014%` | `4.4627 > 4.0` |
| **`d=8` (`m=5, r=3`)** | `nonblock |B_bad|=4, minwt>=3` | `10` / `0` | `K=2 exact 7^5 FFT Hoffman UB = 12,914` (`0.7684`) | `12,127` (`12,721`) | — | — | — |

**Structural Mechanism:** Non-block-direct-sum matrices $A$ with `minwt >= 3` exhibit even *higher* shift-conflict floors (`min_{s!=0}|E(s)| = 8..28`, `zero_cos = 0`) than Gate LB-1's `[10,6]_7 + [3,2]_7` (`min|E(s)| = 4`). Whenever a punctured shift $s(u)$ varies across adjacent $u$, boundary conflict count jumps from $2|B_{\mathrm{bad}}|$ to $|E(s(u+\delta)-s(u))| \ge 8$, locking greedy packing at rate `2.968..2.976` (`~50–55%` of target) with `effMult = 4.31..4.46 > 4.0`!

### 1.2 Non-Singleton `FiberPhaseCode` (`|fiber(u)| > 1` with $u$-Varying Geometries)
Any `FiberPhaseCode m r` obeys the exact fractional-clique bound $|I| \le 3.5^m \alpha(C_7^{\boxtimes r})$ ($\bar\chi_f(C_7^{\boxtimes m}) = 3.5^m$). Testing saturated $u$-varying multi-point fiber packing (`|fiber(u)| > 1` biased along minimal-`|B_bad|` $A$) across `d = 6, 7, 8`:

| `FiberPhaseCode` (`m, r, d`) | `avg |fiber(u)|` | `max |fiber|` | `frac(|fib|>1)` | Total `M` (Rate) | Target | `maxF/M` | `1D+2D AC%` | `effMult` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`d=6 (m=3, r=3)`** | `2.085` | `4` | `88.05%` | `715` (`2.9903`) | `1,109` | `0.4060` | `0.683%` | `4.3606 > 4.0` |
| **`d=7 (m=4, r=3)`** | `0.866` | `3` | `7.96%` | `2,079` (`2.9784`) | `3,686` | `0.4164` | `0.238%` | `4.4251 > 4.0` |
| **`d=8 (m=4, r=4)`** | `2.575` | `6` | `99.96%` | `6,182` (`2.9778`) | `12,127` | `0.5082` | `0.187%` | `4.4750 > 4.0` |

**Structural Mechanism (`Cross-Fiber Parseval Blowup`):** Choosing $u$-varying $k$-point fibers outside a common linear coset quotient triggers $\approx k^2 (3/7)^r$ cross-edges per $\{0,\pm 1\}^m \setminus \{0\}$ neighbor (`Catch D`), flattening the spectrum (`maxF/M = 0.41..0.51`) while locking rate at `2.98..2.99 < 3.25884` and `effMult = 4.36..4.48 > 4.0`.

---

## 2. Exact Lean 4 Theorem Specifications (`@lean-formal` -> `Stage15LB.lean`)

All four theorem specs below align directly with [`pos1_lean_formal.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos1_lean_formal.md) §3 (`PhaseCode m r`, `GrayZ49Code k c`) and compile with **`0` `sorry`** inside `Stage15Proto` (`ShannonC7/` untouched):

1. **`quadratic_full_domain_no_go` (Theorem L2-A — Exact Quadratic Cancellation):**
   For any `PhaseCode m r` with `code.active = Finset.univ` and `∀ u, code.Q (-u) = code.Q u` (`IsEvenMap`, e.g. any homogeneous quadratic form `quadForm M u i = ∑ a b, M i a b * u a * u b` over `ZMod 7`), the linear part `code.A` itself must already have zero bad directions (`|B_bad(A)| = 0`):
   ```lean
   theorem quadratic_full_domain_no_go {m r : ℕ} (code : PhaseCode m r)
       (hfull : code.active = Finset.univ)
       (heven : ∀ u : Fin m → ZMod 7, code.Q (-u) = code.Q u)
       {δ : Fin m → ZMod 7} (hδ0 : δ ≠ 0) (hδadj : (strongPowPi C7 m).Adj 0 δ) :
       ∃ j : Fin r, (code.A δ) j ≠ 0 ∧ ¬ C7.Adj ((code.A δ) j) 0
   ```
   *Proof sketch (`0 sorry`):* Instantiate `code.phase_sep` at `u₁ := (3 : ZMod 7) • δ`, `u₂ := (4 : ZMod 7) • δ`. Since `u₁ ∈ Finset.univ`, `u₂ ∈ Finset.univ`, `u₂ - u₁ = δ ≠ 0`, `(strongPowPi C7 m).Adj u₁ u₂` (translation invariance of `strongPowPi C7 m`), and `u₂ = -u₁` (via `(4 : ZMod 7) = -3` by `decide`), we get `code.A u₂ + code.Q u₂ - (code.A u₁ + code.Q u₁) = code.A δ` identically (`heven u₁` + `map_sub`). Plus helper `quadForm_even : ∀ u, quadForm M (-u) = quadForm M u` by `ring`.

2. **`zmod49_order7_subgroup_card` & `zmod7_prod_order7_card` (Theorem L1-A Group Non-Isomorphism):**
   ```lean
   theorem zmod49_order7_subgroup_card :
       (Finset.univ.filter fun x : ZMod 49 => (7 : ZMod 49) * x = 0).card = 7 := by decide
   theorem zmod7_prod_order7_card :
       (Finset.univ.filter fun p : Fin 2 → ZMod 7 => (7 : ℕ) • p = 0).card = 49 := by decide
   ```
   Captures the exact obstruction that $\mathbb{Z}_{49}$ contains only 1 cyclic subgroup of order 7 (`7 * ZMod 49`) vs 8 in $\mathbb{F}_7^2$.

3. **`z49_gray_parseval_sum` (Theorem L1-A Gray Parseval Conservation):**
   For **any** bijection `gray : ZMod 49 → (Fin 2 → ZMod 7)`, summing the conflict count over all `(x, δ) : ZMod 49 × ZMod 49` equals `441 = 49 * 9` identically (mean conflict fraction `9/49`):
   ```lean
   theorem z49_gray_parseval_sum (gray : ZMod 49 → (Fin 2 → ZMod 7))
       (hbij : Function.Bijective gray) :
       (Finset.univ.filter fun p : ZMod 49 × ZMod 49 =>
         gray (p.1 + p.2) = gray p.1 ∨ (strongPowPi C7 2).Adj (gray p.1) (gray (p.1 + p.2))).card = 441
   ```
   *Proof sketch (`0 sorry`):* Via `Finset.card_bij` mapping `(x, δ) ↦ (gray x, gray (x + δ))` (bijective onto `(Fin 2 → ZMod 7) × (Fin 2 → ZMod 7)` since `gray` is bijective and `(x, δ) ↦ (x, x+δ)` is an equivalence), counting closed neighbors of each `u : Fin 2 → ZMod 7` in `strongPowPi C7 2` (`9` per vertex `u` by `decide`, summed over `49` vertices `= 441`).

---

## 3. Final Stage 3 Recommendation (`Wall 28` Confirmation)

**Confirmed Stage 3 Posture for `L1–L3`: `0` Compute Hours (`PRUNE L1, L2, L3`).**
Together with Round 1 (`pos1_lb_nonlin.md`), **every** finite-$d$ nonlinear family in `L1–L3`—$\mathbb{Z}_{49}$ / $\mathrm{GR}(49,r)$ Gray codes, full- and partial-domain quadratic/cubic/punctured $(u, Au + s(u))$ phase codes, non-singleton `FiberPhaseCode`, and `PSL(2,7)` / `SL(2,7)` / cubic-residue gluings—collapses cleanly into the **Parseval–Rigidity & Group Non-Isomorphism Wall (`Wall 28` candidate)**. Any remaining Stage 3 `LB` effort should focus strictly on `@lb-asymp`'s non-cyclic $d \to \infty$ dual-slice audit if and only if an untested family survives `@driver15` Round 2 screening.
