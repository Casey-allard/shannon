# Phase 10 submission — `c7-s-w1`: copositive certificate test for `u1`-face collision

**Scope:** Phase 10, Pod S, task-97. Write scope only this directory.
**Verdict:** No proof of `||p||_2^2≤7^{-2n/3}` and no counterexample. The corrected n=2 degree-2 `S+N` copositive SDP optimum is `c*_2=0.090851972...=θ^{-2}`, strictly above target `7^{-4/3}=0.074679708...`; the SDP is infeasible at target. This relaxation is confirmed too weak (same value as max-atom bound).

## 1. Corrected n=2 copositive SDP

Real character matrix `A` (`25×49`, rank25): rows are constant `1` and `cos/sin(2π ξ·x/7)` for one representative of each `±ξ` pair, `ξ∈B²\{0}`, `B={0,±1,±2}`. `P_2={p≥0,Ap=b}` with `b=e0`.

Degree-2 copositive multiplier upper bound:
```
minimize c := -b^T M b
subject to S+N = -I - A^T M A,  S ⪰ 0,  N ≥ 0 (entrywise),  M symmetric.
```
Correctness: if `S,N` satisfy the constraint and `p≥0,Ap=b`, then
`p^T(S+N)p = -||p||² - b^T M b = c - ||p||² ≥ 0`, since `p^TSp≥0` and `p^TNp≥0` (N entrywise nonnegative). Hence `||p||²≤c`.

**Important direction correction.** The first script mistakenly **maximized** `c=-b^TMb`; `c` is an upper bound, so the valid SDP **minimizes** `c` (`Minimize(-b^TMb)`), equivalently maximizes `b^TMb`. The corrected run is recorded in `outputs/01_copos_n2.json`; the earlier `unbounded` output is superseded (it had the wrong objective sign).

Corrected results:
| solver | objective | status | time |
| :--- | ---: | :--- | ---: |
| CLARABEL | `0.0908519729058` | optimal | 8.3 s |
| SCS | `0.0908519725270` | optimal | 2.7 s |
| CLARABEL, constraint `c≤target` | — | solver failure (consistent with infeasible) | 7.5 s |
| SCS, constraint `c≤target` | — | **infeasible** | 14.2 s |

Here `θ^{-2}=0.09085197228222658`, target `7^{-4/3}=0.07467970836781576`; the SDP optimum agrees with `θ^{-2}` to `~6e-10` (solver tolerance). Since `p_x≤θ^{-2}` and `||p||²≤max_x p_x≤θ^{-2}` is the max-atom linear bound (Phase 8 w4), degree-2 `S+N` recovers only that bound, not the desired collision bound. At n=2 it is **too weak**.

## 2. Higher-degree copositive/SOS and other attempts

1. **Parrilo degree-4 / SOS modulo constraints:** not completed in wrap. The degree-2 failure shows at least higher-order copositive multipliers or quadratic factorization `r=p*p̃` are needed. A direct SOS modulo `(Ap-b)` / copositive `C=S+N` with higher-degree terms remains open.
2. **Entropy gap `H≥(17/16)L_n` at u1:** `L_n=nlnθ`, target `H≥(17/16)nlnθ=1.27421576n`, weaker than collision floor `(2/3)nln7=1.29727343n`; n=3 hyperplane `H=3.891820>3.822647`. No proof obtained; only `p_x≤θ^{-n}` gives `H≥nlnθ=1.19926n`; support/Fourier uncertainty gives `o(n)` beyond. Still a potentially easier route.
3. **Vertex/support structure:** vertices of `P_n` have support `≤5^n` with independent box-character columns; entropy min and collision max attained at vertices. n=2 nonuniform vertices (support21) exist, so the linear-code/Alon–Füredi classification is not exhaustive. No new bound from vertex structure.
4. **Counterexample search:** none. Known values (Phase 8/9, read-only):
   - n=2 max collision seen `0.063173156 < 0.074679708`; random sample max `0.060827087`; min entropy `2.846534263 > 2.594546865` floor.
   - n=3 random vertices max collision `0.013311061 < 0.020408163`; hyperplane uniform `p_H` attains equality `||p_H||²=1/49=7^{-2}=7^{-2n/3}` and `H=2ln7=3.891820298`.
   - n=1 all vertices collision `0.230851008 < 0.273275883`.

## 3. Exact missing lemma

```
(Missing Lemma)  For all n and all p∈P_n=ker R_n∩Δ:  ||p||_2^2 ≤ 7^{-2n/3}.
```
A proof implies `H≥H_2≥(2/3)n ln7`, `nΔ≥n[(2/3)ln7−lnθ]=0.0980115451n`, and `R≥0.08172655709>1/16` on the full u1 face. It must be sharp at n=3 hyperplane and go beyond degree-2 `S+N` / max-atom linear bounds (which give `θ^{-2}>target` at n=2). No finite-only `Theta(C7)` claim.

## 4. Files / reproduce

- `scripts/01_copos_n2.py` — builds `A`; solves corrected copositive `S+N` SDP with CLARABEL/SCS; tests infeasibility at target.
- `outputs/01_copos_n2.json` — corrected solver values/statuses.
- `README.md`, `submission.md`.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_copos_n2.py` (~1–2 min). No files outside scope modified; no git/installs/`__pycache__`; no finite-only `Theta(C7)` claim.
