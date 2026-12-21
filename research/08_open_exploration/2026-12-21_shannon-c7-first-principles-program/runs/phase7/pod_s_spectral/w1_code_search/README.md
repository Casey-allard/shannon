# Phase 7 / Pod S / worker `c7-s-w1` — weak-TRMI at `u1` / hit-property linear codes

**Write scope:** only `runs/phase7/pod_s_spectral/w1_code_search/`. Rules unchanged:
pinned compute command, no git/installs/`__pycache__`/protected or other-pod writes;
prior dirs read-only.

## Bottom line

1. **No hit-property linear code has rate > 1/3 (analytic proof verified).**
   For `K<=F7^n`, `dim k`, generator columns `g_j∈F7^k`, the hit property is
   `∀m∈F7^k\{0} ∃j: m·g_j∈{3,4}`. The polynomial
   `P(x)=∏_{j=1}^n ((x·g_j)^2−9)` over `F7` has degree `2n`,
   `P(0)=(−9)^n≠0`, and vanishes on `F7^k\{0}` (if `m·g_j∈{3,4}` then square
   is `9≡2`; if all `m·g_j∈{0,±1,±2}`, their squares are in `{0,1,4}`, avoiding
   `2`). Alon–Füredi gives `2n≥k(q−1)=6k`, hence `n≥3k`, rate `k/n≤1/3`.
2. **Rate 1/3 is attained for every k by direct sums** of the 1-dimensional
   `K0=span(1,2,3)<=F7^3` (n=3), giving `k/n=1/3`; so minimal `n=3k`:
   k=1 n=3, k=2 n=6, k=3 n=9, k=4 n=12, k=5 n=15. All nonzero messages
   verified exactly (k=1..5, zero uncovered); polynomial values
   `P(0)=±1≠0 mod7` and `P(m)=0` for all `m≠0` verified.
3. **Weak-TRMI corollary for uniform-code u1 minimizers.** `theta=3.3176672074`,
   `u1=0.5549581321`, `ρ*=1−lnθ/ln7=0.3837013039 >1/3`. For a uniform-code
   minimizer at rate `ρ=k/n≤1/3`, using Phase-6 formulas
   `nΔ=(n−k)ln7−n lnθ`, `I_q=n(Λ ln u1+lnθ)` with `Λ≥0`:
   ```
   R = nΔ/I_q >= [(1−ρ)ln7−lnθ]/lnθ >= [(2/3)ln7−lnθ]/lnθ
     = 0.081726557091927... > 1/16 = 0.0625.
   ```
   (Exact expression evaluates to `0.08172655709`; the lead's `0.08196` was a
   small numerical slip. Still strictly >1/16.)
   Direct-sum block `K=span(1,2,3)` (n=3,k=1): `nΔ=0.2940346354`,
   `I_q=3.1477486157`, ratio `0.09341109195` (Phase-6 exact value), inferred
   `Λ=0.2547493>0`. Direct sums keep `k/n=1/3` and ratio `.093411`.
   Hence this uniform-code class **cannot refute weak TRMI(β) for any β≤1/16**
   and has no ratio→0 sequence. (TRMI(1/8) is already refuted at the n=3
   boundary point with ratio `.093411<1/8`, Phase 6; this does not contradict
   the β≤1/16 statement.)
4. **Code search data:** direct-sum witnesses above verified by enumeration; no
   rate>1/3 code exists by theorem. The earlier set-cover ILP attempt in this
   run hit a SciPy/HiGHS integrality/presolve infeasibility quirk (LP relaxation
   k=2 gave 3.42857) and is superseded by the exact algebraic proof + explicit
   direct-sum codes; no high-rate code was found.
5. **Remaining:** non-uniform `u1` faces and `s>u1` global-minimizer search were
   not completed in the wrap budget; they remain open. No finite-only `Theta(C7)`
   claim.

## Ledger

| id | item | status | evidence |
| :--- | :--- | :--- | :--- |
| T1 | hit-property rate ≤1/3 (Alon–Füredi) | **proved + verified polynomial** | `outputs/01_code_search.json`, `submission.md` §1 |
| T2 | direct-sum codes k=1..5, n=3k rate1/3 | **verified exact enumeration** | `01_code_search.json` |
| T3 | uniform-code u1 weak-TRMI lower bound R≥0.0817266>1/16 | **derived; numerics verified** | `01_code_search.json`, `submission.md` §2 |
| T4 | non-uniform u1 / s>u1 search | **not completed (wrap)** | open |

## Files

- `scripts/01_code_search.py` — verifies direct-sum codes k=1..5, polynomial
  values, rates, theta/u1/rho*, TRMI ratios and lower bound.
- `scripts/02_make_summary.py` — writes `outputs/summary.json`.
- `outputs/01_code_search.json`, `outputs/summary.json`.
- `README.md`, `submission.md`.

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w1_code_search/scripts
for s in 01_code_search.py 02_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```
Scripts run in <1 s. No `__pycache__`.
