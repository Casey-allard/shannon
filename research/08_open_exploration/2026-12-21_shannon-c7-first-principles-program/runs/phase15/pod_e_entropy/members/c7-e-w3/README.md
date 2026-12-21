# c7-e-w3 — Phase 15: support-size bound, Λ lower-bound attempts, and correction of the support step

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-115`) |
| Phase-15 target | uniform proof of `R_φ/R₂≥c n`, via support bound `H(Y|X)≥E[L(a)]`, `L(a)=ln C(n,a)+a ln2`, `Sgap=E L−μ ln(1/s)≥κμ`, or uniform lower bound `Λ_n≥Λ0>0` |
| **Status** | **Support-size step `H(Y|X)≥E[L(a)]` is INVALID as a general inequality** (Pod V correction; independently confirmed here). The support count gives only `H(Y|X,a)≤E[L(a)]` (entropy on a support of size `N` is at most `ln N`), not a lower bound. Hence `Sgap=E[L(a)]−μln(1/s)` is **not** a lower bound for `H−L_n`; it is only an empirical quantity. No proof of `Sgap≥c n`, `R_φ≥c n`, or uniform `Λ_n≥Λ0>0`; no counterexample to the true entropy gap/TRMI. Exact corrections and obstructions recorded below. |
| Corridor | unchanged; no Θ(C7) claim. EOH out of scope. |

---

## 0. Immediate correction: the support-size step is false

Claimed: conditional on `X,a`, `Y` lies in a set of size `N_{n,a}=C(n,a)2^a`, hence `H(Y|X)≥H(Y|X,a)≥E ln N_{n,a}`.
The second inequality has the **wrong direction**: for a distribution supported on a set of size `N`, `H≤ln N`. The valid consequences are `H(Y|X)≥H(Y|X,a)` (conditioning decreases entropy) and `H(Y|X,a)≤E L(a)`; neither yields `H(Y|X)≥E L(a)`.

- Pod V's counterexample (reported by lead): `X` constant, `a` uniform on `{0,1,2}`, `Y` deterministic given `a`; then `H(Y|X)=0` while `E L>0`. (This is not a q from a global minimizer, but it disproves the asserted general entropy-of-support implication.)
- Independent counterexample found here from a random **nonstationary** `p` on `V_2` at `s=u1`: `H(Y|X)=.4265532653 < E[L]=.4339398422` (difference `−.00738658`), with `m=.3509815053`, `a`-distribution `w=(.686978571,.312412387,.0006090419659)`; `p` has 20 nonzero entries (largest at indices 18 `.35316953`, 11 `.27875074`, 16 `.16092068`, 2 `.08435532`, 36 `.06613570`). This is a nonstationary p, so it does not by itself refute the inequality on the KKT/global/face subclass.
- On 60 random `n=2` face LP vertices and 1000 random face points the inequality `H(Y|X)≥E L` happened to hold (face min difference `.31538` for vertices; random face diff positive), and it holds on all known global/KKT candidates. But without a proof for the constrained class it is **empirical only** and cannot be used as a reduction.

**Consequence:** `Sgap:=E[L(a)]−μln(1/s)` is not a lower bound for `H(p)−L_n`. Even if one proved `Sgap≥c n`, it would not prove the entropy gap. Record `Sgap` only as a diagnostic; do not claim it as a valid reduction.

---

## 1. Diagnostic values of `E[L(a)]`, `Sgap`, and `Sgap≥κμ`

These are exact functions of the `a`-distribution under `q`, not lower bounds for `H`. `μ=E_q[a]=nΛ_n`, `κ(s)=ln2−ln(1/s)`; on the window `κ(s)≥κ(u1)=ln2−ln(1/u1)=.10428457480>0`. Since `L(a)=ln C(n,a)+a ln2≥a ln2`, algebra gives
`E[L(a)]−μln(1/s) ≥ μ(ln2−ln(1/s)) ≥ κ(u1)μ`,
with equality in the first step iff `a∈{0,n}` a.s. (`C(n,a)=1`) and in `κ(s)=κ(u1)` iff `s=u1`.

| point | n,s | E[L] | target `nΛln(1/s)` | diagnostic `Sgap` | `κμ` | `μ= nΛ` |
|---|---:|---:|---:|---:|---:|---:|
| p1 n1 u1 |1,u1|.162275|.137860|**+.024414**|.024414|.234113|
| p2 n2 u1 |2,u1|.422346|.228519|+.193827|.040470|.388068|
| H n3 u1 |3,u1|.529736|.450037|+.079699|.079699|.764248|
| H n3 s=.6 |3,.6|.627318|.462311|+.165006|.165006|.905028|
| H×H n6 u1 |6,u1|1.059472|.900074|+.159398 =2·.079699|.159398|1.528497|
| S62 n3 s=.6 |3,.6|.601430|.257819|+.343612|.092019|.504709|
| S65 n3 s=.6 |3,.6|.627212|.268488|+.358724|.095827|.525595|
| p* n3 s=.6 |3,.6|.581868|.198640|+.383228|.070898|.388861|
| uniform n1 u1 |1,u1|.364669|.309770|+.054899|.054899|.526048|

The minimum diagnostic `Sgap` among known points is `+.024414` at p1 n1; per n, p1 `Sgap/n=.024414` is smaller than H `Sgap/n=.026566`. p1, H, uniform n1 have `a∈{0,n}` and saturate `Sgap=κ(u1)μ`; H×(direct sums) also. Equality is not a lower bound for H.

---

## 2. `Λ_n≥Λ0>0` — no proof; known values and obstructions

Known `Λ_n=E[a]/n`: p1 n1 `.234113`; p2 n2 `.194034`; S20 n2 `.194034`; H n3 `.254749`; H×H n6 `.254749`; H at s=.6 `.301676`; p* n3 s=.6 **`.129620` (minimum known)**; S62 `.168236`; S65 `.175198`; uniform u1 `.526048`. All positive on window candidates.

**What would suffice (if a genuine entropy-to-`a` lower bound existed):** a uniform `Λ_n≥Λ0>0` would give diagnostic `Sgap≥κ(u1)Λ0 n`; with the observed minimum `Λ0≈.12962`, this is `c≈.01352`. But because the support step is invalid, even this only bounds the diagnostic `Sgap`, not `H(Y|X)`; additionally one would need a valid `H(Y|X)≥E L` or another entropy lower bound.

**Obstructions / failed attempts.**
- **Codes/crystals:** at `s=1` (and n=2 crystals `s=.70-.95`, outside the window) uniform code distributions have `a=0` under `q`, so `Λ=0`, `μ=0`, `E L=Sgap=0`; TRMI fails there. Thus any uniform `Λ0>0` must use the window and global optimality; KKT/coverage alone gives no lower bound on `Λ`.
- **KKT/support:** coverage/atom cap gives `p_x≤m`, support lower bounds, but no bound on how many coordinates are adjacent on average; Hdef (non-global KKT at .6) has Λ=.3017, but this does not prove a lower bound for all global minimizers.
- **q_x/PZ:** `η=1−q_x=Pr[a≥1]≤μ`. Even PZ `q_x≤m^{1/16}` (unproved) would give only `η≥1−m^{1/16}` of constant order, hence `μ≥const` (i.e. `Λ≥const/n`), **not** `μ≥c n`. So PZ alone cannot give the linear-in-n `μ` needed for `Sgap≥c n`.
- **Reverse envelope:** `μ=s m_n'(s)/m_n(s)`; numerically `log m_n` is concave in `log s` (Phase 10), but this is not proved, and the second-derivative formula is false. At `s=.6`, comparing `m_p(u1)≥θ^{-n}` with `m_p(s)` gives only an **upper** bound on `μ` (via `r=u1/s`, `1−r^a≥a(1−r)`), not a lower bound. A valid concavity theorem plus an endpoint lower bound on the derivative could in principle give `Λ0`, but neither is proved.
- **Interior-`a` extras:** `Sgap=Σ_a w_a[ln C(n,a)+aκ(s)]`. For a tail `a∈{0,1}`, `ln C(n,1)=ln n`, so extras contribute only `w_1 ln n`; to reach `c n` requires `w_1≥c n/ln n`. For equality points `a∈{0,n}` (p1, H, direct sums) there are **no** interior extras at all: `Sgap=κμ`. Thus interior-`a` extras do not eliminate the need for a quantitative lower bound on average adjacency; they help only if one can prove enough mass on `a≈Θ(n)`.
- **Reverse-envelope cancellation / H floor:** no valid derivation of `Λ0` from H floor or `m_n(s)≤m_1(s)^n`; `θ^{-n}/m_n(s)` can decay exponentially (`(θ m_1(s))^{-n}`) so the u1 comparison does not force `μ`.

**Exact missing lemma:** either
1. prove a uniform lower bound `Λ_n≥Λ0>0` for all window global minimizers (equivalently `μ_n≥Λ0 n`), together with a valid entropy-to-`a` lower bound such as `H(Y|X)≥E[L(a)]` on the KKT/global class; or
2. prove `H(Y|X)≥E[L(a)]` (or a suitable weaker lower bound with interior-`a` extras) directly from stationarity/global minimality; or
3. prove `R_φ≥c n` / `R₂≥c n` by a genuinely global cross-coordinate argument (Phase 14 obstruction: deterministic adjacent conditionals).
No proof of any of these; no counterexample to the true entropy gap from a global minimizer.

---

## 3. What remains true / status

- **Invalid:** support-size implication `H(Y|X)≥E[L(a)]`; hence diagnostic `Sgap` is not a lower bound for `H−L_n`.
- **Valid algebra (diagnostic only):** `Sgap=Σw_a[ln C(n,a)+aκ(s)]≥κ(s)μ≥κ(u1)μ`, equality cases as above.
- **No proof:** uniform `Λ_n≥Λ0>0`; `Sgap≥c n`; `R_φ/R₂≥c n`; true entropy gap `H−L_n≥c n`; weak TRMI.
- **No counterexample:** no global minimizer with `H−L_n≤0`, no `R_φ≤0` or `R₂≤0` found in Phases 13–14. Outside-window crystals have `Λ=0` and fail TRMI, showing the window is essential.
- **Best constants (diagnostic only):** min known `Sgap/n=.024414` at p1 n1; min known `Λ=.129620` at p* n3 s=.6; if a valid `Λ0=.12962` existed and the support step were valid, it would yield only `c≈.01352`. Neither is proved; the support step is false.
- No unconditional Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

No new long runs were made for this wrap-up. This README and `submission.json` record the correction and the values from the Phase-15 support-bound calculations; read-only inputs are Phases 10/14 `a`-distributions and the Pod V counterexample reported by the lead. A reproducible script for the `Sgap` table was not re-run in this wrap-up; the numbers above are those computed in-session (exact for p1/p2/H/H×H and diagnostic `Sgap` from rational/float a-distributions; all logs natural). Pinned interpreter used throughout prior phases: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No pycache, no network, no writes outside this member dir.
