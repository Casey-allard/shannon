# c7-e-w3 — Phase 11: REFUTATION of the binary Gibbs-coupling lower bound on global minimizers

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-100`) |
| Phase-11 target | prove `M_bin(p)=Σ p_x h_bin(p_x/m_n) − nΛ_n ln(1/s) ≥ c n` (`c>0`) or any weak entropy gap; test candidates; check `h_bin` vs `h_1` |
| **Status** | **`M_bin≥c n` for all global minimizers is FALSE as stated.** Uniform stationary global minimizers at `s=u1` have `M_bin<0` for every `n≥2` (n=2 `−.086832451`, n=3 `−.590250355`, n=4 `−1.039214211`, `c_p→−.3095`); the face vertex `H^{⊗m}` (direct sum of `m` hyperplane blocks, `n=3m`) is a global minimizer/vertex with `M_bin<0` for every `m≥2` (m=2, n=6: `−.2130775`). `h_1` fails even at H n=3. This does **not** refute the actual entropy gap `H−L_n≥c n` or TRMI: actual `H(Y|X)≫Σp h_bin(r_x)` at the same points. No proof of any weak gap; obstruction isolated. |
| Corridor | unchanged; no Θ(C7) claim. EOH out of scope. |

Independent confirmation: Pod E w2 also found the uniform refutation (n=2 `−.086832451`, n=3 `−.590250355`, n=4 `−1.039214211`, n=1 uniform positive `.382019891`, `p_1^4` n=4 `−.022906638`). Our `02_binary_bound_refutation.py` additionally shows the **face-vertex** family `H^{⊗m}`, m≥2, fails, so even a restricted "vertices only" version of the binary bound is false.

---

## 0. Exact counterexamples to the binary bound

### 0.1 Uniform stationary global minimizers at `s=u1`

At `u1`, every `p∈ker R_n∩Δ` is a global minimizer. Uniform `p_x=7^{-n}` lies in this face (`R_n1=0`, `W_{u1}^{⊗n}1=(7/θ)^n1=θ^{-n}7^n1`, so `m=θ^{-n}`). Then
```
r_x=p_x/m = θ^n/7^n = 1/(1+2u1)^n = w^{-n},  Λ_n=2u1/w,  w=1+2u1,
M_bin(u1,n)=h_bin(w^{-n}) − n(2u1/w)ln(1/u1).
```
Values (`01_gibbs_entropy_margins.py`, `02_binary_bound_refutation.py`):

| n | r | `Σp h_bin(r)` | `nΛ ln(1/u1)` | `M_bin` | `c=M/n` |
|---:|---:|---:|---:|---:|---:|
| 1 | .473952 | .691790 | .309770 | **+.382020** | +.382020 |
| 2 | .224631 | .532707 | .619540 | **−.086832** | −.043416 |
| 3 | .106464 | .339059 | .929309 | **−.590250** | −.196750 |
| 4 | .050459 | .199865 | 1.239079 | **−1.039214** | −.259804 |
| 5 | .023915 | — | — | **−1.435941** | −.287188 |
| 6 | .011335 | — | — | **−1.796570** | −.299428 |
| 8 | .002546 | — | — | **−2.460407** | −.307551 |

As `n→∞`, `h_bin(w^{-n})=O(nw^{-n})→0` while `nΛ ln(1/u1)` grows linearly, so `M_bin(u1,n)→−∞` with `c→−(2u1/w)ln(1/u1)=−.3095...<0`. Hence **no uniform `c>0` can hold on all global minimizers** for the binary bound, already at the u1 endpoint for every n≥2. (The true entropy gap is positive there: `H−L_n=n ln w`; e.g. n=3 `H−L=2.239944784>0`.)

### 0.2 Face-vertex family `H^{⊗m}` (even vertices fail)

`H` is a face vertex at n=3: its box-character matrix (125 rows `B^3`, 49 columns on H) has rank 49 (verified in `02_binary_bound_refutation.py`). Therefore `H^{⊗m}` (uniform on H^m⊂F7^{3m}) is a face vertex for every m (rank =49^m by tensor product), hence a global minimizer at u1 with n=3m, support `49^m`. Its `r_x` is constant `r_H^m` with `r_H=θ^3/49=.745251`; `Λ=Λ_H=.2547493210` (average of block Λ). Hence
```
M_bin(H^{⊗m},u1)=h_bin(r_H^m) − 3m Λ_H ln(1/u1),
```
Values:

| m | n | r | `h_bin(r)` | `3mΛ_H ln(1/u1)` | `M_bin` | `c=M/n` |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | .745251 | .567493 | .450037 | **+.117456** | +.039152 |
| 2 | 6 | .555399 | .686997 | .900074 | **−.213077** | −.035513 |
| 3 | 9 | .413911 | — | — | **−.671861** | −.074651 |
| 4 | 12 | .308468 | — | — | **−1.182279** | −.098523 |
| 5 | 15 | .229886 | — | — | **−1.711047** | −.114070 |

Again `h_bin(r_H^m)→0` while the target grows linearly in m, so `M_bin<0` for all m≥2 and `c→−∞`. Thus the binary bound fails **even on the face-vertex family**; it is not repairable by restricting to vertices. `H` (m=1) is the only positive member of this family.

### 0.3 `h_bin` vs `h_1` ambiguity

Using `h_1(t)=−t ln t` instead of binary entropy:
- H n=3: `h_1(.745251)=.219130 < target .450037`, `M_h1=−.230908` (fails; as in brief).
- p2 n=2 u1 also `H1−target=−.017538`; p3 −.090280; Hdef −.211563; S62 −.042060; S65 −.045614; p* −.018661; n4 products negative; only p1 n1 and some uniforms positive.
So `h_1` is strictly weaker and cannot be the intended bound. `h_bin` is the correct binary entropy, but its lower-bound inequality is still too lossy at spread-out global minima.

---

## 1. Margins at other candidates (`01_gibbs_entropy_margins.py` → `outputs/01_gibbs_entropy_margins.json`)

`M_bin` is positive at the sparse candidates (consistent with phase-10): H n3 `+.117456` (c `.039152`, the tightest known positive at n3), Hdef s=.6 `+.149966` (c `.049989`), S62 `+.247836`, S65 `+.243936`, p* `+.201101`, p3=p1⊗p2 `.197736`, p1 n1 `.242940`, p2 n2 `.263733`, n4 p2⊗p2 `.125409`, n4 p1⊗H `.033585` (c `.008396`), p1 s=.6 `.250278`. `H×H` n6 is negative `−.213078` (the first vertex failure). Refined s and other candidates are covered in the JSON. Since uniform/H×H fail, the minimum over all known global minimizers is negative and no positive admissible c exists for all known points.

The quadratic lower bound `h_bin(t)≥4ln2·t(1−t)` (verified numerically for all candidate r-values; `quad_ok=True` on every row) gives the explicit lower bound
`Σp h_bin(r_x) ≥ 4ln2 (q_x − Σ_x p_x r_x²) = 4ln2(q_x−Σp_x³/m²)`.
Its margins `M_quad=...−nΛln(1/s)` are also listed: positive at sparse candidates (H n3 `+.076345`, c `.025448`; n4 p1⊗H `+.009535`, c `.002384`; p* `+.163209`; S62 `+.212700`; S65 `+.210418`), but negative at uniform n≥2 and H×H (`−.215436`). Thus no positive c can be derived from this quadratic lower bound on all global minimizers either; any proof must use row entropy/spreading beyond binary marginal.

---

## 2. Why the binary bound loses: actual `H(Y|X)` vs `Σp h_bin(r_x)`

Exact identity: `H(Y|X)=nΔ_n+nΛ_n ln(1/s)=H−L_n+nΛ_n ln(1/s)`. Refining each row `K_x` to the full row distribution gives `H(K_x)≥h_bin(r_x)`, so `H(Y|X)≥Σp h_bin(r_x)`; the gap is the entropy of the off-diagonal part of each row. At uniform and large-support points this gap is huge:

| point | `H(Y|X)` | `Σp h_bin(r)` | loss `slack` | `nΔ` |
|---|---:|---:|---:|---:|
| H n3 u1 | .744072 | .567493 | .176579 | .294035 |
| uniform n2 u1 | 2.112835 | .532707 | **1.580128** | 1.493296 |
| uniform n3 u1 | 3.169253 | .339059 | **2.830194** | 2.239944 |
| H×H n6 u1 | 1.488143 | .686997 | **.801146** | .588069 |
| p* n3 .6 | .687011 | .399742 | .287269 | .488371 |
| S62 n3 .6 | .676854 | .505655 | .171199 | .419036 |

At uniform rows, `K_x` is spread over `3^n` compatible states, so `H(K_x)` is of order `n ln 3`, while the binary merge records only `h_bin(r_x)=O(n w^{-n})→0`. The binary bound discards the off-diagonal row entropy, which is precisely what makes `H−L_n` positive at the u1 face. Therefore:
- `M_bin≥c n` for all global minimizers is **false**; no `c>0` exists.
- The true target must be the actual row-entropy inequality
  `H(Y|X)=Σ_x p_x H(K_x) ≥ nΛ_n ln(1/s)+c n` (equivalently `H−L_n≥c n`, the original open entropy gap), or a sharper lower bound on `H(K_x)` that accounts for the number/weights of off-diagonal compatible neighbors—not the two-symbol merge.


### 2.1 Addendum: cap-aware row bound φ_s still fails for n≥4

The per-row atoms satisfy `K_xy=r_yW_xy≤s` for `x≠y` (since `W_xy≤s`), and the diagonal atom is `r_x`. For `s>1/2`, `1−r_x<2s`, so the minimum-entropy distribution with one atom `r` and all other atoms ≤s fills the off mass with at most two atoms: `φ_s(r)=h_bin(r)` if `r≥1−s`, else `−r ln r−s ln s−(1−r−s)ln(1−r−s)`. This is a proved stronger row bound `H(Y|X)≥Σp φ_s(r)≥Σp h_bin(r)`. Test (`03_phi_row_bound.py` → `outputs/03_phi_row_bound.json`):
- uniform u1: n1 `Ψ=+.38202`, n2 `+.376014`, **n3 `+.002639` (tiny)**, **n4 `−.394651`**, n5 `−.768574`, n6 `−1.118733`, n8 `−1.775378`; as `r→0`, `φ_s(r)→−slns−(1−s)ln(1−s)≈.687` bounded while target grows linearly n, so `Ψ→−∞`.
- H n3 `+.117456`; H at .6 `+.149966`; S62 `+.274159`; S65 `+.277468`; p* `+.267864`; n4 p1⊗H? (not needed; sparse pass).
- **H×H n6 `−.213078`**; H×H is a face vertex.
So even `Σp φ_s(r)≥nΛln(1/s)+c n` is **false** for all global minimizers (uniform n≥4; H×H n6), and no uniform `c>0` can follow from the per-row caps alone: a row can place its off mass in two atoms at cap s and remainder, giving only bounded entropy ~.7, while the target is linear in n. This matches the lead/w2 update. The full row entropy `H(Y|X)=nΔ+nΛln(1/s)` remains positive (uniform u1: `H(Y|X)=n ln w+nΛln(1/s)=n*1.05646`, e.g. n4 `4.2258`), and is not refuted; only the cap-based lower bounds are insufficient.

---

## 3. What survives / alternative routes / open

- **Refuted:** `Σp h_bin(p_x/m_n) ≥ nΛ_n ln(1/s)+c n` for all window global minimizers, all c>0; also false on the vertex family `H^{⊗m}` m≥2; `h_1` version fails already at H n3; quadratic lower bound `4ln2(q_x−Σp r²)` also negative at uniform/H×H.
- **Not refuted:** true entropy gap `H(p)−L_n≥c n` (positive at all known candidates; minimum known c `.0980115` at H/H×H), TRMI(weak), H2/norm floors, PZ second-moment condition. At uniform n3 `H−L=2.239944784>0`, far positive.
- **Possible sharper row-entropy route:** lower-bound `H(K_x)` by `h_bin(r_x)+(1−r_x) ln N_x` where `N_x` is effective compatible-neighbor count, or use support/KKT coverage to control off-diagonal entropy. No proof obtained; KKT/coverage alone is satisfied by the non-global Hdef at s=.6.
- **s>u1 / weak-TRMI:** unchanged. Uniform stationary at s>u1 is not global; Hdef at .6 passes binary/true floors but fails TRMI(1/8). Global minimality beyond KKT remains needed.
- **Least falsifiers for the true gap:** certified-global window minimizer with `H−L_n≤0` or `<c n`, or a global face point with `H<(2/3)nln7`; exact crystal global minimizer in window. No new counterexample to the true gap.

---

## 4. Artifacts and reproduction

Under `runs/phase11/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_gibbs_entropy_margins.py` → `outputs/01_gibbs_entropy_margins.json` | M_bin, c, h1 margins, Slack H(Y|X)−Hb, quadratic lower-bound margins for all candidates incl. uniform n1–4, H×H, n4 products; min margins |
| `scripts/02_binary_bound_refutation.py` → `outputs/02_binary_bound_refutation.json` | uniform u1 n=1..8 refutation; H^{⊗m} m=1..5 vertex refutation; box-character rank on H =49 (vertex check); exact formula constants |
| `scripts/03_phi_row_bound.py` → `outputs/03_phi_row_bound.json` | cap-aware row bound φ_s test on uniform n1–8, H, H×H, H_s.6, S62, S65, p*; shows uniform n≥4 and H×H negative |
| `README.md`, `submission.json` | this report and machine-readable submission |

Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`. Read-only inputs: phase-0 w1 `outputs/n2_minimizers.json`, `scripts/{entropy_lib}.py`, exact `c1_exact_check.py`. No pycache, no network, no writes outside this member directory. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Uniform stationary at u1 is global minimizer and `M_bin<0` for all n≥2 (`n2 −.0868325`, `n3 −.5902504`, `n4 −1.0392142`, c→−.3095); n1 positive +.382020 | exact/numeric refutation | `02_binary_bound_refutation.json`, `01_gibbs_entropy_margins.json` |
| `H^{⊗m}` (n=3m) face vertex is a global minimizer at u1 and `M_bin<0` for all m≥2 (m2 n6 −.2130775; c→−∞); H box-character rank=49 so H is vertex; tensor gives H^{⊗m} vertex | exact/numeric refutation | `02_binary_bound_refutation.json` |
| `h_1=−t ln t` version fails already at H n3 (`M_h1=−.230908`) and many others | numeric | `01_gibbs_entropy_margins.json` |
| Quadratic lower bound `h_bin≥4ln2 t(1−t)` gives M_quad positive at sparse candidates but negative at uniform/H×H; cannot prove uniform c>0 | numeric | `01_gibbs_entropy_margins.json` |
| Actual `H(Y|X)≫Σp h_bin(r)`: slack .1766 at H n3, 1.58/2.83 at uniform n2/n3, .801 at H×H; true entropy gap remains positive | exact identity + numeric | §2; `01_gibbs_entropy_margins.json` |
| True entropy gap `H−L_n≥c n`, TRMI(weak), H2/norm/PZ floors | **OPEN** (not refuted) | §3 |
| Cap-aware row bound φ_s: uniform u1 Ψ n1 .382020,n2 .376014,n3 .002639,n4 −.394651,…; H×H n6 −.213078; φ_s bounded, target linear => per-row caps insufficient | exact formula + numeric refutation | `03_phi_row_bound.json` |
| Full H(Y|X) lower bound / true entropy gap | **OPEN** (uniform positive H(Y|X)=n*1.05646 at u1) | §2.1; §3 |
| Any Θ(C7) corridor movement | none | — |
