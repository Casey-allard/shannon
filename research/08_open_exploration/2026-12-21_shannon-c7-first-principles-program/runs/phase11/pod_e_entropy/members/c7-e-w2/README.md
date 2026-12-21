# c7-e-w2 — Phase 11: Gibbs-coupling entropy bound `M(p)=Σp h_bin(p_x/m)−nΛln(1/s)` — REFUTED at uniform / p1⁴

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-100`) |
| Target | compute `M(p)=Σ p_x h_bin(p_x/m_n)−nΛ_n ln(1/s)` and `c_p=M/n` for face vertices/known points/products; look for `M≤0` or minimal `M/n`; compare `h_1` |
| Status | **REFUTATION of the stated sufficient inequality** — `M_bin<0` at uniform distributions (`n≥2`) and at the product `p1⁴`; no `c>0` (indeed not `c=0`) can hold for all window global minimizers. The true entropy gap `H−L>0` is NOT refuted; only the Gibbs-coupling lower-bound target is too weak. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no finite-only Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_gibbs_entropy.py`, `scripts/02_uniform_refutation.py`, `outputs/01_gibbs_entropy.json`, `outputs/02_uniform_refutation.json` |

---

## 0. Headline refutation

Every uniform distribution `p_n=7^{-n}1` is a **global minimizer at `s=u1`**:
`W_{u1}^{⊗n}p_n=theta^{-n}1`, `m=theta^{-n}`, `r_x=p_x/m=theta^n/7^n`,
`Λ_n=2u1/(1+2u1)=0.5260475418`. Exact evaluation (natural logs):

| n | r | h_bin(r) | `M_bin=h_bin(r)−nΛln(1/u1)` | `c_p=M/n` |
| ---: | ---: | ---: | ---: | ---: |
| 1 | .47395246 | .69178962 | +.382019891 | +.382019891 |
| 2 | .22463093 | .53270700 | **−.086832451** | **−.043416226** |
| 3 | .10646438 | .33905882 | **−.590250355** | **−.196750118** |
| 4 | .05045906 | .19986469 | **−1.039214211** | **−.259803553** |
| 5 | .02391519 | .11290811 | **−1.435940525** | **−.287188105** |
| 6 | .01133466 | .06204823 | **−1.796570127** | **−.299428355** |
| 7 | .00537209 | .03343508 | **−2.134953004** | **−.304993286** |
| 8 | .00254612 | .01775130 | **−2.460406511** | **−.307550814** |

For `n≥2`, `M_bin<0`; as `n→∞`, `c_p=M/n→−Λln(1/u1)=−0.3095…`.
Thus the proposed target
```
Σ_x p_x h_bin(p_x/m_n) >= nΛ_n ln(1/s) + c n     for all global minimizers
```
is **FALSE for every `c>0`** (already false at `c=0`) on the closed window,
because it fails at the uniform global minimizers at `s=u1` for all `n≥2`.
The product `p1⁴` (n=4, four min-H n=1 face vertices) also gives
`M_bin=−0.022906638`, `c_p=−0.005726659`, an additional negative point.

**What is not refuted:** the true entropy gap `H(p)−L_n=H(Y|X)−nΛln(1/s)`
remains positive at uniform (`H−L=2.23994478` at n=3) and at all tested points;
only the refined coupling lower bound `Σp h_bin(r_x)` loses too much at
high-entropy/large-support points. A proof cannot use `M_bin≥c n`; it needs
the full `H(Y|X)`, or a restricted (low-entropy/vertex) statement.

---

## 1. `M_bin` on tested face points (positive except uniform n≥2 / p1⁴)

| point | n | `M_bin` | `c_p=M/n` | `H−L` | comment |
| :--- | ---: | ---: | ---: | ---: | :--- |
| u1 hyperplane `p_H` | 3 | **+.117455862** | +.039151954 | +.294034635 | tightest positive tested |
| Hdef at s=.6 (non-global KKT) | 3 | +.149966215 | +.049988738 | — | binary h |
| p2 nonlinear vertex | 2 | +.263733029 | +.131866515 | — | |
| n1 vertices min | 1 | +.242940381 | +.242940381 | — | all 7 vertices |
| n2 60 LP vertices min | 2 | +.148445487 | +.074222744 | — | |
| n3 hyperplane cosets+uniform+30 LP | 3 | **−.590250355** | −.196750118 | — | min from uniform |
| p1² | 2 | +.248325399 | +.124162699 | — | |
| p1³ | 3 | +.139996866 | +.046665622 | — | |
| p1⁴ | 4 | **−.022906638** | −.005726659 | — | negative |
| p1⊗p2 | 3 | +.197735499 | +.065911833 | — | |
| p2² | 4 | +.125408673 | +.031352168 | — | |

Tightest **positive** `M_bin` among tested non-uniform points: n=3 hyperplane
`M=+.117455862`, `c≤.039151954`; but the uniform negative values show no
uniform positive `c` is possible. `n3` summary minimum is the uniform point
`M=−.590250355`.

### `h_1(t)=−t ln t` ambiguity
With `h_1` instead of binary entropy the inequality fails at the n=3
hyperplane: `M_h1=−.230907535` (`Hdef M_h1` also negative; p1² `−.0234615`,
p1³ `−.123778`, p1⁴ `−.2555`, p1×p2 `−.09028`, p2² `−.16363`). Binary `h_bin`
is the main target and is used for the refutation above; h1 is documented only
to remove ambiguity.

---

## 2. Coverage / methods

- `scripts/01_gibbs_entropy.py`:
  - n=1: all 7 face vertices (min-H vertex etc.);
  - n=2: known p2 (support21) + 60 random LP vertices;
  - n=3: 56 hyperplane cosets + uniform + 30 random LP vertices;
  - Hdef at `s=.6` (exact KKT support49, non-global);
  - products `p1²,p1³,p1⁴,p1⊗p2,p2²` built explicitly.
  - `Λ` from `E_q[a]` computed via exact KKT/W operators; `m` from
    `p^T W p`; `M_bin` and `M_h1` with natural logs.
- `scripts/02_uniform_refutation.py`: exact uniform-family formula
  `r=theta^n/7^n`, `M_bin=h_bin(r)−nΛln(1/u1)` for n=1..8, showing n≥2 negative.
- Not recomputed here: full S62/S65/p* distributions (not stored in this
  member directory); the refutation at uniform and p1⁴ already settles the
  target for all `c>0`. No exhaustive face optimization beyond LP vertices.
- No finite-only Theta claim; EOH out of scope; corridor unchanged.

---

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase11/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_gibbs_entropy.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_uniform_refutation.py
```

| file | content |
| :--- | :--- |
| `scripts/01_gibbs_entropy.py` → `outputs/01_gibbs_entropy.json` | M_bin/M_h1 for vertices, known p2, LP samples, Hdef, products |
| `scripts/02_uniform_refutation.py` → `outputs/02_uniform_refutation.json` | uniform global minimizers n=1..8, negative M_bin for n≥2 |

CPU only; no installs/network/git; writes only this member directory; no
pycache.

## 4. Handoff to `c7-pod-e`

- **REFUTATION:** `M_bin(p)=Σp h_bin(p_x/m)−nΛln(1/s)` is negative at the
  uniform global minimizers for all `n≥2` (n=2 `−.086832451`, n=3
  `−.590250355`, n=4 `−1.039214211`, …; `c_p→−.3095`), and at `p1⁴`
  (`−.022906638`). Hence the claimed sufficient inequality
  `M_bin≥c n` for all global minimizers is false for every `c>0` (and c=0)
  on the closed window; uniform and p1⁴ are exact rational global minimizers
  at `s=u1`.
- **Not refuted:** true entropy gap `H−L` remains positive (`H−L=2.23994478`
  at uniform n=3); the coupling lower bound `Σp h_bin(r_x)` is simply too weak
  at high-entropy/large-support points. Target must be dropped or restricted.
- **Tightest positive tested:** hyperplane `M=+.117455862`, `c=.039151954`;
  Hdef `M=+.149966215`; p2 `M=+.263733029`; h1 version fails at hyperplane
  (`M_h1=−.230907535`).
- No new global counterexample to TRMI/entropy floors; no finite-only Theta
  claim; EOH out of scope; corridor unchanged.
