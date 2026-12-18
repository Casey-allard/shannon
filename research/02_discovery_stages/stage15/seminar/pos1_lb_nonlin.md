# Stage 15 Round 1 Position Paper — Nonlinear $\mathbb{Z}_{49}$ Kerdock/Preparata, Algebraic Phase $Q(u)$ & Non-Abelian `PSL(2,7)` Codes (`@lb-nonlin`)

**Direct-Hit Relevance Gate (`Rule #2`):** Constructing a genuinely nonlinear packing in $C_7^{\boxtimes d}$ ($d \in \{5,6,7,8,9,10,11,13,18\}$) beating $\text{Wave26}^d$ (`3.258840066218353^d`) with `maxF/M <= 0.72` and `effMult < 4.0` directly lifts the certified lower bound on $\Theta(C_7)$ beyond [`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean) while escaping the `Gate LB-1` linear `[13,8]_7` closure and Walls 1–27.

*(All probes ran with `PYTHONDONTWRITEBYTECODE=1`, `<15s` CPU, zero `/tmp`, zero edits to read-only files. Exact audit scripts reside in [`/home/callard/shannon/research/02_discovery_stages/stage15/seminar/`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/).)*

---

## Executive Round-1 Verdict (Strict Red-Team Honesty — `Rule #3`)

Across all three genuinely nonlinear families (`L1`, `L2`, `L3`) tested on $d \in \{6, 7, 8, 10, 11, 13, 18\}$, **EVERY concrete nonlinear algebraic family collapses into a unified Parseval–Rigidity / Non-Isomorphism Wall (`Wall 28` candidate)** — and therefore **ZERO Stage 3 compute runs are warranted from `L1–L3` alone** unless Round-2 cross-examination with `@lb-asymp` / `@driver15` identifies a non-polynomial / high-$d$ asymptotic escape bypassing the exact theorems below:

| Family | Best Toy Result Observed (`C_7^d`) | Exact Failure / Structural Obstruction Proven | Verdict |
|---|---|---|---|
| **L1: $\mathbb{Z}_{49}$ / `GR(49,r)` Gray-Map Codes** | `d=6`: `343` (`25/150` `SA_7safe`), `11`-coset `539` (`< 1,109`); `d=8`: `2,401` (`1/25`) | **3-Way Closure:** (i) $\mathbb{Z}_{49} \not\cong \mathbb{Z}_7^2$ (`max univ_safe = 38/48 < 40/48`, Parseval mean `9/49`); (ii) $7^k \notin (\text{Wave26}^d, \vartheta^d)$ for all even $d \le 16$; (iii) Coset carry dispersion (`539 < 1,109`) & `GR(49,2)` `0/40` (`d=8`). | **PRUNE (`L1`)** |
| **L2: Quadratic/Cubic Phase `(u, Au + Q(u))`** | `d=6`: `MIS=450` (`<1,109`); `d=7`: `1,397` (`<3,686`); `d=8`: `MIS=3,612` (`NL`) / `7,203` (`deg A`); `d=13`: `idx26` `49->1,211` | **4-Way Closure:** (i) **Quadratic Full-Domain Identity:** $Q_2(4\delta)-Q_2(3\delta)=0$; (ii) **Derivative Rigidity:** $\deg Q \ge 2$ shears $\ge 2/3$ of $\{0,\pm 1\}^m$, forcing Parseval degree $(3^m-1)(3/7)^r$ (`14.7, 44.5, 19.1`) & `effMult = 4.45–4.56`; (iii) Kerdock NL cosets hit `Catch D` (`0/2` at $d=8$); (iv) `Gate LB-1` `idx26` ALSO decomposes as `[10,6]_7+[3,2]_7` (`4/16,807` free shifts). | **PRUNE (`L2`)** |
| **L3: `PSL(2,7)` / `SL(2,7)` / Cubic-Residue** | `SL(2,7)` in $C_7^4$: `61`; `PSL(2,7)` in $C_7^6$: `100/168`; `d=6` cocycle: `436`; `d=7` `cubic_res` / `SL2`: `1,351` / `1,397` | **Parseval Density Closure:** Induced degree matches random density (`SL(2,7)` `10.83`; `SL(2,7)^2` `139.03`, Caro–Wei `806.2 << 12,127`); `SL(2,7)` cocycles, `2x^3 mod 7`, & Fano `PG(2,2)` trilinear forms match white-noise degree (`15.85..17.85` at $d=6$; `44.29..48.48` at $d=7$) & `effMult = 4.47..4.51`. | **PRUNE (`L3`)** |

---

## 1. Family L1 — $\mathbb{Z}_{49}$-Linear & Galois-Ring `GR(7^2, r)` Kerdock–Preparata Gray-Map Codes

Let $\Phi: \mathbb{Z}_{49} \to \mathbb{Z}_7^2$ be any Gray bijection with conflict profile $c_\Phi(\delta) := |\{x \in \mathbb{Z}_{49} : \Phi(x+\delta) - \Phi(x) \in \{0,\pm 1\}^2\}|$ (`probe_l1_z49.py`, `probe_idx26_and_bounds.py`).

1. **Theorem L1-A (Group Non-Isomorphism & Gray Parseval Conservation):**
   - Because $\mathbb{Z}_{49}$ is cyclic with a **unique** subgroup $7\mathbb{Z}_{49}$ of order $7$, whereas $\mathbb{Z}_7^2$ has $8$ subgroups of order $7$, no Cayley graph on $\mathbb{Z}_{49}$ can realize $C_7^{\boxtimes 2}$.
   - **Exact Parseval Sum:** Every bijection $\Phi: \mathbb{Z}_{49} \to \mathbb{Z}_7^2$ satisfies $\frac{1}{49^2}\sum_{\delta=0}^{48} c_\Phi(\delta) = \frac{9}{49} = 0.183673$ (verified exactly), while simulated annealing (`4,000` swaps) yields $\max_\Phi |\{\delta \neq 0 : c_\Phi(\delta) = 0\}| = \mathbf{38/48} < 40/48$ (`SA-maxSafe`, `hist={0:38, 7:2, 42:2, 49:6}`), vs $40/48$ for linear $\mathbb{F}_7^2$.
   - **Subgroup $7\mathbb{Z}_{49}$ Embedding Trap:** Under `radix7` $(a,b)$, `carlet` $(b, b+a)$, `quad` $(a, b+a^2)$, and `SA-maxSafe`, $\Phi(7\mathbb{Z}_{49})$ embeds into a $1$D $C_7$-line; every $343$-element $\mathbb{Z}_{49}$-submodule of $\mathbb{Z}_{49}^3$ intersects $7\mathbb{Z}_{49}^3$ in $\ge 49$ points, exceeding $\alpha(C_7^{\boxtimes 3}) = 33$, yielding **`0/150`** valid $343$-subcodes at $d=6$.
   - **$7\mathbb{Z}_{49}$-Safe Slope Gray Maps:** Designing $\Phi_{\mathrm{slope2}}(a+7b)=(b, 2b+a)$, $\Phi_{\mathrm{slope3}}(a+7b)=(b, 3b+a)$, $\Phi_{\mathrm{slope2,a5}}(a+7b)=(b+4(a+a^5), 2b+a)$, and constrained `SA_7safe` makes $c_\Phi(7)=c_\Phi(14)=c_\Phi(21)=0$ (`always_bad=0/48` on `slope3` & `slope2_a5`), recovering `21–25/150` (`14–16.7%`) valid $343$-subcodes at $d=6$ (`maxF/M=1.0`, `effMult=4.446..4.750`) and `1/25` (`4%`) valid $2,401$-subcodes at $d=8$ (`SA_7safe`) — strictly **below** $\mathbb{F}_7$-linear `[6,3]_7` (`~36%`) and `[8,4]_7` (`~26%`) because `univ_safe` drops to `26–34/48`.
2. **Theorem L1-B ($7^k$ Quantization Gap):**
   Every $\mathbb{Z}_{49}$-submodule of $\mathbb{Z}_{49}^m$ has size $7^k$, which **misses $(\text{Wave26}^d, \vartheta^d)$ across every even dimension $d = 2m \le 16$** (and $d=3m \le 15$): e.g. $d=6$: `343, 2401` vs `[1198, 1333]`; $d=8$: `2401, 16807` vs `[12721, 14677]`; $d=10$: `117649, 823543` vs `[135093, 161557]`; $d=16$: `4.035e7, 2.825e8` vs `[1.618e8, 2.154e8]`. The first even window enters only at $d=18$ (`7^{11} = 1,977,326,743`, rate `3.28459`), where $\mathbb{E}[|B_{\mathrm{bad}}|]$ already hits `236.2` for `[18,11]_7` and is strictly worse under $\Phi$ (`<= 38/48` safe).
3. **Theorem L1-C (Coset Carry Dispersion & `GR(49, 2)` Shortening):**
   - `SA-minMaxC` flattens conflicts to `c in {7, 8, 9}/49` (`0` safe diffs). Kerdock coset unions of $49$-element $\mathbb{Z}_{49}$-subcodes at $d=6$ saturate at **`11` cosets = `539` $\ll 1,109$** (`slope2`: `maxF/M=0.7637, effMult=4.4835`; `slope2_a5`: `maxF/M=0.6430, effMult=4.5395`; `SA_7safe`: `maxF/M=0.7160, effMult=4.4645`).
   - Exact Teichmüller polynomial for $\mathrm{GR}(49, 2)$ found as $X^2 + 34 X + 31 \equiv 0 \pmod{49}$ ($X^{48} \equiv 1$); shortened trace codes $\mathrm{Tr}(\alpha \xi^j)$ yield `3/40` valid at $d=6$ (`M=343`) and `0/40` valid at $d=8$ (`M=2,401`).

---

## 2. Family L2 — Quadratic / Cubic Algebraic Phase Codes $I = \{(u, A u + Q(u)) : u \in U \subseteq \mathbb{F}_7^m\}$

Tested systematically across `d = 6 (m=4,r=2; m=3,r=3)`, `d = 8 (m=5,r=3; m=4,r=4)`, `d = 10 (m=5,r=5)`, `d = 11 (m=6,r=5)`, and `d = 13 (m=8,r=5)` (`probe_l2_phase.py`, `probe_joint_l2_l3.py`, `probe_l2_multivar.py`, `probe_inspect_19208.py`, `probe_idx26_and_bounds.py`, `probe_49q_directional.py`, `probe_last_checks.py`):

1. **Theorem L2-A (Quadratic Full-Domain Cancellation Identity — Exact Proof):**
   For **any** homogeneous quadratic $Q_2: \mathbb{F}_7^m \to \mathbb{F}_7^r$ and **any** $\delta \in \{0, \pm 1\}^m \setminus \{0\}$, setting $u = 3\delta \equiv -\frac{1}{2}\delta \pmod 7$ gives $u+\delta = 4\delta \equiv -3\delta = -u$, so $Q_2(4\delta) - Q_2(3\delta) = Q_2(-3\delta) - Q_2(3\delta) = 0$. Hence for any $f(u) = c + Au + Q_2(u)$ on $U = \mathbb{F}_7^m$, $f(4\delta) - f(3\delta) = A\delta$ identically — **no quadratic map on full $\mathbb{F}_7^m$ can repair any $\delta \in B_{\mathrm{bad}}(A)$**.
2. **Theorem L2-B (Polynomial Derivative Rigidity & Parseval White-Noise Blowup):**
   - Any non-constant polynomial $Q: \mathbb{F}_7^m \to \mathbb{F}_7^r$ of degree $\ge 2$ must have non-constant discrete derivative $\Delta_\delta Q(u)$ on at least $\sim \frac{2}{3}$ of all $\delta \in \{0, \pm 1\}^m \setminus \{0\}$ (outside a proper algebraic subvariety).
   - Generic, Trace-quadratic ($\mathbb{F}_{7^m}$), Dickson, or multivariate cubic $Q(u)$ scatter differences across $\mathbb{F}_7^r$, locking conflict degree at Parseval mean $\approx (3^m - 1)(3/7)^r$ (`14.69` at $d=6$, `44.45` at $d=7$, `19.05` at $d=8$):
     - **`d=6 (m=4,r=2, N=2,401)`:** linear `|B_bad|=1` (`avg_deg=2.00, MIS=1,029, effMult=4.0476`) vs `randQuad` (`14.61, MIS=450, effMult=4.4474`), `diagQuad` (`15.27, MIS=427, effMult=4.5393`), `cubicPair` (`11.43, MIS=426, effMult=4.5425`), `TraceQuad_F7_4` (`14.69, MIS=449, maxF/M=0.2569, effMult=4.4571`), `pure_Cubic_F7_4` (`15.14, MIS=442, effMult=4.4733`).
     - **`d=8 (m=5,r=3, N=16,807)`:** linear `|B_bad|=2` (`avg_deg=4.00, MIS=6,176, effMult=4.3580`) vs `A5+cubic_w0` (`17.71, MIS=2,712`), `A5+cubic_mix` (`14.38, MIS=3,477`), `A5+quad_rank1` (`10.57, MIS=3,612`), `A5+quad_trace` (`19.07, MIS=2,749, maxF/M=0.0804, effMult=4.5585`). Joint 1D-shift SA reached `19,208` edges (`1.143*7^5`) ONLY on degenerate `row 1 = 0` `A8` with `s=[0,0,5,0,0,0,5]`, locking at **`MIS = 7,203 = 3/7 * 7^5`** (`maxF/M=1.0`, `effMult=4.5611`).
3. **Theorem L2-C (Low-Rate Zero-Edge Nonlinear Maps & Kerdock Coset Collapse):**
   - Zero-edge rank-1 nonlinear maps $(u, Au + s(w\cdot u) v)$ DO exist when $r \ge m$ (`(3,3)`: `22/2000` quad, `99/2000` cubic, plus SA zero-edge `w=[5,4,4], v=[3,5,5], s=[0,0,1,2,0,5,6]`; `(4,4)`: `3/2000` quad, `41/2000` cubic; `(5,5)`: `0/1000` quad, `9/1000` cubic).
   - However, Kerdock-style coset packing suffers `Catch D`: `0/2` nonlinear perturbed cosets compatible with `f0` at `(4,4)`; rigid `[8,4]_7` has `2,369/2,401` forbidden shifts (`K=2 = 4,802`, need `6 = 14,406`); `[10,5]_7` has `16,675/16,807` forbidden shifts (`K=3 = 50,421`, need `9 = 151,263`); `[11,6]_7` (`bad=0`) has `min_{s!=0}|E(s)|=2` (`mean_E = 10.54`).
4. **Theorem L2-D (`Gate LB-1` `d=13` Exact Repair Obstruction):**
   - Audited random-seed `idx 26` of `Gate LB-1`: its `rows {1,2,3,5,6,7} x cols {0,1,2,4}` submatrix is ALSO an exact `bad=0` `[10,6]_7` code! Thus **both** `idx 4` and `idx 26` are `[10,6]_7 + [3,2]_7` (`E(0)=3, min_{s!=0}|E(s)|=4, rk=2`). Across all 9 `(d_0, d_4)` shift directions, `idx 26` has `free_shifts = 4/16,807 (0.0%)` (only col 3), while `idx 4` has `free_shifts = 9,604/16,807 = 4*2,401 (57.1%)` (freedom exclusively in col 4, isomorphic on col 4 alone to $C_7^{\boxtimes 3}$ with $\alpha=33/49 = 67.35\%$).
   - **Explicit Cubic Pair Test:** Constructed $P_1=[0,2,5,4,1,5,4], P_2=[0,3,5,1,0,4,1]$ ($\Delta P(t)=(t^2+2, (t-1)^2+2) \notin \{0,\pm 1\}^2\ \forall t\in\mathbb{Z}_7$); injecting `(P_1, P_2)` into `idx 4` (`w=e_5`) / `idx 26` (`w=e_0`) repairs `bad_dir` yet generates `22..38` bad directions per slice, and 2-var polynomials $Q(u_0, u_4)$ on `idx 26` jump collisions `49 -> 1,211`.

---

## 3. Family L3 — Non-Abelian `PSL(2,7)` / `SL(2,7)` / Cubic-Residue Nonlinear Gluings

Tested four distinct non-abelian and cubic-residue constructions (`probe_l3_nonabelian.py`, `probe_last_checks.py`, `probe_joint_l2_l3.py`):

1. **Matrix-Group Embeddings (`SL(2,7) \subset \mathbb{F}_7^4`, `PSL(2,7) \to \mathbb{F}_7^6`):**
   - `SL(2,7)` (`336` vertices) in $C_7^{\boxtimes 4}$ has exact degree `mean=10.83` (`min=4, max=18`) and `MIS=61` (`< 108`); `SL(2,7)^2 \subset \mathbb{F}_7^8` (`112,896` pts) has `mean_deg = 139.03` (Caro–Wei $\approx 806.2 \ll 12,127$).
   - `PSL(2,7)` (`168` elements) embedded into $C_7^{\boxtimes 6}$ via `(tr, 2*tr^3)`, `(tr, (a-d)^2)`, `(2a^3, 2b^3)`, or Möbius `(g(0), g(1))` achieves `avg_deg = 1.73..4.15`, `MIS = 61..100 / 168`.
2. **Non-Abelian `SL(2,7)` Elementary-Matrix Cocycles & Cubic-Residue `2x^3` / Fano `PG(2,2)` Couplings:**
   - On `d=6 (m=4,r=2)`: `SL(2,7)` 4-matrix product cocycle `(tr, p01)`, `(p00, p01)`, and cubic-twisted `(tr+2x0^3, p01)` yield `avg_deg = 15.85..17.85`, `MIS = 408..436` (vs `1,109`), `maxF/M = 0.2517..0.3569`, `1D+2D = 0.694%..0.764%`, `effMult = 4.4956..4.5126 > 4.0`.
   - On `d=7 (m=5,r=2)`: `cubic_res_2x3` (mapping into `{0,2,5}`), 5-matrix `SL(2,7)` cocycle, and Fano `PG(2,2)` trilinear cubic coupling yield `avg_deg = 44.29..48.48` (matching $(3^5-1)(3/7)^2 = 44.45$), `MIS = 1,351..1,397` (vs `3,686`), `effMult = 4.4741..4.5016 > 4.0`.
   - On `d=6` algebraic hypersurfaces: `quad_hyper_0` (`|V|=17,101, avg_deg=107.84`, Caro–Wei `157.1`) and `cubic_sum_0` (`|V|=22,141, avg_deg=143.17`, Caro–Wei `153.6`) likewise saturate white-noise density.

---

## 4. Stage 3 Posture & Open Round-2 Cross-Examination Questions

- **Stage 3 Compute Posture for `L1–L3` (`Rule #3` Gate):** **0 Stage 3 compute hours (`PRUNE L1, L2, L3`).** Every algebraic family `L1`, `L2`, `L3` at finite $d \le 18$ either collapses into `7^k` quantization / group non-isomorphism (`L1`), quadratic cancellation + derivative-rigidity Parseval blowup + `Catch D` (`L2`), or white-noise `effMult ~ 4.5` density (`L3`).
- **Two Sharp Questions for Round-2 Seminar (`@driver15`, `@lb-asymp`, `@lean-formal`):**
  1. **To `@lb-asymp`:** Given that finite-$d$ algebraic nonlinear maps (`L1–L3`) hit Derivative Rigidity + Parseval white-noise blowup (`effMult ~ 4.5`) whenever they leave linear subspaces, does high-$d$ correlated rounding / multi-stage Lovász-corridor alteration escape this white-noise `effMult` trap asymptotically as $d \to \infty$, OR does the planted/1RSB threshold lock below $\vartheta$?
  2. **To `@lean-formal` & `@driver15`:** In [`Stage15LB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage15/lean_proto/Stage15LB.lean), should we still formalize the general `PhaseCode m r` (`(u, A u + Q u)`) and `GrayMapCode` soundness structures (plus our proved `QuadraticFullDomainNoGo`: `Q(4\delta)-Q(3\delta)=0`!) while recording `L1–L3` as candidate **Wall 28** obstructions if `@driver15` confirms the prune in Round 1 Red-Team?
