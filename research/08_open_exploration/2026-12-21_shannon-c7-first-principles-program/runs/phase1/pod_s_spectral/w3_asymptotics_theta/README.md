# Pod S / W3 phase 1 — asymptotics of the level-2 Lasserre bound rho_2 on C7^n

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-55, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase1/pod_s_spectral/w3_asymptotics_theta/` only |
| status | phase-1 complete; **verdict: a strict liminf rho_2(C7^n)^{1/n} < theta(C7) is not plausible; data favor the theta-tight outcome.** No corridor movement. |

## 0. One-screen answer

Let \(\rho_2\) be the degree-4 SOS / level-2 Lasserre upper bound on \(\alpha\):
basis = independent subsets \(S\) of \(V(G)\) with \(|S|\le 2\) (including \(\emptyset\));
variables \(\mu_U\) for independent \(U\) with \(1\le |U|\le4\), \(\mu_\emptyset=1\);
\(M_{S,T}=\mu_{S\cup T}\) (0 if \(S\cup T\) contains an edge), \(M\succeq0\);
\(\rho_2(G)=\max\sum_v\mu_{\{v\}}\).

**Key structural facts.**

1. **Plain \(\rho_2\) = Stage-41 `Las_2^signed`.** For every row \(S\) of size \(\le2\), \(M_{S,S}=\mu_S\), so \(M\succeq0\) already forces \(\mu_S\ge0\) for all \(|S|\le2\). Thus adding these nonnegativities (Stage-41 `signed`) is redundant; `Las_2^+` additionally imposes \(\mu_S\ge0\) for \(|S|=3,4\) and is a slightly tighter relaxation. In the rest of this note "\(\rho_2\)" is the plain/signed object; the `+` variant is quoted separately.
2. **Calibration:** \(\rho_2(C_7)=\alpha(C_7)=3\), \(\rho_2(C_5)=\alpha(C_5)=2\), \(\rho_2(\overline{C_7})=2=\alpha(\overline{C_7})\), \(\rho_2(P_n)=\alpha(P_n)=\lceil n/2\rceil\) for \(P_2,\dots,P_7\), \(\rho_2=\alpha\) on all tested small graphs. \(\rho_2(C_5^2)=5=\alpha(C_5^2)=\vartheta(C_5)^2\). All computed independently here (HiGHS exact \(\alpha\) + SDP).
3. **\(\rho_2(C_7^2)\) (plain = signed) bracket:** exact \(\alpha(C_7^2)=10\) (HiGHS, explicit 10-code found); certified Stage-41 bracket
   \[
   10.006281876\le \rho_2(C_7^2)\le 10.014761949,
   \]
   with CLARABEL raw value \(10.0128\). our independent symmetry-reduced SDP reproduces C5/C7/C5² and its capped SCS run gave \(10.014671662\) (`optimal_inaccurate`; inside the certified Stage-41 bracket and only \(9\times10^{-5}\) below its upper end; not used as a certified bound). Compare \(\vartheta(C_7)^2=11.006915699\), VSC record \(10.936722\), \(\alpha=10\).
   `Las_2^+` (all \(\mu_S\ge0\)) bracket: \([10.001019582,\ 10.010978898]\).
4. **\(\rho_2(C_7^n)\) sequence and extrapolation.** \(\rho_2\) is **supermultiplicative** (lead proof; Stage-41 proof for signed/plus). Hence \(a_n=\rho_2(C_7^n)^{1/n}\) is nondecreasing and bounded above by \(\vartheta(C_7)\) (level-2 \(\le\) level-1 = \(\vartheta\)). So \(\lim_n a_n=\sup_n a_n\) exists. Using Stage-41 certified `signed` (=plain) bounds:
   \[
   a_1=3,\quad a_2\in[3.163271,3.164611],\quad a_3\in[3.241268,3.243224],\quad a_4\in[3.274402,3.286800].
   \]
   Midpoint roots: \(3,\ 3.163941,\ 3.242246,\ 3.280601\). Ratios \(a_n/\vartheta\): \(0.90425,\ 0.95366,\ 0.97727,\ 0.98883\), increasing to 1; deficits \(\vartheta-a_n\): \(0.31767,\ 0.15373,\ 0.07542,\ 0.03707\) halve each level (ratios \(0.484,\ 0.491,\ 0.491\)).
   For the tighter `Las_2^+` variant the same pattern holds: midpoint roots \(3,\ 3.163226,\ 3.239575,\ 3.278283\) (ratios \(0.90425\to0.95345\to0.97646\to0.98813\)); Aitken \(\Delta^2\) extrapolation of the last three gives \(3.31809\) (\(\vartheta+4.2\times10^{-4}\)); log-deficit geometric fit gives ratio \(0.49933\) per level and limit \(\vartheta\).
   **Verdict: the data are consistent with \(a_n\uparrow\vartheta(C_7)\), and show no plateau below \(\vartheta\). A strict \(\liminf\rho_2(C_7^n)^{1/n}<\vartheta\) is not plausible.**
5. **Record / Bucket-27 scope.**
   * Stage-41 `A41-4`: fixed-level `Las_2` is retired as a \(\Theta(C_7)\) upper-bound engine; `Las_2^+` lower floor at \(n=4\) is \(114.630444^{1/4}=3.272088>\mathrm{C23}=3.25884075\), and the normalized `Las_2^+` ratio \((C_7^n)/\vartheta^n\) climbs \(0.9043\to0.9093\to0.9319\to0.9606\) for \(n=1..4\). No recorded theorem proves \(L_\infty^+=\vartheta\); it is an open ceiling statement, but everything points to \(\vartheta\).
   * **Bucket 27** (`research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md:46`) proves asymptotic fixed-level theta-tightness for the **Terwilliger / k-point hierarchy** \(\vartheta_k\): \(\vartheta_k(C_7^{\boxtimes d})/\vartheta(C_7)^d\ge1-O(k(3/7)^d)\to1\), hence \(\lim_d\vartheta_k(C_7^{\boxtimes d})^{1/d}=\vartheta(C_7)\). Its displayed instantiation is the 3-point Terwilliger SDP (e.g. \(\vartheta_3(C_7^2)=10.259283\), larger than \(\rho_2(C_7^2)\approx10.01\)). **Scope check:** as written this is a lower-bound theorem for the weaker Terwilliger relaxation, not automatically for the stronger level-2 Lasserre \(\rho_2\); it would cover \(\rho_2\) only if the same conditioning lift were supplied for \(\rho_2\) (e.g. \(\rho_2(G)\ge\vartheta(G-N[v])\)). We flag this as an unverified scope extension, not a proof for \(\rho_2\). The same monotone-toward-\(\vartheta\) conclusion is nevertheless supported by all finite data.

---

## 1. Definitions and implementations

### 1.1 Moment SDP (assignment definition)

For a finite graph \(G=(V,E)\),
\[
\mathcal B(G)=\{\emptyset\}\cup\{S\subseteq V:\ 1\le|S|\le2,\ S\text{ independent}\},
\]
\[
\rho_2(G)=\max\Big\{\sum_{v\in V}\mu_{\{v\}}:\ \mu_\emptyset=1,\
M_{S,T}=\mu_{S\cup T}\ (\text{0 if }S\cup T\not\text{ independent}),\ M\succeq0\Big\},
\]
where \(\mu_U\) are real variables for independent \(U\) with \(1\le|U|\le4\).

Every independent set \(A\subseteq V(G)\) gives a feasible rank-one moment vector
\(\mu_U=1\) if \(U\subseteq A\) else \(0\), so \(\rho_2(G)\ge\alpha(G)\). Conversely level-2
moments restricted to rows \(\emptyset,\{v\}\) are a feasible level-1 (theta body) moment
matrix with the same objective, so
\[
\alpha(G)\le\rho_2(G)\le\vartheta(G).
\]
At \(G=C_5^2\) both ends are 5, so \(\rho_2(C_5^2)=5\) exactly (numerically confirmed).

### 1.2 Symmetry reduction for \(C_7^{\boxtimes2}\) (and \(C_5^{\boxtimes2}\))

* \(C_7^{\boxtimes2}\) has 49 vertices and basis size \(1+49+980=1030\).
* \(G=\mathrm{Aut}(C_7^{\boxtimes2})\) used here: \(T=(\mathbb Z_7)^2\) translations and \(H=(\pm1)^2\rtimes S_2\) sign flips/swap, order \(49\cdot8=392\).
* Since objective and constraints are \(G\)-invariant, averaging any feasible \(\mu\) over \(G\) gives a \(G\)-invariant optimum. Under \(G\) the independent subsets of size \(1,2,3,4\) have \(1,7,35,194\) orbits: **237 \(\mu\)-variables**.
* The moment matrix is \(T\)-invariant. Fourier block-diagonalize under \(T\): \(21\) free orbits of nonempty basis elements plus the fixed empty row. After also quotienting characters by the \(H\)-action and conjugation, there are **10 inequivalent realified blocks**: one of size \(44\) and nine of size \(42\) (Hermitian complex sizes \(22\) and \(21\)). The code imposes \(R\succeq0\) on these blocks; block asymmetry at construction \(\le1.4\times10^{-14}\).
* The same reduction was validated against the dense SDP: \(C_5\to2.0000000\), \(C_7\to3.0000000\), \(C_5^{\boxtimes2}\to5.0000000\) (SCS/CLARABEL; C5² plain \(5.00000000265\)).

Exact \(\alpha(C_7^2)=10\) was recomputed by HiGHS MILP on the 49-vertex graph; one maximum code in vertex indexing \((x,y)\mapsto 7x+y\) is
\[
\{0,2,12,15,17,26,29,31,41,46\}.
\]
The 10-word code is verified independent by construction of the MILP constraints; exact \(\alpha=10\) matches the record.

### 1.3 C7² solve status in this run

| computation | solver | value | status |
| :--- | :--- | ---: | :--- |
| exact \(\alpha(C_7^2)\) (HiGHS MILP) | HiGHS | 10 | optimal, 0.03 s |
| Stage-41 `Las_2^signed` lower (strict-PD primal) | certified | 10.006281876191439 | certified primal LB |
| Stage-41 `Las_2^signed` upper | CLARABEL | 10.014761948714701 | certified dual UB |
| Stage-41 raw `signed` | CLARABEL | 10.0128 | optimal |
| our symmetry SDP, plain (=signed), 20000 SCS iters | SCS | 10.014671662 | `optimal_inaccurate` (inside certified bracket, not certified) |
| Stage-41 `Las_2^+` bracket | certified | [10.001019582, 10.010978898] | certified both sides |
| \(\vartheta(C_7^2)=\vartheta(C_7)^2\) | exact | 11.006915699 | known |
| VSC\((C_7^2)\) | record | 10.936722 | record, not recomputed |

Our direct symmetry-reduced CLARABEL attempt on C7² ended in a numerical `SolverError`; the capped SCS run (20000 iterations, 77 s wall) returned 10.014671661832235 with status `optimal_inaccurate`, which lies inside the certified Stage-41 bracket [10.006281876,10.014761949] and within \(9\times10^{-5}\) of its upper end. The certified Stage-41 signed (=plain) bracket remains the authoritative C7² interval; our SCS number is an independent consistency check.

### 1.4 Smaller graphs (all computed here)

`scripts/01_rho2_calibration.py` runs dense moment SDPs (plain/signed/pos) and exact HiGHS \(\alpha\):

| graph | exact \(\alpha\) | \(\vartheta\) | \(\rho_2\) plain | \(\rho_2\) pos |
| :--- | ---: | ---: | ---: | ---: |
| \(C_5\) | 2 | 2.23606798 | 2.0000000 | 2.0000000 |
| \(C_7\) | 3 | 3.31766721 | 3.0000000 | 3.0000000 |
| \(\overline{C_7}\) | 2 | 2.10991626 | 2.0000000 | 2.0000000 |
| \(P_2\) | 1 | 1 | 1 | 1 |
| \(P_3\) | 2 | 2 | 2 | 2 |
| \(P_4\) | 2 | 2 | 2 | 2 |
| \(P_5\) | 3 | 3 | 3 | 3 |
| \(P_6\) | 3 | 3 | 3 | 3 |
| \(P_7\) | 4 | 4 | 4 | 4 |
| \(C_4\) | 2 | 2 | 2 | 2 |
| \(C_6\) | 3 | 3 | 3 | 3 |
| \(K_1,K_2,K_3\) | 1 | 1 | 1 | 1 |
| \(\overline{K_2},\overline{K_3}\) | 2,3 | 2,3 | 2,3 | 2,3 |
| \(C_5^{\boxtimes2}\) | 5 | 5 | 5.0000000026 (SCS sym.) | 4.9999999991 |

All dense values are within \(10^{-7}\) of the exact integer \(\alpha\), and plain = signed = pos on these small graphs.

---

## 2. Asymptotic rate and plausibility

### 2.1 Supermultiplicativity and existence of the rate

The lead proved (and Stage 41 §1.1 proved for `Las_2^+` and `Las_2^signed`) that \(\rho_2\) is **supermultiplicative**:
\[
\rho_2(G\boxtimes H)\ge\rho_2(G)\rho_2(H).
\]
For signed/plain the proof uses the product pseudo-moment vector
\(y_{G\boxtimes H}(S)=y_G(\pi_G S)y_H(\pi_H S)\), giving
\(M(y)=P^\top(M_G\otimes M_H)P\succeq0\). Since \(\rho_2\ge\alpha\) and \(\rho_2(C_7^n)\ge\rho_2(C_7)^n\) etc., the sequence \(a_n=\rho_2(C_7^n)^{1/n}\) is nondecreasing. Also \(a_n\le\vartheta(C_7)\) for every \(n\) (level2 \(\le\) level1 \(=\vartheta\)), so
\[
L:=\lim_{n\to\infty}a_n=\sup_n a_n=\liminf_n\rho_2(C_7^n)^{1/n}\in[3,\vartheta(C_7)]
\]
exists. The question is whether \(L<\vartheta\) or \(L=\vartheta\).

### 2.2 Certified sequence data

Stage-41 certified `signed` (=plain) brackets and `Las_2^+` brackets on \(C_7^n\):

| n | \(\alpha(C_7^n)\) lower | `signed` [LB,UB] for \(\rho_2(C_7^n)\) | `signed` root interval \(a_n\) | `Las_2^+` root interval | \(a_n^{\rm sgn,mid}/\vartheta\) | \(a_n^{\rm pos,mid}/\vartheta\) |
| ---: | ---: | :--- | :--- | :--- | ---: | ---: |
| 1 | 3 | [3,3] | [3,3] | [3,3] | 0.904250 | 0.904250 |
| 2 | 10 | [10.006281876,10.014761949] | [3.163270756,3.164610868] | [3.162438866,3.164013100] | 0.953664 | 0.953449 |
| 3 | 33 | [34.052169405,34.113846976] | [3.241267902,3.243223655] | [3.238616786,3.240533454] | 0.977267 | 0.976462 |
| 4 | 108 | [114.955024044,116.705993594] | [3.274401942,3.286800089] | [3.272088141,3.284478281] | 0.988828 | 0.988129 |

(`alpha(C7^4)` is only in [108,112]; the `Las_2^+` primal floor at n=4 is 114.630444, the Stage41 headline 3.272088.)

Deficits \(\vartheta-a_n\) (midpoints):
* signed/plain: \(0.317667,\ 0.153726,\ 0.075421,\ 0.037066\); ratios \(0.484,\ 0.491,\ 0.491\).
* `Las_2^+`: \(0.317667,\ 0.154441,\ 0.078092,\ 0.039384\); ratios \(0.486,\ 0.506,\ 0.504\).

Aitken \(\Delta^2\) on `Las_2^+` midpoints (n=2,3,4): \(3.318089=\vartheta+4.2\times10^{-4}\) (slight overshoot, consistent with limit \(\vartheta\)). A log-linear fit of the positive deficits gives geometric decay factor \(0.4993\) per level and limit exactly \(\vartheta\) under the model (predicted gap at n=10 \(\approx6.1\times10^{-4}\)).

### 2.3 Comparison and record reconciliation

* \(\rho_2(C_7^2)\in[10.00628,10.01476]\) is above \(\alpha=10\) and far below \(\vartheta^2=11.006916\), VSC \(10.936722\), and the Bucket-27 3-point Terwilliger value \(\vartheta_3(C_7^2)=10.259283\). So level-2 Lasserre is a strictly stronger upper bound than 3-point Terwilliger at \(n=2\).
* At \(n=1\), \(\rho_2(C_7)=3<\vartheta(C_7)=3.3177\); at \(C_5\), \(\rho_2(C_5)=2<\sqrt5\). Thus \(\rho_2\) is not dominated by theta in value (it is a tighter relaxation), but it inherits theta's ceiling \(\rho_2(G)\le\vartheta(G)\).
* Stage-41 `/A41-4`: fixed-level \(\mathrm{Las}_2^+\) is supermultiplicative; its \(n=4\) lower bound proves \(L_\infty^+\ge3.2721>\mathrm{C23}\). The recorded ratio \(\mathrm{Las}_2^+(C_7^n)/\vartheta^n\) rises \(0.9043\to0.9093\to0.9319\to0.9606\). Hence no recorded finite-level fixed-2 value can certify a tight upper bound below C23; the only question is the asymptotic limit.
* **Bucket 27** proves \(\lim_d\vartheta_k(C_7^{\boxtimes d})^{1/d}=\vartheta\) for every fixed \(k\) in the **Terwilliger/k-point hierarchy** via conditioning on \(k-1\) vertices: \(\vartheta_k\ge\vartheta(\overline N(0))\ge(1-(3/7)^d)\vartheta^d\). **Scope caveat:** the displayed data are for \(\vartheta_3\), which is weaker than our level-2 Lasserre \(\rho_2\) (\(\vartheta_3(C_7^2)=10.259>10.01\approx\rho_2\)). As stated, the Bucket-27 inequality does not automatically lower-bound \(\rho_2\); extending its conditioning proof to \(\rho_2\) needs an extra lift (not verified here). The qualitative conclusion (fixed-level \(\rho_2\) rate approaches \(\vartheta\)) is supported by all data and by analogy.

### 2.4 Honest plausibility verdict

**Not plausible that \(\liminf_n\rho_2(C_7^n)^{1/n}<\vartheta\).** Every available datum — \(n=1..4\) roots, normalized ratios, halving deficits, Aitken overshoot to \(\vartheta\), and the monotone supermultiplicative sequence in both `signed`/plain and `+` variants — points to \(L=\vartheta(C_7)=3.3176672074\), from below. No finite-level theorem decides the limit; the only possible non-tight outcome would require the monotone increasing sequence to flatten at a level below \(\vartheta\) after \(n=4\), which the observed geometric approach disfavors. This is a plausibility verdict, not a proof. The record's "constant-degree SOS ceiling \(\vartheta\)" is consistent; Bucket 27 proves it for the weaker fixed-level Terwilliger hierarchy, and Stage 41 retires finite-level `Las_2` as an engine.

---

## 3. Files and reproduction

Everything is in `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_s_spectral/w3_asymptotics_theta/`.

* `scripts/rho2lib.py` — dense and symmetry-reduced \(\rho_2\) implementations (Aut-orbit variables, Fourier block diagonalization, H-orbit character quotient, realification), exact alpha MILP.
* `scripts/01_rho2_calibration.py` → `outputs/01_rho2_calibration.json` — dense small graphs, paths, C5, C7, C7bar, exact \(\alpha\), theta.
* `scripts/02_rho2_products.py` → `outputs/02_rho2_c5sq.json`, `outputs/02_rho2_c7sq.json` — C5² exact alpha and tight SDP; C7² exact alpha and symmetry SDP attempt (SCS interim value; status recorded).
* `scripts/03_asymptotics_analysis.py` → `outputs/03_asymptotics_analysis.json` — sequence table, root intervals, ratios, deficits, Aitken/geometric fits, record comparison.

Commands:
```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_s_spectral/w3_asymptotics_theta
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_rho2_calibration.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_rho2_products.py c5sq plain signed pos SCS
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_rho2_products.py c7sq plain SCS
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_asymptotics_analysis.py
```
The C7² SCS run is capped at 20000 iterations in the saved `rho2lib.py` settings; `outputs/02_rho2_c7sq.json` records the 20000-iteration value 10.014671662 (`optimal_inaccurate`). No files outside this directory were written; no `__pycache__`, no git, no packages installed.
