# p2-w07 — spectral / inertia asymmetric graph bounds (subteam `spectral_radius`)

| Field | Value |
| :--- | :--- |
| Agent | `p2-w07` (Pod 2 `pod2_vrana`, subteam `spectral_radius`) |
| Task | Systematically build/test classical spectral and inertia upper bounds on $\alpha(G)$ as Species-2 candidates; compute exact spectra of the gate graphs; record every failing inequality and minimal witness |
| Status | **killed** — all 49 formulas tested fail the full checks; **no candidate survives**; certified corridor unchanged |
| Shared gate | final `checks/verify_candidate.py` **GATE_VERSION 2026-12-20-v5** (MD5 `5f4ef4781a862b2330064df9dde63262`); all five candidate `gate_result.json` refreshed under v5 |
| Label of results | computer-assisted (closed-form algebraic spectra cross-checked against deterministic float64 `numpy.linalg.eigvalsh`; max analytic-vs-numeric error `4.91e-13`). Structural inequalities below are elementary written proofs; no Lean claims |

## 0. Verdict

- **49 functionals** were evaluated on all **14** current Species-2 gate graphs
  (`Kbar_2,Kbar_3,Kbar_4,P3,C4,P6,C9,Pet,C5,C7,Cbar7,C5_sq,C7_sq,C7_x_Cbar7`).
- **0/49** pass the full check set (validity on known $\alpha$ values + submultiplicativity on the three
  gate products + Gate 0 certified lower bounds + Gate 2 + Gate 3 with v5 strict margin + complement duality).
- **0/49** pass the formal v5 shared gate (`passes_formal_shared_gate_checks = []`).
- No new upper bound on $\Theta(C_7)$ was obtained; the corridor remains
  $3.258840066218353 \le \Theta(C_7) \le 3.317667207394096$.
- The five candidate directories are **kill records** (all `gate_result.json` v5 `passed: false`).

## 1. Exact spectra of the gate graphs

Closed forms used (and verified against `numpy.linalg.eigvalsh` of the actual adjacency matrices):

| Graph | Spectrum (with multiplicities) |
| :--- | :--- |
| `Kbar_m` | $0$ (mult. $m$) |
| `P3` | $\sqrt2, 0, -\sqrt2$ |
| `C4` | $2, 0, 0, -2$ |
| `P6` | $2\cos(k\pi/7),\;k=1,\dots,6$ |
| `C9` | $2\cos(2\pi k/9),\;k=0,\dots,8$ |
| `Pet` (Petersen) | $3$ (1), $1$ (5), $-2$ (4) |
| `C5` | $2;\;(\sqrt5-1)/2$ (2); $-(\sqrt5+1)/2$ (2) |
| `C7` | $2;\;2\cos(2\pi k/7)$ ($k=1,2,3$, each mult. 2) |
| `Cbar7` | $4;\;-1-2\cos(2\pi k/7)$ ($k=1,2,3$, each mult. 2) |
| `C5_sq`, `C7_sq`, `C7_x_Cbar7` | $\{(1+\lambda)(1+\mu)-1\}$ over the factor spectra (strong product) |

Full sorted numeric spectra, grouped closed forms, inertia counts and cross-check errors are in
`output.json` under `gate_graphs` (`spectrum_crosscheck_max_error = 4.911626660941693e-13`).

Constants: $\sqrt5=2.23606797749979$, $\sqrt{10}=3.1622776601683795$,
$\vartheta(C_7)=3.317667207394096$, $\vartheta(\overline{C_7})=2.109916264174742$,
certified lower bound $3.258840066218353$. Known $\alpha$ used:
$\alpha(Kbar_m)=m$, $\alpha(P3)=\alpha(C4)=\alpha(C5)=\alpha(\overline{C_7})=2$,
$\alpha(P6)=\alpha(C7)=3$, $\alpha(C9)=\alpha(Pet)=4$,
$\alpha(C5^2)=5$, $\alpha(C7^2)=10$, $\alpha(C7\boxtimes\overline{C7})=7$.

## 2. Structural necessary conditions (why the classical bounds cannot win)

These are elementary consequences of validity + submultiplicativity + the v5 gate:

1. **Forced $C_5$ floor.** $\phi(C_5)^2 \ge \phi(C_5^{\boxtimes2}) \ge \alpha(C_5^2)=5$,
   so $\phi(C_5)\ge\sqrt5$ (the Gate 2 threshold is exactly forced).
2. **Forced $C_7$ window.** $\phi(C_7)^2 \ge \phi(C_7^{\boxtimes2}) \ge \alpha(C_7^2)=10$ gives
   $\phi(C_7)\ge\sqrt{10}=3.1622776601683795$. The certified lower bound $\Theta(C_7)\ge 3.258840066218353$
   and Gate 3 (v5 margin $10^{-9}$) give
   $$3.258840066218353 \le \phi(C_7) < \vartheta(C_7)-10^{-9}=3.317667206394096.$$
   Hence **any formula with $\phi(C_7)<3.258840066218353$ (e.g. Cvetković inertia, $\phi(C_7)=3$) can never survive**.
3. **Energy runs the wrong way.** The classical energy inequality is
   $\alpha(G)\ge n-E(G)/2$ (equivalently $\sum_{\lambda_i>0}\lambda_i=E/2\ge n-\alpha$), a **lower** bound on $\alpha$.
   As an upper bound it already fails on $P_3$: $n-E/2=3-\sqrt2=1.585786<2=\alpha(P_3)$.
4. **One-sided inertia is valid.** For independent $S$, $A[S]=0$; Cauchy interlacing gives
   $\alpha(G)\le n_++n_0$ and $\alpha(G)\le n_-+n_0$, equivalent to the Cvetković inertia bound
   $n_0+\min(n_+,n_-)$. It is valid but not submultiplicative (below).
5. **Multiplicity/rank bound is valid but weak.** For every nonzero eigenvalue $t$ of $A(G)$,
   $(A-tI)[S]=-tI_S$ has rank $|S|$, so $\alpha(G)\le\operatorname{rank}(A-tI)=n-m_t$.
   The $t=0$ version fails on edgeless graphs; the valid $t\ne0$ version gives $\phi(C_7)=5>\vartheta$.
6. **Hoffman is exactly $\vartheta$ on odd cycles.** $H(G)=n(-\lambda_{\min})/(\lambda_{\max}-\lambda_{\min})$
   equals $\vartheta(C_5)=\sqrt5$ and $\vartheta(C_7)=3.317667207394096$ analytically, so it cannot
   satisfy the strict Gate 3 margin. It also fails submultiplicativity already on the regular pair
   $K_2\boxtimes C_4$ (8 vertices): $H(K_2\boxtimes C_4)=3>1\cdot2=H(K_2)H(C_4)$ (excess $1.0$).

## 3. Main kills (exact values on the old nine + summary)

All values and every check are in `output.json` → `functionals`. Selected rows:

| Formula | C5 | C7 | Cbar7 | C5² | C7² | C7×Cbar7 | First fatal failures (v5) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| Hoffman $H(G)$ | 2.2361 | 3.3177 | 2.5178 | 6.5738 | 14.6316 | 12.9131 | Gate 0 P3 (1.5<2), Gate 3 margin (equal $\vartheta$), submult |
| Hoffman $H(\bar G)$ | 2.2361 | 2.5178 | 3.3177 | 5.8191 | 7.0667 | 12.1700 | validity C7 ($2.5178<3$), Gate 0 many, submult |
| Cvetković inertia $I(G)$ | 2.0000 | 3.0000 | 3.0000 | 9.0000 | 21.0000 | 25.0000 | Gate 0 C7 ($3<3.25884$), Gate 2 C5, submult (all 3) |
| Inertia $I(\bar G)$ | 2.0000 | 3.0000 | 3.0000 | 12.0000 | 21.0000 | 21.0000 | validity Kbar2, Gate 0 C7, Gate 2, submult |
| Signless-Laplacian inertia $I(Q)$ | 0 | 0 | 0 | 0 | 0 | 0 | invalid: $Q$ PSD gives $\min(n_+,n_-)=0$ |
| Laplacian inertia $I(L)$ | 1 | 1 | 1 | 1 | 1 | 1 | invalid on $C_5$ (1<2) |
| Shift inertia $I(A+I)$ | 2 | 2 | 2 | 12 | 20 | 20 | invalid on edgeless/complete, submult |
| Seidel inertia $I(J-I-2A)$ | 2 | 2 | 3 | 9 | 24 | — | invalid (Kbar2: 1<2) |
| Graph energy $E(G)$ | 6.4721 | 8.9879 | 11.2078 | 59.7771 | 103.5895 | 119.3938 | invalid on $Kbar_2$ ($0<2$); huge >$\vartheta$ |
| $n-E/2$ (wrong direction) | 1.7639 | 2.5060 | 1.3961 | -4.8885 | -2.7948 | -10.6969 | invalid $P_3$: 1.5858<2 |
| Estrada $EE(G)$ | 11.4962 | 15.9602 | 60.4175 | 3193.34 | 4481.05 | 1258600 | valid but huge (>$\vartheta$), submult fails ($K_2^2$: 21.19>9.52) |
| $\log EE(G)$ | 2.4420 | 2.7701 | 4.1013 | 8.0688 | 8.4076 | 14.0455 | invalid $Kbar_2$ (0.693<2) |
| Spectral radius $\rho(G)$ | 2 | 2 | 4 | 8 | 8 | 14 | invalid $Kbar_2$ (0<2) and C7 (2<3) |
| $n-\rho(G)$ | 3 | 5 | 3 | 17 | 41 | 35 | Gate 0 P3, Gate 3 C7, submult |
| $n-\rho(\bar G)=d+1$ | 3 | 3 | 5 | 9 | 9 | 15 | Gate 0 C7/C7²/P6/C9; invalid $Kbar_m$ (1<m) |
| $\max(\lambda_{\max}+1,n_0)$ | 3 | 3 | 5 | 9 | 9 | 15 | Gate 0 C7/C7²/P6/C9; invalid on $K_2+2K_1$ |
| Multiplicity $n-\max m_\lambda$ ($\lambda\ne0$) | 3 | 5 | 5 | 17 | 41 | 45 | Gate 3 C7 ($5>\vartheta$), submult |
| One-sided inertia $n_++n_0$ | 3 | 3 | 3 | 9 | 21 | 25 | Gate 0 C7, submult |
| One-sided inertia $n_-+n_0$ | 2 | 4 | 4 | 16 | 28 | 36 | Gate 2 C5, Gate 3 C7, submult |
| Quadratic-rank “parabola” | 1 | 3 | 3 | 13 | 33 | 41 | invalid $K_2$ (0<1) and $C_5$ (1<2); submult |
| $\max(H(\bar G),I(G))$ | 2.2361 | 3 | 3.3177 | 9 | 21 | 25 | Gate 0 C7, submult (all 3) |
| $\max(H(G),I(G))$ | 2.2361 | 3.3177 | 3 | 9 | 21 | 25 | Gate 3 C7 (equal $\vartheta$), submult |
| $(H(G)+H(\bar G))/2$ | 2.2361 | 2.9178 | 2.9178 | 6.1965 | 10.8491 | 12.5416 | invalid $C_7$ (2.9178<3), Gate 0, submult |
| Pooled-spectra ratio | 4.4721 | 5.0357 | 5.0357 | 11.6382 | 14.1335 | 24.3401 | invalid $Kbar_3$, Gate 3 C7 |

### Minimal witnesses (from `output.json`)

- **Validity minimal counterexamples** (exhaustive all labelled graphs $n\le5$, and $n\le6$ for survivors of $n\le5$; regular-only formulas restricted to regular graphs):
  - Hoffman ratio: valid on all regular graphs through $n=6$; smallest non-regular witness is $n=3$, one edge ($K_2\sqcup K_1$): $H=1.5<2$.
  - Hoffman on complement: $Kbar_2$: $H(K_2)=1<2$.
  - Cvetković inertia: valid through $n=6$; no witness.
  - Inertia of $Q$: $K_3$: $\phi=0<1$; inertia of $L$: $C_4$: $\phi=1<2$.
  - Energy: $Kbar_2$: $E=0<2$; $n-E/2$: $P_3$: $1.585786<2$.
  - Estrada $EE$: valid on all graphs (in fact $EE(G)=\sum e^{\lambda_i}\ge n\ge\alpha(G)$ since $\sum\lambda_i=0$); no validity kill — killed by Gate 3 and submultiplicativity.
  - $\log EE$: $Kbar_2$: $0.693<2$.
  - $n-\rho$: valid on all regular graphs through $n=6$; non-regular witness $P_3$: $n-\lambda_{\max}=3-\sqrt2=1.586<2$.
  - $d+1$: $Kbar_2$ gives $1<2$.
  - $\max(\lambda_{\max}+1,n_0)$: $n=4$, one edge ($K_2\sqcup 2K_1$): $\phi=2<3=\alpha$.
  - Multiplicity $n-\max m_\lambda$ including zero: $Kbar_2$ gives $0<2$; the nonzero-eigenvalue version is valid through $n=6$.
  - One-sided inertias $n_\pm+n_0$: valid through $n=6$; no witness.
  - Quadratic-rank “parabola”: $K_2$ gives $0<1$ (and $C_5$ gives $1<2$).
- **Submultiplicativity minimal witnesses** (pool = connected unlabelled graphs $n\le5$; regular-only formulas restricted to regular pool):
  - Hoffman: $K_2\boxtimes C_4$ ($n=8$): $3>1\cdot2=2$, excess $1.0$. Gate witness $C_5^2$: $6.5738>5$.
  - Inertia: $K_2\boxtimes C_5$ ($n=10$): $3>1\cdot2=2$, excess $1.0$. Gate witnesses: $C_5^2$ $9>4$ (excess 5), $C_7^2$ $21>9$ (excess 12), $C_7\boxtimes\bar C_7$ $25>9$ (excess 16).
  - Inertia of complement: $K_2\boxtimes P_3$ ($n=6$): excess $1.0$.
  - $n-\rho$: $K_2\boxtimes C_4$ ($n=8$): excess $1.0$.
  - $n_++n_0$: $K_2\boxtimes G_{5,223}$ ($n=10$, $G_{5,223}$ has degrees $[4,3,3,2,2]$): excess $1.0$.
  - $n_-+n_0$: $K_2\boxtimes K_2$ ($n=4$): excess $2.0$.
  - $\max(H(\bar G),I(G))$: $P_3\boxtimes P_4$ ($n=12$): $4.4707>4$, excess $0.4707$; gate products give excess $4,12,15.047$.
  - $\max(H(G),I(G))$: $K_2\boxtimes P_4$ ($n=8$): excess $0.7639$.
  - $\max(\lambda_{\max}+1,n_0)$: $K_{1,4}\boxtimes K_{1,4}$ ($n=25$): $10>9$, excess $1.0$ (in addition to small validity witness).
  - Estrada: $K_2\boxtimes K_2$ ($n=4$): $21.1892>9.5244$, excess $11.6648$.
  - Multiplicity $n-\max m_\lambda$ ($\lambda\ne0$): $K_2\boxtimes P_3$ ($n=6$): excess $1.0$.
  - Quadratic-rank “parabola”: $K_2\boxtimes P_3$ ($n=6$): excess $2.0$.
  - Many others (all 49) are listed with their witnesses in `output.json`.

## 4. Candidate directories (kill records; shared verifier v5)

| Candidate | Formula | v5 gate passed | v5 failed checks |
| :--- | :--- | :---: | :--- |
| `P2-W07-HOFFMAN` | $H(G)$ | **false** | `gate0.known_lower_bound.P3`, `gate1.submultiplicative.{C5_sq,C7_sq,C7_x_Cbar7}`, `gate3.C7_below_vartheta` |
| `P2-W07-INERTIA` | $I(G)=n_0+\min(n_+,n_-)$ | **false** | `gate0.known_lower_bound.C7`, `gate1.submultiplicative.{C5_sq,C7_sq,C7_x_Cbar7}`, `gate2.C5` |
| `P2-W07-MAX-HOFFMANC-INERTIA` | $\max(H(\bar G),I(G))$ | **false** | `gate0.known_lower_bound.C7`, `gate1.submultiplicative.{C5_sq,C7_sq,C7_x_Cbar7}` |
| `P2-W07-DEGREE-PLUS-ONE` | $\lambda_{\max}+1$ | **false** | `gate0.known_lower_bound.{C7,C7_sq,P6,C9}`, `gate1.validity.{Kbar_2,Kbar_3,Kbar_4}` |
| `P2-W07-DEGPLUS1-NULLITY` | $\max(\lambda_{\max}+1,n_0)$ | **false** | `gate0.known_lower_bound.{C7,C7_sq,P6,C9}` |

Every candidate directory contains `manifest.json` (source `pod2_vrana` / `p2-w07`), a **self-contained**
`evaluate.py` (builds all 14 gate graphs itself and emits all 14 species2 keys), `output.json` (captured
evaluator stdout) and `gate_result.json` produced by the shared verifier at v5.
None is a provisional survivor; all are retained only as kill records.

## 5. Prior-art search log (before/while testing)

Local searches run with `rg` over `research/` (no other pod's directory was read):

- `Hoffman|ratio bound|Cvetkovic|inertia bound|Estrada|signless Laplacian|graph energy|spectral parabola`
- curvature-asymmetry campaign `2026-12-20_2026-12-20_curvature-asymmetry/README.md`, `notes/theory_combinatorial.md`:
  prior art table records “inertia bound not submultiplicative” (from
  `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_shared.md`) and lists the
  queries `Delsarte LP C7 value`, `Hoffman bound C7 strong powers`.
- `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_shared.md`:
  inertia/Cvetkovic sound per letter but **not** $\boxtimes$-submultiplicative; $(-)(-)=(+)$ mixing
  drives asymptotic inertia rate to rank; failed assumption = multiplicativity of signature counts.
- `research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md`:
  Cvetković inertia for $I+A_{C_7}$ gives signature $(5,2,0)$ and asymptotic inertia rate $7$.
- `research/06_socratic_steps/socratic_step23_convocation/combinatorics_architect/README.md`:
  at $d=2$, Hoffman $=14.63>\vartheta^2=11.007$, Cvetković inertia $=17>11.007$.
- `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/`:
  certified inertia bound on $G_{27}$ ($\le(7^n+5^n)/2$); confirms inertia is a valid per-letter bound
  with tensor-mixing blow-up.

This worker's contribution relative to prior art: a complete exact-spectrum audit of 49 spectral/inertia
formulas on all 14 v5 gate graphs, exact failing inequalities and minimal witnesses, and the structural
rigidity window for any surviving formula. It adds no new $\Theta(C_7)$ bound.

## 6. Files / reproduction

- `script.py` — standalone full computation; prints the JSON object written to `output.json`.
- `output.json` — exact spectra, all 49 formula values, all checks, exhaustive validity witnesses,
  submultiplicativity witnesses, structural necessary conditions.
- `submission.json` — evidence contract.
- `candidates/<CANDIDATE_ID>/{manifest.json,evaluate.py,output.json,gate_result.json}` — five kill records.
- Dev/support files in this directory: `catalog.py`, `explore.py`, `explore2.py`, `witnesses.py`,
  `witnesses_result.json`, `submult_regular.py`, `submult_regular_result.json`, `make_candidates.py`.

Reproduce:

```bash
cd "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/agents/p2-w07"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json

# for each candidate (from campaign root):
cd "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
  --manifest runs/round1/pod2_vrana/agents/p2-w07/candidates/<CANDIDATE_ID>/manifest.json \
  --json-out runs/round1/pod2_vrana/agents/p2-w07/candidates/<CANDIDATE_ID>/gate_result.json
```

Runtime of `script.py`: ~14 s. No `__pycache__` created (`-B`, `PYTHONDONTWRITEBYTECODE=1`).
