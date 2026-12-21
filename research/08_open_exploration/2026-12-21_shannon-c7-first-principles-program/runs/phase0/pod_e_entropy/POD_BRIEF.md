# Pod E — Entropy / global optimization / proportional-rank mechanisms (shared brief)

**Timeline:** tree-6be26c8968d658d3, task-49. **Owner:** lead `c7-pod-e`.
**Workers:** `c7-e-w1`, `c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5` (5 direct workers; 6 total).

## Mission (one sentence)

Invent and make precise **one new all-`n` upper-bound mechanism** in the
entropy / global-optimization / proportional-rank family that could prove
`Theta(C7) < vartheta(C7)`, with a formal definition first, exact small
calibration (C5, G27, small C7), and exactly one isolated missing all-`n` lemma
(or an exact obstruction killing a candidate).

## Hard facts (certified / retained, read-only starting point)

- `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 7 cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954`.
- `Theta(C7) = lim_n alpha(C7^<=n)^{1/n} = lim_n M_max^{1/n}` on the torus `(R/3.5Z)^n`.
- `alpha(C7)=3`, `alpha(C7^2)=10`, `alpha(C7^3)=33`, `alpha(C7^4)=108`, `alpha(C7^5)=367` (record; `367` finite witness).
- C5: `Theta(C5)=sqrt(5)=v theta(C5)`, `alpha(C5)=2`, `alpha(C5^2)=5`.
- G27 positive control: `Theta(G27) <= 7 < 9 = vartheta(G27)`.
- W32.3 window: any new spectral point `phi` with `phi(C5)=sqrt(5)`, `phi(C7)<vartheta(C7)` must satisfy `phi(bar C7) in (2.109916264, sqrt(5)]`.

## Prior work (diagnostic, NOT a ban — quote the exact failed assumption)

Read selectively; do **not** dump giant logs into context. Paths relative to repo root
`/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon`:

- `PLAN.md` (repo root) sections Track W / Track M / Track C1 (lines 43–81).
- `research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md`
  — W-01: type-refined fractional-Haemers test at weighted C5 `P*`. Killed because
  **uniform-C5 calibration fails**: `H_f(C5)=5/2 != sqrt(5)`; `H_f(C5^2)>=21/4 != 5`.
  Weighted-pentagon field itself is NOT refuted.
- `research/08_open_exploration/2026-12-18_c1-sp-stress-test/README.md`
  — clean statement of the C1 -> LC -> SP chain; interval entropy floor
  `Delta_n(s) >= c` on `[s1,s2] ⊂ (u1,1)` directly implies `Theta<vartheta`;
  C1 only turns a point floor into an interval floor; C5 even powers degenerate
  (`Delta_{2k}=0`); Track M stress-test conclusion (DNN is vartheta^d-tight).
- `research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md`
  — S1 weighted-pentagon fixed-type gap, S3 mixed Lovasz–Motzkin family, S4 Vrana
  convex-corner framework (corner functor axioms C1–C4).
  **CORRECTION (2026-12-21, Pod S w1 audit verified against primary Step-19
  synthesis):** the claimed implication `C(C5,P)<lambda(C5,P) => Theta(C7)<vartheta`
  is NOT established as written. Primary lines: the letter inequality is
  `Theta(C7)^5 >= Theta_w(H6)`, and `Thm D2` is
  `Theta_w(P*) <= Theta_w(H6) <= 322 + Theta_w(Q)`; both put `Theta_w(P*)` on the
  lower-bound side of `Theta(C7)^5`. Weighted-C5 is an open separate question /
  possibly lower-bound-side, not a proven strict-branch route without a new
  reduction. The TRMI/EOH primary candidates are unaffected.
- `research/06_socratic_steps/socratic_step21_breakthrough/STEP21_SYNTHESIS.md`
  — Bridge A (weighted pentagon), Bridge D (tracial / mixed LM).
- `research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle20_recovery/CYCLE20_UR1PLUS_REPORT.md`
  and `.../cycle21_recovery/CYCLE21_UR1PP_REPORT.md`
  — exact mixed-LM values: `Psi_{2,1}(C7;1)=10.4341959791 < 10.5 < vartheta^2`;
  `Psi_{d,k}(C5)=5^{d/2}` for all d,k; `Psi_{2,1}^infty(C7)=7+vartheta`;
  `Psi_{3,2}=30+vartheta`; `Psi_{3,1}=34.72487` (beta=1), `34.59848` (beta=infty);
  `Psi_{5,4}=367.5724165` etc. DNN dual is vartheta^d-tight because
  `<X_Lov^{otimes d}, M_{d,k}> = 1`.
- `research/08_open_exploration/2026-12-18_m3-global-certificate/README.md`
  — exact n=3 minimizer `p*` of `m3(3/5)`: support 87, `m*=2218112/77998197=0.0284379906884`,
  exact KKT `W_SS p* = m* 1`, `W=(I+(3/5)A(C7))^{otimes 3}`; level-2 Lasserre only
  0.02751686; `C1(p*)=+0.3959177`. Exact parsers in `checks/lock_target.py`.
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md`
  and `W6_SP.md` (if present) — all-n C1 via KKT + global minimality.
- `research/06_socratic_steps/socratic_step19_blackboard/` (`STEP19_BLACKBOARD_SYNTHESIS.md`,
  `blackboard/r3_literature_weighted_pentagon.md`, `r3_dual_prover.md`) — Step-19 Thm D2
  weighted-pentagon reduction to C7.
- Older search index: `memory/ARCHIVE_INDEX.sqlite` (FTS5 table `chunks_fts` joined to
  `chunks` on rowid). `scripts/archive_search.py` currently fails on this macOS copy
  because it hardcodes `/home/callard/shannon/.agents/state`; query sqlite read-only
  directly instead, e.g.
  `sqlite3.connect('file:memory/ARCHIVE_INDEX.sqlite?mode=ro', uri=True)` +
  `select c.rel_path,c.start_line,c.end_line,c.heading from chunks_fts f join chunks c on c.id=f.rowid where chunks_fts match ? order by rank limit 20`.

## Key definitions (use these normalizations)

- `m_n(s) = min_{p in Delta(V(C7^n))} p^T W_s^{otimes n} p`, `W_s = I + s A(C7)`,
  `u1 = 1/(2 cos(pi/7)) ≈ 0.5549581321`, `m_n(u1)=vartheta^{-n}`, `m_n(1)=1/alpha_n`.
- For a minimizer `p`, `q(x,y)=p_x p_y (W_s^{otimes n})_{xy}/m_n(s)` is a probability on
  pairs of adjacent-or-equal words; `a(x,y)=# coordinates equal (adjacent/equal overlap count)`;
  `E=E_q[a]`, `h(x)=E_q[a|X=x]`, `u=h-E`, `r=a-h(X)-h(Y)+E`, `K_xy=p_y W_xy/m_n(s)`.
- `Theta_n = 2 Var_p(h) - (Var_q(a)-E)`,
  `C1 = 2 Var_p(h) + E_q[a] - Var_q(r) = Theta_n + E_q[(h(X)-h(Y))^2]`,
  `Phi_n = 2 <u,(K|_T)^{-1}u>_p - (Var_q(a)-E)`, `(log m_n)''(s) = -Phi_n(s)/s^2`.
- `Lambda_n(s) = s m_n'(s)/(n m_n(s)) = E_q[a]/n`;
  `Delta_n(s) = min_{p in argmin m_n(s)} (H(p)+log m_n(s))/n` (natural log; be explicit).
- R30-1: `(1/n) log alpha_n = log vartheta - int_{u1}^{1} Lambda_n(s) ds/s`.
- Weighted pentagon: `C(C5,P) = lim_{eps->0} lim_{n->infty} (1/n) log alpha(C5^{<=n}[T_eps^n(P)])`;
  `lambda(C5,P)=min_{(u,c) orthonormal rep} sum_i P_i log(1/<u_i,c>^2)`;
  `C<=lambda`, `max_P lambda=log sqrt(5)`, `C(C5,U)=lambda(C5,U)=log sqrt(5)`.
  Recorded `P* = C5[359,19,8,8,348]`, `vartheta_w≈367.5885577`, `alpha_w=367`,
  `alpha_w^2=134753`, `alpha_w^3=49475407`.
- Mixed LM: `M_{d,k}=L_{u1}^{otimes(d-k)} otimes Q_{C7}^{otimes k}` (Q = Lovasz matrix),
  `Psi_{d,k}(C7)=1/min_p p^T M_{d,k} p`, `Theta_mix(theta)=lim_{k/d->theta} Psi_{d,k}^{1/d}`;
  `Theta(C7) <= Theta_COP <= Theta_mix(theta) <= vartheta`;
  `Theta<vartheta iff exists theta: Theta_mix(theta)<vartheta`.
- Vrana convex corner (spectral point <=> functor `G -> C_f(G)`):
  (C1) `C_f(K1)=[0,1]`; (C2) `C_f(G) otimes C_f(H) ⊆ C_f(G⊠H) ⊆ (C_f(G)^* otimes C_f(H)^*)^*`;
  (C3) disjoint union -> direct sum; (C4) homomorphism pullback inclusion;
  `log f(G,P)=H_{C_f(G)}(P)` (CKLMS entropy), `f(G)=max_P f(G,P)`.
  Known corners: vertex-packing polytope VP (fractional clique cover), theta body TH
  (Lovasz vartheta), fractional-Haemers corner (H_f).
  Trap: FRAC and QSTAB corners both give uniform entropy `log 2` on C7 => f=2<alpha=3,
  so they violate the axioms; any candidate corner must reproduce `f(C5)=sqrt(5)`,
  `f(C7)>=3`, `f(G27)<=7` and `alpha(C7^2)=10` consistency.

## 2026-12-21 warning list (do not re-run as if new)

- Type-refined fractional Haemers at weighted C5: killed by uniform-C5 calibration
  `H_f(C5)=5/2 != sqrt(5)`.
- DNN / PSD+nonneg duals on mixed-LM: vartheta^d-tight (`<X_Lov^{otimes d},M>=1`).
- Fixed-level Lasserre / Schrijver / LLS as *Thetas* without all-n closure;
  local KKT `C1<0` points (only global minimizers matter); uniform `O_p` locks at 3.5;
  ordinary rank/partition-rank; entropy-only Shearer; finite-level-only SDP beats.
- Pure/defected circulant Bragg etc. (lower-bound side; not our pod).
- Superseded "theta split closure at n>=4 without product theorem".

## Rules (non-negotiable)

1. **Write scope:** write ONLY inside your own member dir
   `runs/phase0/pod_e_entropy/members/<name>/` (`README.md`, `submission.json`,
   `scripts/`, `outputs/`). The pod lead owns root deliverables
   (`OBJECT.md`, `CALIBRATION.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.*`).
   Never edit `ShannonC7/`, `papers/`, `RESULTS.md`, `memory/`, other campaigns, or git.
2. **Python:** ALWAYS
   `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`.
   No `pip install`, no network, no pycache. numpy 2.5.4 / scipy 1.18.1 / cvxpy 1.9.4
   are available; use exact `fractions.Fraction` / integer arithmetic where possible and
   always a second independent check for any claimed identity.
3. **Definition-first:** write the formal object, domain, normalization, laws
   (monotonicity / submultiplicativity / calibration), exact target and the single
   missing lemma BEFORE big computation. A finite numerical improvement is laboratory
   data, never a Theta bound. If a candidate is killed, record the exact obstruction and
   the hidden assumption it exposes.
4. **Report back** with: status (`candidate` / `partial` / `refuted-subclass` /
   `obstruction`), the exact definitions/constants, one small exact test and its
   script/output path, the missing all-`n` lemma or falsifier, and what the lead
   should put in OBJECT/CALIBRATION/BLOCKER/LEDGER.
5. Keep `submission.json` machine-readable, e.g.
   `{"member":"c7-e-w1","role":"...","status":"...","candidate_name":"...",
   "definition":"...","laws":[...],"calibration":[{"test":"...","result":"...","artifact":"..."}],
   "blocker":"...","artifacts":[...],"claims":[{"text":"...","status":"numeric|exact|proof-sketch|refuted","evidence":"..."}]}`.
