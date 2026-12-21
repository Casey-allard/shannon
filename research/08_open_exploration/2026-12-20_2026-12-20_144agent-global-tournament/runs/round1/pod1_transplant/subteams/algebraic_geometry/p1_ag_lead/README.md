# `p1_ag_lead` — Pod 1 `algebraic_geometry` Synthesis & Independent Audit

**Pod:** `pod1_transplant` | **Subteam:** `algebraic_geometry`  
**Verdict:** **0 viable candidates / 0 survivals passing Gates 1–3** (`is_candidate: false`, `gate_passed: false`; `status: "computer-assisted (exact arithmetic)"`)  
**Reproduction (`2.7323s`, exit 0, zero warnings):**
```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/algebraic_geometry/p1_ag_lead/script.py
```

`checks/verify_candidate.py` was **not** invoked because none of `p1_ag_w1`, `p1_ag_w2`, `p1_ag_w3`, or sibling `agents/pod1-alggeom` proposed a viable candidate (all have `is_candidate: false`, `gate_passed: false`). All gate inequalities were independently re-verified inside [script.py](script.py) using `verify_candidate.py`'s exact constants (`SQRT5 = 2.23606797749979`, `VARTHETA_C7 = 3.317667207394096` / `3.3176672073940954`, `VARTHETA_C7_COMP = 2.109916264174742`) and tolerances (`1e-12`, `1e-9`).

---

## 1. Subteam Ledger: Kills vs. Survivals

| Agent | Status | Candidate / Gate | Closest Buckets | Closed Assumption Broken | Key Verified Numbers | Outcome |
|---|---|---|---|---|---|---|
| [`p1_ag_w1`](../p1_ag_w1/README.md) | `numerical` | `false` / `false` | 2, 16, 24 | Calibration/audit (no candidate); tests naive $\vartheta^{1/1.01}$ deformation | 14/14 co-homomorphisms verified; Bucket 16 realizations (`C5: 2.5, C7: 3.5, C9: 4.5, Cbar7: 7/3`) over $\mathbb{R},\mathbb{F}_2,\mathbb{F}_3$; `Pet` fitting ranks `5`; `C9` `P3` ranks `[7,9,7]` → `F_{1/3}=7.611663`; `h_{0.5}(G_{27}\sqcup 11C_7)=45.421011 < 45.494339` vs `h_{0.5}(C_7)=3.407614 > \vartheta(C_7)` | **All 5 baselines/deformations killed** (4 fail Gate 3; $\vartheta^{1/1.01}$ fails Gates 1, 2, 3, complement duality) |
| [`p1_ag_w2`](../p1_ag_w2/README.md) | `killed` | `false` / `false` | 2, 8, 11, 16, 28 | Bucket 11: ind-nondiag ($D=6$ vs $10$), Hasse multiplicity $s=2..4$; Bucket 8: $s>1$ `non_p3` vanishing | Full & circulant $\mathbb{F}_p$ `min_D` verified: `C7` `ind=6` (`\Gamma_7(2)=6.156205`), `non_p3=8` (`\Gamma_7(8/3)=6.903171`), `non_clique=10` (`\Gamma_7(10/3)=7.0`); `m=2,s=4` → `\Gamma_{28}(16/3)/2=7.846773`; `d=2` CNS `D_2(2)=4,8,4`; SR `h`-vecs `[1,3,1],[1,4,3,-1],[1,5,1]`; `M=108` full `F_7`-deg `24/24` | **Killed** (all bivariate/trivariate multiplicity-CLP & CNS bounds remain $>3.5>\vartheta(C_7)$) *(note real code bug caught below)* |
| [`p1_ag_w3`](../p1_ag_w3/README.md) | `killed` | `false` / `false` | 1, 2, 8, 14, 16, 24, 28 | Bucket 28: strict, `tdet`, Kapranov valued ranks; Bucket 24: non-0-1 $\mathbb{C}$/Puiseux clique-3 & signed Lovász $P_3$; plus `F23-C1` BKK mixed vol | `rk_TS(I_m) <= ceil(log2 m)+1` verified (`m=2,3,4,8`); `minrk_tdet(C_7)=4` (all 3 triangular cases verified); exact `chi_bar(C_5^2)=8` (max 5 disjoint 4-cliques); 15/15 Bucket 24 patterns idempotent; `S30-3C.1` valid for all nonzero coeffs (`C_5:3, C_7:4, Cbar_7:3`); `P_3` Lovász `F_{1/3}` LB: `C_5=3.014444`, `C_7=4.369178` (`[5,7,5]`), `Cbar_7=2.846358` (`[7,7,7]`); `STAB` norm vols `12, 61, 213, 30` | **All 11 functors killed** (Gate 1 validity/submultiplicativity or Gate 3) |
| [`pod1-alggeom`](../agents/pod1-alggeom/README.md) *(sibling)* | `computer-assisted (exact arithmetic)` | `false` / `false` | 3, 10, 14, 16 | No candidate; exact $\mathbb{Q}(\rho)$ calibration + cached `openai-math` TeX audit | $\theta_7 = -1+6\rho-2\rho^2$ (cubic residual exact `0`), $\bar\theta_7 = 5+2\rho-2\rho^2$ (product exact `7`), $e_{\mathrm{Lov}}=2+\rho-\rho^2$ (exact $1/\rho$); `J(C_7)=0.145207`, `J(Cbar_7)=0.077186`, sum exact `log2(7/6)=0.222392` bits | **No candidate** *(2 minor discrepancies caught below)* |

All 4 `submission.json` files pass `SUBMISSION_TEMPLATE.json` schema and valid-status checks (`audit_submissions` in [output.json](output.json)).

**Survivals:** Zero functor candidates passed Gates 1–3. The only unclosed algebraic-geometry target isolated by the subteam is **Target (b)**: a non-Hilbert, non-submodular, non-scalar-3-tensor spectral point in $\Delta(\mathcal{G}, \le)$ satisfying the exact `exp90` Vrana curvature-asymmetry squeeze:
- $\mu := \phi(C_7)/\vartheta(C_7) \in [0.982269, 1) \implies \phi(\overline{C_7})/\vartheta(\overline{C_7}) \ge 1/\mu$ (at `3.258840066218353`, $\phi(\overline{C_7}) \ge 2.148004$),
- $\kappa_{\mathrm{flat}}(\phi; C_7) < 0.652930$ (down to $0.536871$) and $\kappa_{\mathrm{flat}}(\phi; \overline{C_7}) > 0.347070$ (up to $\ge 0.463129$).

---

## 2. Rigorous `VP != VNP` Primary-Source Audit

Reconciling `p1_ag_w1`'s honest statement ("no verbatim primary text accessible in macOS session") with sibling `agents/pod1-alggeom` and `agents/p1b-w1/evidence/`:

1. **Direct verification of cached local files:** All **27** cached TeX/README files under `agents/p1b-w1/evidence/raw/` were hashed and matched **27/27** (zero mismatches) against `agents/p1b-w1/evidence/remote_inventory.json`.
2. **Literal phrase scan across all 27 cached files (`output.json`):**
   - `"flat-vs-contracting"`: **0 hits**
   - `"flat vs contracting"` / `"flat vs. contracting"`: **0 hits**
   - `"dichotom"`: **0 hits**
   - `"contracting"`: **5 hits** — all wire/tensor-index contraction (`circuit-lowe__prices.tex:L4`, `euclidean-ge__curvature.tex:L125`, `euclidean-ge__intro.tex:L6,L22`, `vp-and-vnp-a__Paper.tex:L867`).
3. **Actual verified theorems in the cached primary texts:**
   - `vp-and-vnp-a__Paper.tex`: `\section{The hinge}` (`L195`), Definition `thm:shortening` (`L203`), `\subsection{If wire cannot be saved}` (`L231`), Theorem `thm:stretch` (`L282`) — a *no-strict-shortening ⇒ expander lower bound* vs. *strict-shortening ⇒ stretch/replay* computation hinge, **not** a dichotomy between two spectral points on $\Delta(\mathcal{G}, \le)$.
   - `euclidean-ge__intro.tex` (`L174`): Theorem `thm:flats` (*Existence of spectral flats*).
   - `euclidean-ge__ew.tex` (`L161`): Theorem `thm:flatlaw` (*Mean width of a shared label*).
   - `the-matrix-m__intro.tex` (`L154`): *"Prices coming from Euclidean flats give ratio two."* (tripod gives $6/(8/3) = 9/4$).
4. **Verdict & Epistemic Boundary:** The phrase *"Nov 2026 VP != VNP flat-vs-contracting spectral-point dichotomy"* is **not a verbatim theorem** in the 27 cached primary files — it is a repository paraphrase/conflation (`c7_frontier_v2/seminar1/algebra_complexity_pos1.md`). Crucially, **remote `github.com/openai/math`, `anthropics/formal-math`, `wick:/mnt/nvme2tb/`, and human semantic review of Lean formalizations were NOT independently accessed or verified in this macOS session**, and `remote_provenance_extra.json` records `ClassSeparation.lean` as `exists_on_disk: false` (git blob `513ce5b4c02108143cadee0e1e612156349d2202` only).

---

## 3. Audit Defects Caught & Corrected

1. **Real Code Bug — `p1_ag_w2/script.py` `L1300-1303` (`indicator_fp_degree`):** Stores columns of $V^{-1}$ in `V_inv[x][e]` but reads `V_inv[e][x]`, applying $(V^{-1})^\top$ instead of $V^{-1}$. This corrupted `experiment6` degrees/monomial counts for all $d \ge 2$ (verified independently via exact Lagrange interpolation + point-by-point $\mathbb{F}_p$ evaluation):
   - `C5_d2_M5_linear`: claimed `deg 7/8 (18 nz)` / `F_I: 8/8 (21 nz)` → **true exact `deg 4/8 (6 nz)` / `F_I: 4/8 (15 nz)`** (since $\mathbf{1}_I = 1 - (x_1 - 2x_0)^4 \bmod 5$).
   - `C5_d4_M25_nonlinear_keyed_flat`: claimed `deg 15/16 (441 nz)` / `F_I: 16/16 (522 nz)` → **true exact `deg 10/16 (70 nz)` / `F_I: 10/16 (280 nz)`** (refutes `p1_ag_w2`'s `README` claim `deg(1_I)=4d-1, deg(F_I)=4d`).
   - `C7_d2_M10`: claimed `43 / 42 nz` → **true exact `47 / 44 nz`** (deg `12/12` unchanged).
   - `C7_d4_M108_staged_record` (0 conflicts verified): claimed `2015 / 2047 nz` → **true exact `2063 / 2095 nz`** (off by 48 terms each; full degree `24/24` qualitative kill unchanged).
   - `d=1` (`C5_d1_M2: 4, 5`; `C7_d1_M3: 6, 7`) unaffected.
2. **Prose / Reference Error — `p1_ag_w2` `README.md` L34 & `submission.json` + `script.py` L1201:** Conflates $\Gamma_7(10/3) = 7.000000$ (`non_clique` `min_D=10`, Bucket 11) with $\Gamma_7(8/3) = 6.903171$ (`non_p3` `min_D=8`, Bucket 8); also `clp3_dim` in `script.py` L1201 omits `min(p^d, ...)`, producing trivial values $>7^d$ (`12` at $d=1$, `7.9445^d` at $d=5$).
3. **Verdict Text Typo — `p1_ag_w3/output.json` L1450:** Says `Clique3 monomial-degen LB` *"fails Gates 2 & 3!"*, whereas its own gate record has `gate2_C5_ge_sqrt5: true` ($3.0 \ge \sqrt{5}$) and `gate3_C7_lt_vartheta: false` — it fails **Gate 3 only**.
4. **Two Minor Discrepancies — sibling `agents/pod1-alggeom/README.md`:**
   - L28 reports `jump_Cbar7_cap_bits_if_C5_2.5 = 0.321928` bits as a $\overline{C_7}$ cap, whereas $\phi(\overline{C_7}) \le \bar\chi_f(\overline{C_7}) = 7/3$ gives the strictly tighter unconditional cap $\log_2(7/6) = 0.222392$ bits (matching obstruction map §4).
   - L76 states `Paths-trees-and-grids-separate-Valiants-hierarchy-November-24-2026` is *"not present in the preprints directory"*; `remote_provenance_extra.json` records **16** files with hashes in git (absent from the checked-out working tree / raw cache, not absent from git).

---

## 4. What Is Proved vs. Exact Arithmetic vs. Numerical vs. Killed

- **Proved (written proofs verified):** $\operatorname{rk}_{\mathbb{TS}}(I_m) \le \lceil\log_2 m\rceil+1$; $\operatorname{minrk}_{\mathrm{tdet}}(C_7) = 4$ (unconditional, asymmetric); $d$-dim CNS divisibility $D_2(d) = |F|d$; Bucket 24 15-pattern idempotence.
- **Computer-assisted (exact arithmetic):** $\mathbb{Q}(\rho)$ identities for $\theta_7, \bar\theta_7, e_{\mathrm{Lov}}$; 14/14 co-homomorphisms; Bucket 16 realizations & `Pet`/`G27` ranks; `C7`/`C5`/`Cbar7` $\mathbb{F}_p$ `min_D` (circulant + full 3-var); `d=2` CNS; SR $h$-vectors; corrected `experiment6` degrees & counts (`M=108` 0 conflicts); exact `chi_bar(C_5^2)=8`; `S30-3C.1` clique-3 exponents; 27/27 cached TeX SHA-256 & phrase scan.
- **Numerical:** $\Gamma_p(\alpha)$ rates; `C9` `P3` `F_{1/3}=7.611663`; `P_3` Lovász `F_{1/3}` LBs (`C_5, C_7, Cbar_7`); `STAB` normalized volumes (`12, 61, 213, 30`); `exp90` bit/flatness tables; Vrana `h_{0.5}` contrast.
- **Killed:** All tested flat/rank/Haemers/Hilbert/3-tensor/Stepanov-CLP/CNS/Hilbert-function/valuation/tropical/BKK/monomial-degeneration/initial-ideal constructions (zero survive Gates 1–3). No protected files were modified; no other pod directories were read; no git commands were run.
