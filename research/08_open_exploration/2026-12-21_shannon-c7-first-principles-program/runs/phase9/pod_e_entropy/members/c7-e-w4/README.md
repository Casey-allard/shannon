# c7-e-w4 — Phase 9: c_i table, targeted candidate perturbations, entropy/collision no-counterexample search

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 9; same roster) |
| Target | computational search for certified-global violation of `H≥(17/16)L_n`, `H≥(2/3)nln7`, collision `‖p‖²≤m_n^{17/16}`/`q_x≤m_n^{1/16}`, or ANY positive weak-TRMI failure; c_i=(H_i−L_i)/n table |
| Status | **partial / negative counterexample search.** All 28 known window candidates have `c=(H−L)/n>0`; minimum `c=.0980115451` at u1 H/H×H. No new counterexample from n=2 multistart (.5552–.6), H-support face nullspace check, or random mixtures; n=3/n=4 known candidates pass. No proof of any positive uniform entropy gap. EOH out of scope; corridor unchanged. |

## 0. Results in one screen

1. **c_i=(H_i−L_i)/n=Δ_i table (`outputs/c_table.json`).** All **28 known
   window candidates** have c>0; none c≤0. Sorted minimum:
   | candidate | n,s | c=Δ | gap17 | gap23 |
   |---|---|---:|---:|---:|
   | **u1 H** | 3,u1 | **.0980115451** | +.06917303 | 0 |
   | u1 H×H | 6,u1 | .0980115451 | +.13834606 | 0 |
   | n3 pH s=.6 (non-global KKT) | 3,.6 | .119690690 | +.138275 | 0 |
   | n3 S62 | 3,.6 | .139678770 | +.197186 | +.076813 |
   | n3 S65 | 3,.6 | .149998454 | +.228209 | +.106755 |
   | n3 p* / refined .60 | 3,.6 | .162790203 | +.265869 | +.156580 |
   | n3 refined .59 | 3,.59 | .172872977 | +.295695 | +.193586 |
   | n2 S20 | 2,.6 | .181535178 | +.214796 | +.140919 |
   | n4 S20² | 4,.6 | .181535178 | +.429591 | +.281838 |
   | n2 refined .58/.57/.56 | 2 | .197340/.203101/.215676 | +.2457/+.2569/+.2817 | +.1832/+.2006/+.2319 |
   | outside n2 crystal s=.95 | 2,.95 | **.069888612** | fail | fail |
   | s=1 codes | 2/3,1 | 0 | fail | fail |
   Minimum known window `c=.0980115451` at u1 hyperplane H and H×H; this equals
   `delta0=(2/3)ln7−lnθ`. Outside-window crystal minimum c is `.069888612` at
   s=.95 (s=.70 is `.070726858`); s=1 codes have c=0 exactly. Any window global
   minimizer with c≤0 would refute all positive weak-TRMI; none found.
2. **H-support face has no nonuniform point (`outputs/targeted_checks.json`).**
   The constraint matrix for `p∈ker R_3∩Δ` restricted to the 49-point support H
   has 249 rows (real/imag box-character conditions + sum) and **rank 49,
   nullity 0**. Thus the only distribution supported on H inside the u1 face is
   the uniform pH. Perturbing pH nonuniformly on its support leaves the face/global
   set; no nonuniform-supported-H candidate exists to lower H at u1.
3. **n=2 multistart FISTA near u1 and .56–.60 (numeric/lab, 12 starts each).**
   Best energies match known exact candidates where available; all pass with
   wide margins: s=.5552 m=.090867318317, H=2.84570330, c=.22367421, gap17
   .29745124, gap23 .25115643, norm margin .01498925, qx margin .16495758,
   beta .20610022, supp21; s=.556 m=.090917788315, c=.22253849, gap17 .29521451;
   s=.56 m=.091162998135, H=2.82645729, c=.21567555, gap17 .28165697;
   s=.57 m=.091728573077, H=2.79512419, c=.20310142, gap17 .25689525;
   s=.58 m=.092265387711, H=2.77776709, c=.19734044, gap17 .24573800;
   s=.59 m=.092775711371, H=2.75811322, c=.19027141, gap17 .23194466;
   s=.60 m=.093257070168, H=2.73546576, c=.18153518, gap17 .21479564,
   qx margin .10889110, beta .16360081. No violation; no candidate beats known
   exact m values (s=.56–.60 match phase-0 exact global values).
4. **u1 n=3 random convex mixtures of known vertices H, p1³, p1⊗p2, uniform**
   (300 Dirichlet weights): min H=4.480063, min gap17=.657416, min gap23=.588243,
   min norm margin .00662149, min qx margin .241799, min beta .293205; no
   violation. (By concavity of H the minimum over convex hull is at vertices; the
   mixture check mainly tests qx/norm nonconvex margins and all pass.)
5. **Structured / perturbed candidates carried from phases 7–8:** linear K^⊥
   subgroups n=4 (K=343,H/n1.4594,β.2780), n=5 (K=2401,H/n1.5567,β.3911); n=6
   direct sum H×H equality c=.0980115; n=4 known products p2² (gap17 .5962) and
   S20² (.4296) pass; pH deformation at s=.6 is non-global KKT (c=.11969069,
   passes entropy/collision floors but fails TRMI(1/8)). No candidate with
   `c≤0`, `‖p‖²>m^{17/16}`, `q_x>m^{1/16}`, `H<(17/16)L` or `H<(2/3)nln7` found.
6. **Mechanism notes (negative):** H-supported nonuniform vertex impossible by
   rank; entropy at u1 vertices is concave so vertex H is minimum known; support
   upper bound `|supp|≥1/m` and atom cap `p_x≤m` alone only give `∥p∥²≤m`
   (weaker than `m^{17/16}`); a genuinely nonlinear Fourier vertex (p2, support21)
   is not covered by linear polynomial methods; s>u1 needs global minimality
   beyond KKT/SOSC (pH counterexample is KKT+SOSC non-global). No proof of the
   entropy-gap floor was obtained.

## 1. Missing lemma / status

* **Weak target:** any uniform `c>0` with `H(p)≥L_n+c n` for all window global
  minimizers gives TRMI(beta=c/lnθ)>0 and conditional Θ<θ via Phase-7.
  Stronger sufficient targets: `H≥(17/16)L_n` (c≥lnθ/16=.0749539) or
  `H≥(2/3)nln7` (c≥delta0=.0980115451). All unproved; tightest known candidate
  H has c=.0980115451, equality in `(2/3)nln7` and gap17 .06917303.
* Outside-window crystals fail the floors (c down to .0698886 at s=.95), so a
  proof must use window/global structure. No finite-only Θ claim; EOH out of
  scope.

## 2. Artifacts

* `scripts/01_c_table.py` → `outputs/c_table.json`, `outputs/c_table.log`
* `scripts/02_targeted_checks.py` → `outputs/targeted_checks.json`, `.log`
  (H-support rank/nullity, n2 FISTA multistart, u1 n3 random mixtures).
**Read-only inputs:** phase-8 entropy_gap_table/candidate_table, phase-6 u1
known products, phase-0/1 candidate outputs, prior briefs/syntheses. Only this
member dir written; no pycache; no git.
