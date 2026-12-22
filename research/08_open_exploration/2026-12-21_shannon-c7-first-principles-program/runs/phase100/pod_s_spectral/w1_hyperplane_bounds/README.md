# Phase 100 / Pod S / worker `c7-s-w1` — RIGOROUS hyperplane outside-mass certificates for B=n21,n24new,n30new

**Write scope:** only `runs/phase100/pod_s_spectral/w1_hyperplane_bounds/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes. Exact/rigorous audits; recurrence-only; no Θ overclaim.

## Bottom line — rigorous rank≥2 no-go for outer A=n21

- Outer A=n21 gain-budget threshold: **Bmax = delta(1−p*)/(delta+c) = .004995645777792601**, with R0=.9468978101681138 (token .9468978101681192), Rmin=.946302473908208, delta=.0005953362599058, Rhigh=1.0027838771917956, c=.0558860670236818, p*=.5260475418008436.
- **RIGOROUSLY PROVEN for all three B distributions** (n24new D=22755, n21 D=7721, n30new D=355543): **every nonzero linear functional β on span(D_B) has Pr(β·y≠0) > Bmax**. Equivalently **maxβ Pr(β·y=0) < 1−Bmax = .9950043542222073**. Observed best zero mass .9090810199735 (outside .090918980026475) across all three; exact global min outside not needed, only rigorous >Bmax.
- **Consequence — no rank≥2 linear F2 map U with outer A=n21 can beat single-column gamma=.04507545880914533.** Proof: let V=span(D_B), rank U≥2, image W. If W does not contain ±t*, then A=0 and Eff≥R0>Eff*=R0−δp*. If W contains ±t*, choose nonzero β on W vanishing on t*; because rank U≥2, β∘U is a nonzero functional on V. By certificate mass of rows with β(Uy)≠0 is >Bmax; those rows map outside line span(t*), hence carry bad nonzero cosets; so B>Bmax. For any distribution, E≥R0−δA+cB with A≤1−B ⇒ E≥R0−δ+(δ+c)B > R0−δp*=Eff* strictly. Covers rank2 and all rank≥3. No rank≥2 candidate; no rate lower; no full D/Decimal candidate triggered. (Rank1 maps are handled separately by Phase98/99 single-functional searches; arbitrary nonlinear distribution can attain ideal Rmin/21=.0450620225670579 but is not a linear F2 construction.)
- **Outer A=n12 caveat:** n12 spectrum has delta12=.0035518952554, Rhigh12=.6076354986, c12=.0485472183, penalty ratio13.668, **Bmax12=.03231205617408525**; our outside bound >.0049956 does NOT exclude outer A=n12 rank≥2; needs separate budget check. This assignment/target bound is for outer A=n21 (and general hyperplane mass independent of A).

## 1. n21/n24new exact residual enumeration (`01_exact_hyperplane.py`)

For each B: compute RREF basis V rank d (n24new d14, n21 d13), exact weights p=u^wt/Z, mass w_w per weight. Forced-zero induction: if β has outside mass≤Bmax, then β must vanish on every row in forced groups where deleting any subset T with mass(T)≤Bmax leaves row span unchanged — then β zero on rest would force zero on T.
- **n24new:** forced weights **0,3,4,5,6** (subsets checked: rank0→1→5→8→12; wt6 individual mass .002779588<Bmax, k=1; all26 single-row deletions keep rank12). Residual dual subspace dimension **2**, all **48** nonzero functionals enumerated exactly: **min outside .09091898002647505** (max zero .909081019973525), >Bmax. Any β outside S6⊥ violates a forced group ⇒ outside>Bmax by induction. → certificate **True**.
- **n21:** forced weights **0,3,4,5,6** (rank→1→4→7→11; wt6 20 rows k=1 subsets21). Residual dim **2**, **48** enumerated: **min outside .09091898002647508**, >Bmax. → **True**.
- Rigorous lower bound on outside-subspace (β not in residual): first forced group with weight≤5 where β can be nonzero has individual mass ≥.005008644 (n24new weight5) / .00672075 (n21 weight5), both >Bmax. Thus global min outside lies in [.005008644,.09091898] n24new and [.00672075,.09091898] n21; exact global min not computed, but rigorous >Bmax proven. Rigorous max zero upper bound <1−Bmax=.9950043542222; observed .9090810199735 is residual best/search best, not claimed exact global.

## 2. n30new complete branch certificate (`02_n30_certificate.py`)

- span rank d=19 (N=355543,L=30,Z=18.9223990204).
- Forced weights **0,3,4,5** rigorously (rank→0,2,5,9; wt5 14 rows k=1, subsets15 robust).
- Weight6 group: 30 rows, individual mass .0015437789754, k=floor(Bmax/m6)=**3**. Removing ≤3 weight6 rows sometimes lowers rank12? Base S5+G6 rank16; enumerate all subsets T of size≤3 with rank drop: **empty T (dim3,342 functionals) + 5 size2 +140 size3 branches, dim4 each (2400 functionals each) =146 branches, 348,342 functionals total**.
- For each branch residual subspace: beta vanishes on S5∪G6\T; charge support T mass |T|·m6; remaining budget Bmax−charge; evaluate weight7 group (74 rows, m7=.00093689) and filter those whose weight7 mass ≤budget (48 candidates survive across branches); evaluate full outside mass for each survivor. **min outside found .09091898002647508 >Bmax**; no candidate ≤Bmax. Any skipped functional either exceeds budget in its exact support branch or is covered by smaller support branch; all branches checked. → certificate **True**, max zero rigorous upper bound <.9950043542222073. Runtime **4.28s**.

## 3. Status / limits

- All three B: exact hyperplane outside>Bmax **rigorous true**; no rank≥2 outer A=n21 map can beat gamma. Does not prove rank1 no-lower (separate search), does not cover outer A=n12 (Bmax12=.03231); nonlinear maps ideal bound not valid linear F2.
- No new records; no Θ overclaim; no finite-only `Theta(C7)`; corridor unchanged. Scripts/outputs documented; bugs from Phase99 fixed (annihilator excluded; residual dim corrected; certificate completed).

## Files/reproduce

- `scripts/01_exact_hyperplane.py`, `02_n30_certificate.py`.
- `outputs/01_exact_hyperplane.json`, `02_n30_certificate.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
