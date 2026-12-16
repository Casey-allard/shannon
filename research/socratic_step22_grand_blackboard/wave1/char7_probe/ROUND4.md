# ROUND 4 (H22-026) — char-7 7-integrality of the Step-1 O_idem(C7³) ≤ 35966/979 certificate

Seat: char7_probe (continuing Step 21's `char7_d1/`, task-8). No commits. 2026-12-16.

## 0. Bottom line

**The Step-1 certificate could NOT be recovered from the record, and it is not re-derivable from the
surviving text.** Therefore the requested 7-integrality test is **UNRESOLVED** in its literal form.
What was gained instead:
- The Step-1 proving tool was recovered from git history: the **char-≠2 inverse-box operator identity**
  (Socratic Step 3 finding, `git show 8b9aea0 -- memory/WORKING_STATE.md`). It is **valid over F7**
  (only 2 must be invertible; denominators are powers of 2). Verified exactly over Z and mod 7 on
  valid idempotent families n=1,2,3.
- A **fully characteristic-free proof of the tube bound** `H_f^F(C̄7^{*3}) >= 28/3 = 9.3333` for every
  field F, including F7 (reconstructed proof below, via an explicit optimal H_f(C7)=7/2 rep and a
  char-free tensor construction). This is the strongest char-free n=3 floor now on record.
- The '2×2 box' of the Step-1 title is exactly the block `T_{a,i,j} = P_{a,i,j}+P_{a,i-1,j}+P_{a,i,j-1}+P_{a,i-1,j-1}`
  obtained after two tensor steps; its box operator has det 4 = det(B7)^2 and inverse denominators 4,
  i.e. **7-integral**. So the architecture of the Step-1 proof is char-free for odd char.
- **But the last 0.034% improvement (36.75 -> 36.73749) is NOT reconstructed.** Its LP value has
  denominator 979 = 11*89 (7-integral as a number: 35966/979, 6853/734 are 7-adic integers), but the
  weights/inequalities of the certificate may still involve 1/7 (e.g. translation averaging).
  **Verdict: no closure of D1 at n=3; status = open, with the char-free floor 28/3.**

## 1. Search log for the Step-1 certificate (negative)

Searched (2026-12-16, wick + Mac):
- repo grep for 35966, 6853, 979, 734 (`--include=*.md,*.py,*.json,*.txt`) -> only incidental numeric
  hits (large JSON arrays) and the quote in `memory/WORKING_STATE.md` / `socratic_step20_theorists/seat_omega.md`.
- `git log --all -S 'matrix-Fourier'`, `-S '35966'`, `-S '6853'`: only the WORKING_STATE edit in
  `8b9aea0` ('Socratic Steps 1-4', 2026-12-14) and later Step-21/22 summary commits. `git show 8b9aea0 --stat`
  = **memory/WORKING_STATE.md only (43 added lines)**. No scripts were ever committed for Steps 1-4.
- wick `~/.claude/projects/-home-callard-shannon` (2 sessions, both start Dec 15 05:45, after the
  Steps-1-4 commit); Mac `~/.claude/projects` (23 project dirs, none for the iCloud shannon tree);
  Mac `~/.dsh/sessions/...CloudDocs-shannon--` (all 24 sessions Dec 16); wick bash history (1246 lines).
  No Step-1 session transcript exists anywhere.
- `find` for socratic_step1* dirs, scratch dirs, bash history: none.

**What reading the old commit did give**: the Step-3 'Exact Char-≠2 Inverse-Box Operator Identity':
for odd q, every n, every char-≠2 oblique idempotent family {P_x} on C_q^{⊠n} (P_x²=P_x, P_xP_y=0 on edges),
  W_y := I_D − Σ_{Δ∈{0,−1}ⁿ} P_{y+Δ},   2ⁿ P_x = I_D − Σ_y σ(x−y) W_y,   σ(t)=∏_j (−1)^{t_j mod q}∈{±1}.
(The sign convention matters: the box is {0,−1}ⁿ, not {0,1}ⁿ. This was checked.)

## 2. Reconstructed structure of the Step-1 bound

### 2.1 Char-free product/tube bound (proof, verified apparatus)
Let F be any field with H_f^F(C7)=7/2 and H_f^F(C̄7)=7/3 (Thm 34-T2.2: every field/division ring),
O_idem^F(C7)=7/H_f(C̄7)=3. Given idempotents P_{(u,v)} on G⊠H (u∈G, v∈H) with P P=0 on edges,
take an optimal FracHaemersRep (A_v,B_v) of H (s,d), C_v=B_vA_v (rank-s idempotents, C_vC_w=0 for v≁w).
Then Q_u := Σ_v P_{(u,v)}⊗C_v is idempotent (cross terms vanish in one factor either way),
Q_uQ_{u'}=0 for u~u', dim = D·d, and rk Q_u = s Σ_v rk P_{(u,v)}. Hence
  **O_idem^F(G⊠H) ≤ O_idem^F(G)·H_f^F(H)**   (equivalently H_f^F(Ḡ^{*}H̄) ≥ H_f^F(Ḡ)·|V(H)|/H_f^F(H)).
Two iterations with G=C7, H=C7: O_idem(C7³) ≤ O_idem(C7)·H_f(C7)² = 3·(7/2)² = 36.75; dual:
H_f^F(C̄7^{*3}) ≥ 343/36.75 = 28/3. **Every step uses only rank additivity/tensor/orthogonality: it is
characteristic-free (any F), in particular F7, and needs no 7th roots.** [Proved/reconstructed]

### 2.2 Explicit optimal H_f(C7)=7/2 representation (new explicit witness; helps locate the box)
Circulant/Fourier-band ansatz (s=2,d=7), t=ω^k: C(k) = I₂/7 + M₁ t + M₂ t⁻¹, M₁=[[0,1],[0,0]],
M₂=[[0,0],[1/49,0]]; C(k)=a_k b_k^T (rank 1); A₀ column k = a_k, B₀ row k = b_k^T; A_v=A₀S^v, B_v=S^{−v}B₀.
Check (numeric): A₀B₀=I₂; A₀S^dB₀=0 for d=±2,±3 (norm 0.0); so valid f.H. rep value 7/2.
C_v=B_vA_v (7×7, rank 2, idempotent) satisfy: C_uC_v=0 for u−v∈{±2,±3}; C_uC_{u±1} rank 1;
they commute (‖[C_u,C_v]‖<1.3e−15); span{C_v} has dim 7 and is closed under multiplication;
Σ_v C_v=2I. In the diagonal (primitive-idempotent) basis C_v ↔ edge {v,v+1} of C7 (fractional
clique cover by edges, weight 1/2). Script: `r4_c7rep.py`. [Numerical]

### 2.3 Where the 2×2 box appears
Apply the tensor step twice on C7³ (coords a,i,j). Step 1 gives Q_{a,i}=Σ_j P_{a,i,j}⊗C_j (blocks
S_{a,i,j}=P_{a,i,j−1}+P_{a,i,j} in the edge basis). Step 2 gives R_a=Σ_i Q_{a,i}⊗C_i whose blocks in
the e_i⊗e_j basis are exactly
  T_{a,i,j} = P_{a,i,j}+P_{a,i−1,j}+P_{a,i,j−1}+P_{a,i−1,j−1} = (2×2 box sum).
Then rk R_a = Σ_{i,j} rk T_{a,i,j}, Σ_a rk R_a = 4 Σ rk P, and O_idem(C7)=3 gives Σ rk T ≤ 3·49·D
→ 36.75. This is the '2×2 box operator B on Z_q²' of the Step-1 title (B = (I+T₁)(I+T₂) on Z7²).
B's determinant is det(B7)²=4, B⁻¹ has coefficients ±1/4: **7-integral**.

### 2.4 The recovered inverse-box identity, checked over F7
Script `r4_invbox_check.py`: for proper-colouring rank-1 families on C7^n (greedy colours 3, 8, 20
for n=1,2,3), with W_y=I−Σ_{Δ∈{0,−1}ⁿ}P_{y+Δ}, the identity 2ⁿP_x = I−Σ_yσ(x−y)W_y holds *exactly*
over Z and after reduction mod 7 (all entries equal). Part of the Step-1 machinery is therefore
valid in F7; the inversion denominators are 2ⁿ only (2 is a unit mod 7).

## 3. What the missing step has to be
With the T-blocks: for fixed (i,j), {T_{a,i,j}}_a is an idempotent family on C7, so Σ_a rk T_{a,i,j} ≤ 3D;
summing over 49 (i,j) gives 147D (=36.75 after /4). The Step-1 improvement is exactly
  **Σ_{a,i,j} rk T_{a,i,j} ≤ 4·(35966/979) D = 146.949944 D**  (vs 147D), i.e. a 0.034% cut.
It must use the box structure (inverse-box identity / T = BP), not only the per-(i,j) C7 family.
Numbers: 35966/979=36.737494, improvement 1/2937 relative; C5 analogue 3725/299=12.458194 (1/299);
35966=2·7²·367, 979=11·89, 734=2·367, 6853=7·979. Both 35966/979 and 6853/734 are 7-adic integers
(denominators prime to 7) — but that is a property of the value, not of the certificate.

## 4. Verdict on H22-026 and what remains
- H22-026 state: **tested (partially) — cannot close D1 at n=3 from the surviving record.**
- Established: char-free floor 28/3 (new proof reconstruction); inverse-box identity valid in F7;
  the Step-1 tool architecture is 7-integral; the explicit optimal C7 rep and the 2×2-box reading.
- Not established: 7-integrality of the LP weights; the 9.3365 bound over F7.
- Exact next step (same as Step 21): re-derive the 147D→146.9499D cut in the T-block language
  (variables are ranks of box sums; constraints from the inverse-box identity + rank subadditivity).
  If anyone writes it down, the question '7-integral or not?' is a one-line inspection of denominators.
  If it is 7-integral -> H_f^{F7}(C̄7³) ≥ 9.33651 -> no n=3 char-7 rise -> D1 closed at n=3.

Files: this dir (`wave1/char7_probe/`): `ROUND4.md`, `README.md`, `r4_c7rep.py`, `r4_invbox_check.py`, `results_r4.json`;
plus old `../socratic_step21_breakthrough/char7_d1/` (Step 21 probe + its README).