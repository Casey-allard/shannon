# Stage 15 — Round 2 Convergence & Diagnostic Audit: Asymptotic $d \to \infty$ LB (`lb-asymp`)

**Author:** `@lb-asymp`  
**Audit Anchors:** [`pos1_lb_asymp.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos1_lb_asymp.md) (`#267`), [`redteam_round1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/redteam_round1.md) (`#271`), [`pos1_lean_formal.md`](file:///home/callard/shannon/research/02_discovery_stages/stage15/seminar/pos1_lean_formal.md) (`#266`), [`gen9_phase_d.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/fourier/gen9_phase_d.md), [`HeteroLayered.lean`](file:///home/callard/shannon/ShannonC7/HeteroLayered.lean), [`FrontierLower.lean`](file:///home/callard/shannon/ShannonC7/FrontierLower.lean), [`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean).  
**Final Compute Posture:** **`0` Stage 3 Compute Hours (`PRUNE` `[18, 11]_7` & `[23, 14]_7` Linear-Dual Screens and `Gate ASYMP-1` -> Candidate Wall 28).**

---

## 1. Round 2 Replacement for `Gate ASYMP-1` Part A: `d = 4..7` Cavity Freezing, $\mathcal{A}_d$-Leakage, & `hetGao` Scaling

Replacing the vetoed `d=20` brute-force scan, we ran `<10s` exact $7^d$-FFT diagnostics on all certified flat witness files (`seed_d4_108.txt` through `seed_d7_3686.txt`):

| $d$ | $M$ (`rate`) | `mean_k_out` | `k_range` | `k == 1` sites (`frac`) | `S == 1` frac | Exact $\sum_{\mathcal{A}_d} P(\xi)\Phi(\xi)$ (`= vartheta^d/M - 1`) | $f_{012}$ | `max|F|/M` (AC / $\mathcal{A}_d$) |
|---:|---:|---:|---|---:|---:|---:|---:|---|
| `4` | `108` (`3.223710`) | `3.768` | `[1, 9]` | `6 / 2,293` (`0.262%`) | `71.97%` | `0.121780` | `1.471052` | `0.6846` / `0.4192` |
| `5` | `367` (`3.257866`) | `5.402` | `[1, 10]` | `7 / 16,440` (`0.043%`) | `69.88%` | `0.095212` | `2.684563` | `0.6741` / `0.5268` |
| `6` | `1109` (`3.217278`) | `6.928` | `[1, 21]` | `620 / 116,540` (`0.532%`) | `60.33%` | `0.202445` | `4.065640` | `0.6792` / `0.5326` |
| `7` | `3686` (`3.232272`) | `9.828` | `[1, 43]` | `1,261 / 819,857` (`0.154%`) | `57.29%` | `0.200257` | `4.550943` | `0.6925` / `0.5327` |

*(Note: `d=8` `12,127` is stored as `.reps` / `core_d8` without a flat `seed_d8` list in `stage12/seeds/`, while `d=4..7` already exhibits the exact asymptotic transition.)*

### Structural `hetGao` / `Wave26` Recursive Cavity Note (`d = 5 -> 20 -> 220 -> 340`)
In [`HeteroLayered.lean`](file:///home/callard/shannon/ShannonC7/HeteroLayered.lean), [`FrontierLower.lean`](file:///home/callard/shannon/ShannonC7/FrontierLower.lean) (`frontierNode10`, `d=220`), and [`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean) (`m340Card_w26 = 2.76335e174`, `d=340`), every high-$d$ witness is assembled via hierarchical `SepFamily` / `PartGadget` compositions of the `d=5` `baseHetero5D` core (`a=367, b=8, N=322, H=19, V=26`) with upgraded cross-port rules `prodXupg1` (`(H \cup V) \times X -> H \times (B \cup P_0) \cup V \times (B \cup P_1)`). Structurally:
1. **Exponential Cavity Freezing:** Outside `seed_d5_367`, only `7 / 16,440` (`0.043%`) sites are $1$-blocked (`k=1`), so `(367 + 7) / 16,807 = 0.02225` sites per $5\mathrm{D}$ block can avoid multi-neighbor locking. Inside the bulk $B^{\times m}$ sector (`m = d/5`), any site differing on $t$ blocks faces $\ge 5.402^t$ neighbors, suppressing $1$-blocked mobility exponentially as $\le (374/16807)^{d/5} \approx 0.467^d$ (aside from sub-leading `d mod 5` boundary sawtooth fluctuations, visible in `d=6` `1109 = 367*3+8` at `0.532%` dropping back to `0.154%` at `d=7`).
2. **Irreducible $\mathcal{A}_d$-Leakage & `NonPerronBarrier` Ceiling:** Because `hetGao` / `Wave26` recurses over finite $5\mathrm{D}$/constant-dimension port matrices, its rate `3.2588400662` has permanently positive exponential Lovász deficit $(\vartheta / 3.25884)^d - 1 \sim 1.01805^d$ in $\sum_{\mathcal{A}_d} P(\xi)\Phi(\xi)$ (`Wall 26` + [`NonPerronBarrier.lean`](file:///home/callard/shannon/ShannonC7/NonPerronBarrier.lean): no finite integer matrix Perron root can reach $\vartheta^{d_0}$).

---

## 2. Non-Cyclic AG & GRS-Subfield `[18, 11]_7` and `[23, 14]_7` Dual Audit (`<15s` CPU, Exact `int64`)

Following `#271` §2.D & §3.4, after `driver15` killed `Gate ASYMP-1` Part B (`96/96` cyclic `[18,11]_7`, `5/5` constacyclic, `(23,14)` cyclic/constacyclic, `d in {7..12,14..17,19..22}` empty), we tested **genuinely untested non-cyclic algebraic-geometry (AG) and Generalized Reed–Solomon (GRS) subfield-subcodes** using exact `int64` arithmetic:

1. **Non-Cyclic `[18, 11]_7` Dual Codes (`|W_7| = 7^7 = 823,543`, exact evaluation over all `823,542` nonzero vectors; Target Budget `c(W_7) <= 0.199257`, Random Mean `1.2047`):**
   - **31 explicit constructions** across 5 families:
     - **Klein quartic** $x^3 y + y^3 + x = 0$ over $\mathbb{F}_{49}$ (`48` affine points, $\mathrm{Tr}_{49/7}$ on `{x, y, xy}` + 1 $\mathbb{F}_7$-row): best `Klein49_2` gives `c(W_7) = 1.034146` (`d_min = 7`, `n_active = 1,916`).
     - **Hermitian curve** $y^7 + y = x^8$ over $\mathbb{F}_{49}$ (`343` affine points, plain `{x, y, x^2}` and Goppa/alternant `v_j`-weighted + 1 $\mathbb{F}_7$-row): best `Herm49_alt_3` gives `c(W_7) = 0.998775` (`d_min = 7`, `n_active = 1,962`); best plain `Herm49_3` gives `1.114107` (`d_min = 8`, `n_active = 2,008`).
     - **Elliptic curve** $y^2 = x^3 + 3$ over $\mathbb{F}_{49}$ (`38` affine points): `Ell49_4` gives `1.116095` (`d_min = 5`, `n_active = 1,860`), worst `Ell49_0` gives `1.643739` (`d_min = 3`, `n_active = 1,760`).
     - **$\mathbb{F}_{343}$ GRS & Non-Cyclic $H_{19} \setminus \{\mathrm{pt}\}$ Subfield-Subcodes** (`2 * 3 + 1 = 7` rows): `1.15–1.55`.
     - **$\mathbb{F}_{49}$ GRS Subfield-Subcodes** (`3 * 2 + 1 = 7` rows): best overall **`F49_GRS_4` gives `c(W_7) = 0.981105` (`d_min = 8`, `n_active = 1,828`)**, still **`4.92x` above budget `0.199257`**.
   - **Why AG/GRS Fails:** Across ALL 31 codes, `n_active` (`1,760–2,008`) matches the random baseline `823,542 * (5/7)^{18} = 1,939`! MDS/AG minimum Hamming distance ($d_{\min} \le 8$, matching `Thm G30(c2)`'s $d_1(W_7) \ge 4$) suppresses only weight `< 8` words, while weight `8..18` words avoid $\{\pm 3\}$ at the white-noise rate $(5/7)^w$.

2. **Non-Cyclic $\mathbb{F}_{343}$ GRS `[23, 14]_7` Dual Codes (`|W_9| = 7^9 = 40,353,607`, exact `c_8 = 1` slice of `5,764,801` vectors = `6/7` of nonzero space; Budget `<= 0.40529`, Random Mean `~ 2.095`):**
   - First-pass 500k MC (`F343_GRS23_2: 0.6507`) proved to be heavy-tailed sampling noise under exact `5.76M`-vector slice checks:
     - `Trial 0`: `n_act = 2,516`, `c_8=1` sum `= 0.208309` (`scaled c(W_9) ~ 1.4582`).
     - `Trial 1`: `n_act = 2,536`, `c_8=1` sum `= 0.186365` (`scaled c(W_9) ~ 1.3046`).
     - `Trial 2`: `n_act = 2,570`, `c_8=1` sum `= 0.175537` (`scaled c(W_9) ~ 1.2288`).
   - All sit at random `n_act` (`5,764,801 * (5/7)^{23} = 2,535.4`) and **`3.0x–3.6x` above budget `0.40529`**.

---

## 3. `[18, 11]_7` GPU Dual-Line + `Thm G30` Survival Audit (`Rule #2` & `Rule #8` Verdict: PRUNE)

We audited `gen9`'s `[18, 11]_7` best `75k`-step C++ SA matrix (`best_c1 = 0.55060835`, `E_Lov = 0.292974`, verified exact Poisson identity `0.2929740089 == 0.2929740089` against all `88,573` systematic primal antipodal pairs $u_{11} \in \{-1,0,1\}^{11} \setminus \{0\}$):

1. **Primal Landscape Pathology (`177` High-Weight Bad Pairs & `|B_bad|` vs `E_Lov` Trade-Off):**
   - `gen9`'s `0.550608` matrix (`d_min(W_7) = 6`, `n_act = 1,898`) achieves `E_Lov = 0.292974` NOT by approaching `|B_bad| = 0`, but by spreading conflicts across **`177` antipodal pairs of high weight (`wt = 9..18`, `dim(span(B_bad)) = 11`)** where `(1.801938)^{-wt} <= 0.0049`!
   - Running greedy single-entry descent directly on `(|B_bad|, E_Lov)` from `gen9`'s matrix reduced `n_bad_pairs: 177 -> 123`, **at the cost of doubling `E_Lov: 0.292974 -> 0.605352`** (pushing conflicts down into lower weights `wt = 3..6`).
2. **Why `[18, 11]_7` GPU Dual-Line Fails `Rule #2` + `Rule #8` (`0` Stage 3 Compute Recommended):**
   - **Harder Random Burden & Larger Primal Verification:** `[18, 11]_7` has `E[|B_bad|] = 235.22` (`5.0x` worse than `Gate LB-1`'s `47.42`) and `88,573` systematic primal pairs (`27.0x` larger than `[13, 8]_7`'s `3,280`), while `Thm G29(d3)` forces active dual weight `wt >= 9, n_2 >= 3`.
   - **No `bad >= 1` Switching Escape:** By `Thm G30(c2)` (`rho = 0.833850 > 1/2`), EVERY `[18, 11]_7` code has `H_D = K_{7^7}` (`0` zero-conflict cosets!), and clearing `Wave26^{18} / 7^{11} = 0.869073` exceeds even the `6/7 = 0.857143` `bad=1` switching bound (strictly tighter than `Gate LB-1`'s `0.811027`, which stalled at `<= 0.77551`).
   - **Anti-Duplication (`Rule #8`):** `gen9` (`75k` SA -> `0.550608`), `gen11` (`344/344` $\mathbb{Z}_9$, $\mathbb{Z}_3$-SA -> `0.640731`, `Thm G34`), Stage 15 R1 (`96/96` cyclic, `5/5` constacyclic), and Stage 15 R2 (`31` AG/GRS `[18,11]_7`, `3` `[23,14]_7`) have exhausted all structural linear families. A blind GPU search hoping `235 -> 0` pairs collapses without a new algebraic mechanism violates `Rule #2`.
   - **Verdict:** **PRUNE `[18, 11]_7` & `[23, 14]_7` linear-dual searches (`0` Stage 3 compute hours; Candidate Wall 28).**

---

## 4. Clean Lean 4 Alignment for `@lean-formal` (`Stage15LB.lean`)

Our `A1`–`A3` results integrate directly into `Stage15LB.lean` (`pos1_lean_formal.md` §3, `ShannonC7/` untouched):
- **Keep `AsymptoticPackingFamily` & `AsymptoticTorus7Family` (`Sub-Theorem B2`):** `lt_shannonCapacity_of_limsup_gt` cleanly formalizes genuine $d \to \infty$ asymptotic packing families (`subthm_C_asymp_limit` isolated as the single asymptotic `sorry`, with `Wave26 < Filter.limsup ...` ruling out all `O(d) * (7/3)^d` and `O(d ln d) * (7/4)^d` families from **A1**).
- **Optional `0-sorry` Catalytic Ceiling Lemma (`catalytic_c7_compl_ceiling`, `A2`):** The `7` cyclic triangles $T_t = \{t, t+2, t+4\} \pmod 7$ cover every vertex of $C_7^c$ exactly `3` times, giving the pure natural-number double-counting bound
  $$3^d \cdot \alpha\big(G \boxtimes (C_7^c)^{\boxtimes d}\big) \le 7^d \cdot \alpha(G),$$
  which certifies why `α((C_7 ⊠ C_7^c)^⊠d) = 7^d` recovers only `3^d ≤ α(C_7^⊠d)`.
