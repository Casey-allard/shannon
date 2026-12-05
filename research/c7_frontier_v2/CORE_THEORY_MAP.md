# $\Theta(C_7)$ Core Theory Map (Compact Working Brain)

## 1. Exact Target & Ground Truth
- **Certified Lean 4 Window:** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower.lean`, `LovaszC7.lean`); complement `2.036699207167477 <= Theta(C_7^c) <= 2.109916264`, with `Theta(C_7 ⊠ C_7^c) = 7`.
- **Benchmarks:** `alpha(C_7^d) = 3, 10, 33, 108` (`108 <= alpha(C_7^4) <= 112` C++ / `<= 114` Lean); Lean `d=5..8,20`: `367, 1109, 3686, 12127, 18184849857`; exact `alpha_{open-2}(T_7^d) = alpha(C_7^{⊠ d})` (`∀ d>=1`).
- **Necessity Lock (`W32.3`):** Sound multiplicative UB beating `3.3176672074` MUST preserve `Theta(C_5)=sqrt(5)` AND place `Phi(C_7^c) in (2.109916264, sqrt(5)]`.

## 2. The 18 Deep Structural Walls (Do Not Re-Test Twins)
- **Wall 1 (Convex/Conic/Entanglement Collapse):** `⊠`-closed conic relaxations (`Las_r^+`, `SEP`/`DPS-inf`/`PPT`/`CCNR`, `NPA`, `O(N)`, shifted PSD, Clifford) leak or collapse to `vartheta(C_7)`.
- **Wall 2 (Field-Linear/Rank/Wire Collapse):** `minrk_F`, `xi_C/H`, 3-tensor Haemers/partition rank, Crofton wire/tripod/leaf, `r`-way sunflowers collapse to `vartheta(C_7)` or `chi_bar_f=3.5`.
- **Wall 3 (Zerosumfree Collapse):** Nonnegative/tropical/Boolean semirings without signed/complex cancellation collapse to `chi_bar` or `chi_bar_f`.
- **Wall 4 (Local-Cavity & Viscous-Flow Jamming):** Local moves (`K<=64`) freeze at `delta=0`; dissipative `L_inf` descent jams at `(1,4) => 0.8750`.
- **Wall 5 (Symmetric Quotient & 1D-Gadget Ceiling):** Fixed-point orbifolds, translation quotients, linear CRT subgroups, and `O+C_5`/1D gadgets stall below `3.258839`.
- **Wall 6 (Positive-Gram Exponential-Flatness):** Pruned Bernoulli clouds + Gershgorin force `lim F_d^{(inf)}/d = ln vartheta` and `lim F_d^{(2)}/d = ln vartheta_2` (`4.3318`) for sub-exp `lambda`.
- **Wall 7 (Indefinite `k`-Loop Simplex Instability):** Smooth Krein `Tr((A_gamma^{⊗ d} F)^k)` (`k>=3`) on continuous `Delta` fails via 7-mode 3-waves or Muirhead Hessian instability.
- **Wall 8 (Farkas–Karp Quantized Holonomy Rigidity):** Conservative flows saturate `r_k = 1 - 1/(14k+8)` (`0.8750..0.9800`; `8/8` `ref367` holes at `49/50`) at `Theta(N)` surgeries.
- **Wall 9 (Co-Graph Efficiency Inversion):** `LB-T1` kills balanced `AC-6/8/10`; surviving co-graphs (`K2`, `G_v^(4)`, `K5`, `K6`) demand `91.8%–95.85%` of `vartheta` (`> ref367` `91.31%`), locking at `108`/`105`/`146`.
- **Wall 10 (Single-Lattice Isotropy):** Parseval pins `||v_0||_2 ~ 2.111` (`LB-W2`), dropping irreducible `d=6` Bragg stars below `1.85` (`B_6^* -> 1.3933`) and capping `K=2` SAT at `<= 1,091 << 1,198`.
- **Wall 11 (Rate/Flavor/Super-PSD):** Sub-exp-`p` Grassmann/DPP swamped unless `p >> d(1.3057)^d` (`F-UB0`); `⊗`-closed super-PSD/`095` cones collapse to `vartheta`; Shannon `(1/d)ln(vartheta^d/|I|) = (1/d)D_KL + (0.309771-(1/d)H(X|Y))` kills Kraft (`0.3646`), mod-7 `(3/7)^d`, Galois averaging.
- **Wall 12 ($d=5$ Shadow, Shared-$S_1$, $\mathbb{Z}_2$ Seal):** `baseR5` uniquely hits `S_1(I_W)=S_1(X)` (`|Stab|=40`); $d=5$ cavities `>=106` v/port & `5.31`-cover (`cav2<=2`, 3-replica CP-SAT `INFEASIBLE`, $q=3$ $D_2\in[39,53]\gg b$); $\Gamma_{\text{5comp}}$ loses under conservation (`<=3.25861`); `367`-crystals lie on $B_5(\phi)$ (`5.27B` GPU ops keep `alpha_5=367`).
- **Wall 13 ($d=6..8$ Korobov & Superfluid):** $B_5$'s `7^5+1=44*382` resonance (`sum_p=0.1725`) has no $d\in\{6..8\}$ 1/2-coset twin (`sum_p>=1.014`, `2.05s`); `7.6B+` RTX 4090 `XOR+POPCOUNT`+$E_8$/Icosian (`14.15 TOPS`) hits `1,102/3,670/12,111 << 1,198/3,904/12,721`.
- **Wall 14 (Fubini $M(3/7)^d$ & Sinc):** Random-shift $\mathbb{E}[\sum p_1]=M(3/7)^d$ (`1.397^d`); sinc$^2$ damps `+-3` `1.91x`, closing `15k` Mahler, LLL cyclotomics, 9D Borsuk, `d=9,12`.
- **Wall 15 (Real-Matrix, `minrk>=3.5^d`, `D2`, `B3`):** No $\otimes$-closed $\mathcal{K}\subseteq\mathrm{COP}$ beats $\vartheta$ (`Thm 1`); Bukh–Cox closes `minrk_F(C7^d)>=3.5^d` (`∀d,F`); `D2` `WH-3` vacuous (`86.8%` `MeanDef`); `B3(1..3)=3, 10.26, 35.13` collapses `2.8x/dim`.
- **Wall 16 (10D Hole-$\vartheta$, `E0K3` & BPZ):** `27.3M`-ep ILS & `20B`-move BPZ lock at `134,753`; `ref367` holes (`k<=107`) $\vartheta(H)=\alpha(H)$; `E0K3` $\vartheta=367$; `|K|<=4` & shifted `B_5` `<=134,811`.
- **Wall 17 (Stage 7: BPZ, `HE0`, Pointwise Pisot):** `m=63` `q2` `ub=135,080`, `alpha(H_705)=367`, `1.28e9` joint BPZ=`baseR5`; `7.65e9` `HE0`=`134,689`; `Poisson((vartheta/7)^d C(d,k)2^k)` forces `Var(P1)<=0.7659^d -> 0` ($D_{\mathrm{KL}}/d,D_2/d \to 0$).
- **Wall 18 (Stage 8: Clique Tensors, Spatial Bernoulli, `d=6`/Cold):** `T_c` deg-6 SOS fails `d>=2` (`C_5` `0.70`->`I_5`), `C_7` `c_crit(d)` drifts `0.615->0.6015->0.5950*` (`c_theta=0.5753`, `c_Hess=0.6235`) & `C_7^c` fails `W32.3`; shared-vertex Bernoulli (`E_dir/(2Var)=0.3132`) still gives `Var(P1)<=0.7659^d->0` & `d=2` slice LP=`10.50` (`3.5^{1/d}\Theta^{(d-1)/d}`); `2.13e9` `d=6` (`Pow6Lower`) locks `1,109` & `6.84e8` cold `5D` locks `3.257866`.

## 3. Post-Stage 8 Doors (`Walls 1–18` Seal Else)
- **UB-1:** Global **hard-core** non-adjacency + odd-cycle coupling in $\mathbb{Z}_7^d$ (beyond spatial Bernoulli / slice LPs).
- **UB-2:** Non-linear, non-matrix, non-clique-poly $\Phi\in\Delta(\mathcal{G})$ (`Phi(C5)=sqrt(5)`, `Phi(C7^c)<=sqrt(5)`, `Phi(C7)<vartheta`).
- **LB:** Algebraic non-lattice $d>=6$ (`1,198/3,904`) or co-designed high-port $(B,N,A)$ cores outside `H_705`.

## 4. Refs & Rules
- **Refs (RO):** OpenAI (`/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/`): `Euclidean-geometry-*`, `nine-dimensional-Borsuk-*`, `shifted-matching-psd`, `087`, `351`; SpiralCore: `uor-codex/.../spiralcore.md`, `spiralcore-.../references/`.
- **Rules:** RO: `ShannonC7/`, `paper/`, `arxiv_paper_c7_lower/`, `/mnt/nvme2tb/`, `THEORY_LEDGER.md`. Zero `/tmp`. Check `DEAD_ENDS_REGISTRY.md`+`^theorem `. Bit-sliced `XOR+POPCOUNT` mod `Z/256Z`+`E_8`/Icosian/`Cl(0,6)`. Lean for breakthroughs only.
