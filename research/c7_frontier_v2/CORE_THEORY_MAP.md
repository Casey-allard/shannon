# $\Theta(C_7)$ Core Theory Map (Compact Working Brain)

## 1. Exact Target & Ground Truth
- **Lean 4 Window:** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower.lean`, `LovaszC7.lean`); comp `2.036699207167477 <= Theta(C_7^c) <= 2.109916264`, `Theta(C_7 ⊠ C_7^c) = 7`.
- **Benchmarks:** `alpha(C_7^d) = 3, 10, 33, 108` (`108<=alpha_4<=112` C++/114 Lean); `d=5..8,20`: `367, 1109, 3686, 12127, 18184849857`; `alpha_{open-2}(T_7^d)=alpha(C_7^d)`.
- **Necessity Lock (`W32.3`):** Sound $\boxtimes$-submultiplicative UB `< 3.3176672074` with `Phi(C_5)=sqrt(5)` MUST place `Phi(C_7^c) in (2.109916264, sqrt(5)]`.
- **`R1` $C_5\to C_7$ & $>6$ Shift:** 4-fold lock at $n=7$: `(-1/7)=-1` (`C_7^c<=C_5`), $r_2\approx 2.247>1$ & $\lambda_3\approx -11.59$, 2-band opposite-sign cavity (`V1+V2`), Rauzy tile $\mathcal{R}_7$. Trig bifurcation flips **strictly at $n>6$** ($r_2>0$, $\lambda_1(L)<1$); $d=6$ triggers LB Korobov crash (`7^5+1` lost) & UB $D_{\mathrm{KL}}/d=0.01658<\eta_{\max}=0.01789$.

## 2. The 22 Deep Structural Walls (Do Not Re-Test Twins)
- **Wall 1 (Convex/Conic/Entanglement):** `⊠`-closed conic bounds (`Las_r^+`, `SEP`/`DPS`/`PPT`/`CCNR`, `NPA`, `O(N)`, shifted PSD, Clifford) collapse to $\vartheta$.
- **Wall 2 (Field-Linear/Rank/Wire):** `minrk_F`, `xi_C/H`, 3-tensor Haemers/partition rank, Crofton wire/tripod/leaf, sunflowers collapse to $\vartheta$ or `3.5`.
- **Wall 3 (Zerosumfree):** Nonnegative/tropical/Boolean semirings without signed cancellation collapse to `chi_bar` or `chi_bar_f`.
- **Wall 4 (Local/Viscous Jamming):** Local moves (`K<=64`) freeze at `delta=0`; dissipative `L_inf` jams at `0.8750`.
- **Wall 5 (Symmetric Quotient/1D-Gadget):** Fixed-point orbifolds, translation quotients, linear CRT, `O+C_5`/1D gadgets stall `<3.258839`.
- **Wall 6 (Positive-Gram Flatness):** Pruned Bernoulli + Gershgorin force `lim F^(inf)/d = ln vartheta`, `lim F^(2)/d = ln vartheta_2`.
- **Wall 7 (Indefinite `k`-Loop):** Smooth Krein `Tr((A^{⊗d}F)^k)` (`k>=3`) fails via 7-mode 3-waves / Muirhead Hessians.
- **Wall 8 (Farkas–Karp Holonomy):** Conservative flows saturate `r_k = 1-1/(14k+8)` (`0.875..0.98`; `8/8` `ref367` at `49/50`).
- **Wall 9 (Co-Graph Inversion):** `LB-T1` kills balanced `AC-6/8/10`; `K2/K5/K6/G_v^(4)` demand `>91.8%` $\vartheta$, locking `108/105/146`.
- **Wall 10 (Single-Lattice Isotropy):** Parseval (`||v_0||_2~2.111`) drops `d=6` Bragg stars `<1.85` (`B_6^*->1.39`), capping `K=2` SAT `<=1,091`.
- **Wall 11 (Rate/Flavor/Super-PSD):** Sub-exp Grassmann/DPP swamped (`p<<d*1.3057^d`); super-PSD `=vartheta`; Kraft `0.3646`, mod-7, Galois avg fail.
- **Wall 12 ($d=5$ Shared-$S_1$):** `baseR5` hits `S_1(I_W)=S_1(X)` (`|Stab|=40`); `cav2<=2`, 3-rep `UNSAT`, `Z_2` conservation `<=3.25861`; `367`-crystals lie on $B_5(\phi)$.
- **Wall 13 ($d=6..8$ Korobov/GPU):** `7^5+1=44*382` has no `d=6..8` twin; `7.6B+` GPU `XOR+POPCOUNT`+$E_8$ hits `1,102/3,670/12,111`.
- **Wall 14 (Fubini $M(3/7)^d$/Sinc):** $\mathbb{E}[\sum p_1]=M(3/7)^d$ (`1.397^d`); sinc$^2$ `1.91x` damps `±3`, closing `15k` Mahler, LLL, 9D Borsuk, `d=9,12`.
- **Wall 15 (Real-Matrix, `minrk>=3.5^d`, `D2`, `B3`):** No $\otimes$-closed $\mathcal{K}\subseteq\mathrm{COP}$ beats $\vartheta$; `minrk_F>=3.5^d` (`∀d,F`); `D2` vacuous; `B3` decays `2.8x/dim`.
- **Wall 16 (10D Hole-$\vartheta$/`E0K3`/BPZ):** `27.3M`-ep ILS & `20B` BPZ lock `134,753`; `k<=107` holes $\vartheta=\alpha$; `E0K3` $\vartheta=367$; `|K|<=4` `<=134,811`.
- **Wall 17 (Stage 7 BPZ/`HE0`/Pisot):** `m=63` `ub=135,080`, `alpha(H_705)=367`, `1.28e9` BPZ=`baseR5`; `7.65e9` `HE0`=`134,689`; `Poisson` gives `Var(P1)<=0.7659^d->0`.
- **Wall 18 (Stage 8 `T_c`/Bernoulli/`d=6`):** `T_c` SOS breaks `d>=2`, `c_crit(d)` `0.615->0.5950*`, `C_7^c` fails `W32.3`; spatial Bernoulli `Var<=0.7659^d->0` & 2-slice LP=`10.50`; `2.13e9` `d=6`=`1,109`, `6.84e8` cold 5D=`3.257866`.
- **Wall 19 (Stage 10 `UB-2`):** 32 Stage 1 no-go classes; bounded-$k$ `COP_0`=`vartheta`; Schur–Weyl+Bukh–Cox closes ALL tight/non-tight clique $m$-tensor CVZ (`Phi_theta>=2.5/3.5`); `9/4` `thm:extension` circular; `Phi_OL`/`Phi_A` fail.
- **Wall 20 (Stage 10 `UB-1` `H1–H4`/Quotients):** `H1–H3`=`vartheta^d`; `H4+marg` $d=4$ `3.3020>3.295` (`3.53x` gap decay); `Psi_HC`; 2-arc `10.50` (`L=4,6`); Period-7 orbit `35.0` ($d=3$); 2D-plaquette+`WH-2` `=\vartheta^4` ($d=4$).
- **Wall 21 (Stage 10 `UB-1` Bispectral/`H(X|Y)`/MP):** `99.95–99.98%` bispectral phase cancellation (`R_constr~0.35^d`, `act_E=O(1)`); `H(X|Y)` & Eq.4 tautological with $\eta_d$; 2D-rect $(\Sigma,\mathbf{S})$ matches Bernoulli MP bulk.
- **Wall 22 (Stage 10 `LB`):** $\mathcal{W}_{7,1}$ (`6,300`); `TCAP_6` (`664–720`); `KQC_{6,K}` ($\vartheta\le 686$); `Cl(0,6) 3+3` (`1195.4<1198`); `Vec16` `F`-loss (`3.25844`); non-`H_705` 5D `Rank1B` (`182B` FFT+`1.02e10` GPU `=3.257911`, `134,698`); `±3 Cl(0,6)` `10.7–11.1 TOPS` `d=6,7` (`1,037/3,362`).

## 3. Post-Stage 10 Doors (`Walls 1–22` Seal Else)
- **UB-1:** Non-quotiented odd-7-cycle holonomy coupled directly to exact $\{0,1\}$ $(\sigma, S=B_d\sigma)$ idempotence (continuous $p^*$ fails `{0,1}` defect `0.211->0.462` at $d=4\to 5$).
- **UB-2:** Abstract `[GAP-UB2]` dual corner in $\mathrm{STAB}^\circ \setminus \mathrm{TH}$ (non-conic, non-tensor-rank, $\boxtimes$-submult passing `W32.3`).
- **LB:** Constructive algebraic non-lattice prime-$d\ge 7$ ($d\ge 8..13$) codes or multi-letter catalysis inside `H_705`.

## 4. Refs & Rules
- **Refs (RO):** OpenAI (`/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/`): `Euclidean-geometry-*`, `nine-dimensional-Borsuk-*`, `shifted-matching-psd`, `087`, `351`; SpiralCore: `uor-codex/.../spiralcore.md`, `spiralcore-.../references/`.
- **Rules:** RO: `ShannonC7/`, `paper/`, `arxiv_paper_c7_lower/`, `/mnt/nvme2tb/`, `THEORY_LEDGER.md`. Zero `/tmp`. Check `DEAD_ENDS_REGISTRY.md`+`^theorem `. Bit-sliced `XOR+POPCOUNT` mod `Z/256Z`+`E_8`/Icosian/`Cl(0,6)`. Lean for breakthroughs only.
