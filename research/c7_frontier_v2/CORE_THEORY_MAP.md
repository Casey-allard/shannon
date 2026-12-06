# $\Theta(C_7)$ Core Theory Map (Compact Working Brain)

## 1. Exact Target & Ground Truth
- **Lean 4 Window:** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower.lean`, `LovaszC7.lean`); comp `2.036699207167477 <= Theta(C_7^c) <= 2.109916264`, `Theta(C_7 ⊠ C_7^c) = 7`.
- **Benchmarks:** `alpha(C_7^d) = 3, 10, 33, 108` (`<=112` C++/114 Lean); `d=5..8,20`: `367, 1109, 3686, 12127, 18184849857`; `alpha_{open-2}(T_7^d)=alpha(C_7^d)`.
- **Necessity Lock (`W32.3`):** Sound $\boxtimes$-submult UB `< 3.3176672074` with `Phi(C_5)=sqrt(5)` MUST place `Phi(C_7^c) in (2.109916264, sqrt(5)]`.
- **`R1` $C_5\to C_7$ & $>6$ Shift:** 4-fold lock at $n=7$: `(-1/7)=-1` (`C_7^c<=C_5`), $r_2\approx 2.247>1$ & $\lambda_3\approx -11.59$, 2-band opposite cavity, Rauzy $\mathcal{R}_7$. Trig flip at $n>6$; $d=6$ triggers LB Korobov crash & UB $D_{\mathrm{KL}}/d=0.0152<\eta_{\max}=0.01789$.

## 2. The 26 Deep Structural Walls (Do Not Re-Test Twins)
- **Wall 1 (Conic/Entanglement):** `⊠`-closed cones (`Las_r^+`, `SEP`/`DPS`/`PPT`/`CCNR`, `NPA`, `O(N)`, shifted PSD, Clifford) collapse to $\vartheta$.
- **Wall 2 (Linear Rank/Wire):** `minrk_F`, `xi_C/H`, 3-tensor Haemers/partition/Crofton/leaf/sunflower collapse to $\vartheta$ or `3.5`.
- **Wall 3 (Zerosumfree):** Nonneg/tropical/Boolean semirings without signed cancellation collapse to `chi_bar` or `chi_bar_f`.
- **Wall 4 (Local Jamming):** Local moves (`K<=64`) freeze at `delta=0`; dissipative `L_inf` jams at `0.8750`.
- **Wall 5 (Quotient/1D):** Fixed orbifolds, translation quotients, linear CRT, `O+C_5`/1D gadgets stall `<3.258839`.
- **Wall 6 (Gram Flatness):** Pruned Bernoulli + Gershgorin force `lim F^(inf)/d = ln vartheta`, `lim F^(2)/d = ln vartheta_2`.
- **Wall 7 (`k`-Loop):** Smooth Krein `Tr((A^{⊗d}F)^k)` (`k>=3`) fails via 7-mode 3-waves / Muirhead Hessians.
- **Wall 8 (Farkas–Karp):** Conservative flows saturate `r_k = 1-1/(14k+8)` (`0.875..0.98`; `8/8` `ref367` at `49/50`).
- **Wall 9 (Co-Graph):** `LB-T1` kills balanced `AC-6/8/10`; `K2/K5/K6/G_v^(4)` demand `>91.8%` $\vartheta$, locking `108/105/146`.
- **Wall 10 (Lattice Isotropy):** Parseval (`||v_0||_2~2.111`) drops `d=6` Bragg stars `<1.85` (`B_6^*->1.39`), capping `K=2 <= 1,091`.
- **Wall 11 (Rate/Flavor):** Sub-exp Grassmann/DPP swamped (`p<<d*1.3057^d`); super-PSD `=vartheta`; Kraft `0.3646`, mod-7, Galois avg fail.
- **Wall 12 ($d=5$ Shared-$S_1$):** `baseR5` `S_1(I_W)=S_1(X)` (`|Stab|=40`); `cav2<=2`, 3-rep `UNSAT`, `Z_2<=3.25861`; `367`-crystals on $B_5(\phi)$.
- **Wall 13 ($d=6..8$ Korobov):** `7^5+1=44*382` lacks `d=6..8` twin; `7.6B+` GPU `XOR+POPCOUNT`+$E_8$ hits `1,102/3,670/12,111`.
- **Wall 14 (Fubini/Sinc):** $\mathbb{E}[\sum p_1]=M(3/7)^d$ (`1.397^d`); sinc$^2$ `1.91x` damps `±3`, closing `15k` Mahler, LLL, 9D Borsuk, `d=9,12`.
- **Wall 15 (`minrk>=3.5^d`):** No $\otimes$-closed $\mathcal{K}\subseteq\mathrm{COP}$ beats $\vartheta$; `minrk_F>=3.5^d` (`∀d,F`); `D2` vacuous; `B3` decays `2.8x/dim`.
- **Wall 16 (10D Hole-$\vartheta$/`E0K3`):** `27.3M`-ep ILS & `20B` BPZ lock `134,753`; `k<=107` holes $\vartheta=\alpha$; `E0K3` $\vartheta=367$; `|K|<=4 <= 134,811`.
- **Wall 17 (S7 BPZ/`HE0`):** `m=63` `ub=135,080`, `alpha(H_705)=367`, `1.28e9` BPZ=`baseR5`; `7.65e9` `HE0`=`134,689`; `Var(P1)<=0.7659^d`.
- **Wall 18 (S8 `T_c`/`d=6`):** `T_c` SOS breaks `d>=2` (`0.615->0.5950*`), `C_7^c` fails `W32.3`; Bernoulli `Var->0`, 2-slice `10.50`; `2.13e9` `d=6`=`1,109`.
- **Wall 19 (S10 `UB-2`):** 32 S1 no-gos; `COP_0`=`vartheta`; Schur–Weyl+Bukh–Cox closes clique $m$-tensor CVZ (`>=2.5/3.5`); `9/4` circular.
- **Wall 20 (S10 Quotients):** `H1–H3`=`vartheta^d`; `H4+marg` `3.3020`; `Psi_HC`; 2-arc `10.50`; Period-7 `35.0`; 2D-plaq+`WH-2` `=\vartheta^4`.
- **Wall 21 (S10 Bispectral/MP):** `99.95–99.98%` phase cancellation; `H(X|Y)` tautological; 2D-rect matches MP bulk (`M1` defect `0.156->0.189`).
- **Wall 22 (S10 `LB`):** $\mathcal{W}_{7,1}$ (`6,300`); `TCAP_6` (`664–720`); `KQC` ($\vartheta\le 686$); `Cl(0,6)` `1195.4`; `Vec16` `3.25844`; non-`H_705` `3.25791`; `±3 Cl(0,6)` `1,037/3,362`.
- **Wall 23 (S11 `UB/LB`):** `UB-1` `E1≡E2≡E3←E4` (`M1`, `Trap 1/2`, $\prod W\equiv+1$, $S_{\mathrm{Ts}}$, `|Nm|>=1`); `UB-2` $\mathrm{GR}_m\ge 3.5^d$, `AR`, EG, `Vrana–Sion`, `Loz`, Comp-Sac; `LB` `S3b->3.25882679`, `.O`/`C_5+1` cap `1.1265·367^{68}`, `GLC`/`MAQ`.
- **Wall 24 (S11 S3 `LB`):** `S1-A1` (`q=3..6`, `449`w), `S1-A2` `Sep18` (`3.258946`, `Subst` `816`p), `S1-B*` (`J_{20..45}` `OPT`, `4k`+`13.8k`), `1.2e9` `k<=6`+`U_X`=`baseR5`; `d=6,7` `±3 Cl(0,6)`=`1,109/3,686`.
- **Wall 25 (S12 Quad):** Copy-Lemma/$\overline{\Gamma^*}\to 3.5$, deg-$\ge 2$/Pfaffian/$\underline{R}\ge 3.5^d$, IS-3/$I_5$, SR; 4D washout `d>=7`, Galois `{1,2,3}`-hyp ($f_{012}=0$ at $7^{d-1}$); $\lambda_{\pm 3}=0$ Parseval `1D+2D` (`32.8%/45%`), $|L|\vartheta(Q_L)=\vartheta^d$; MD `det=10` ($2.10$) Moiré/`hw<=3` glass; A2 `1,092/3,479/11,319`; `d=4` `#206` Per-2 & `Case III` `F_1+s16` UNSAT.
- **Wall 26 (S13 Blackboard):** `UB-2` strict-$P_e=0$ `Gamma_4^*`, `Cl(C_7^c)~=S^1`/2-simplices, $\ell_p$($p\neq 2$)/Orlicz/B_mu, Fine `E1-3A`, $\alpha^*(C_7^2)=10$, `Q3+K_{2^d}` breaks $C_5^3$/`W32.3`; `UB-1` $\Theta_{\mathbb{Z}}\ge 29^{1/4}+1=3.3206>\vartheta$, $L(d)$-Weil/theta lifts, unsigned $L_4$, $n_3\le 1$ waves (`122`), `n3<=2` `0.5447^d`; `LB` real $m$-OGP, $h=o(d/\ln d)$, `circ7m 2`/Behrend $R_2$/shifted `d=6,7` LNS (`0` chosen), `C_7` Clique-Port (`b>=2,787`).

## 3. Post-Stage 13 Frontier (`Walls 1–26` Seal Else)
- **`UB` (`Sub-Thm C` open) PARKED; `LB` Gate 1 pruned:** Rigid `d=10` `G310` hit `K=302` (`103,586`, `maxF/M=0.731`); only `Sub-Thm C` (`0.5447^d` + `0.9479^d`), `[GAP-UB2]`, OR Gate 2 `G310` `H-C1` (`K>=398`) remain.

## 4. Refs & Rules
- **Refs (RO):** OpenAI (`/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/`); SpiralCore (`uor-codex/.../spiralcore.md`, `spiralcore-.../references/`).
- **Rules:** RO: `ShannonC7/`, `paper/`, `arxiv_paper_c7_lower/`, `/mnt/nvme2tb/`, `THEORY_LEDGER.md`, `research/stage10/`. Zero `/tmp`. Check `DEAD_ENDS_REGISTRY.md`+`^theorem `. Bit-sliced `XOR+POPCOUNT` mod `Z/256Z`.
