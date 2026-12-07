# $\Theta(C_7)$ Core Theory Map (Compact Working Brain)

## 1. Exact Target & Ground Truth
- **Lean 4 Window:** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower.lean`, `LovaszC7.lean`); comp `2.036699207167477 <= Theta(C_7^c) <= 2.109916264`, `Theta(C_7 ⊠ C_7^c) = 7`.
- **Benchmarks:** `alpha(C_7^d) = 3, 10, 33, 108` (`<=112` C++/114 Lean); `d=5..8,20`: `367, 1109, 3686, 12127, 18184849857`; `alpha_{open-2}(T_7^d)=alpha(C_7^d)`.
- **Necessity Lock (`W32.3`):** Sound $\boxtimes$-submult UB `< 3.3176672074` with `Phi(C_5)=sqrt(5)` MUST place `Phi(C_7^c) in (2.109916264, sqrt(5)]`.
- **`R1` $C_5\to C_7$ & $>6$ Shift:** 4-fold lock at $n=7$: `(-1/7)=-1` (`C_7^c<=C_5`), $r_2\approx 2.247>1$ & $\lambda_3\approx -11.59$, 2-band opposite cavity, Rauzy $\mathcal{R}_7$. Trig flip at $n>6$; $d=6$ triggers LB Korobov crash & UB $D_{\mathrm{KL}}/d=0.0152<\eta_{\max}=0.01789$.

## 2. The 32 Deep Structural Walls (Do Not Re-Test Twins)
- **W1 (Conic):** `⊠`-closed cones (`Las_r^+`, `SEP/DPS/PPT/CCNR`, `NPA`, `O(N)`, shifted PSD, Clifford) -> `ϑ`.
- **W2 (Rank/Wire):** `minrk_F`, `xi_C/H`, 3-tensor Haemers/partition/Crofton/leaf/sunflower -> `ϑ` or `3.5`.
- **W3 (Zerosumfree):** Nonneg/tropical/Boolean semirings (no signed cancellation) -> `chi_bar`/`chi_bar_f`.
- **W4 (Local Jamming):** Local moves (`K<=64`) freeze (`delta=0`); dissipative `L_inf` jams `0.8750`.
- **W5 (Quotient/1D):** Fixed orbifolds, trans quotients, linear CRT, `O+C_5`/1D stall `<3.258839`.
- **W6 (Gram Flatness):** Pruned Bernoulli + Gershgorin -> `lim F^(inf)/d=ln ϑ`, `F^(2)/d=ln ϑ_2`.
- **W7 (`k`-Loop):** Smooth Krein `Tr((A^{⊗d}F)^k)` (`k>=3`) fails via 7-mode 3-waves / Muirhead.
- **W8 (Farkas–Karp):** Conservative flows saturate `r_k=1-1/(14k+8)` (`8/8 ref367` at `49/50`).
- **W9 (Co-Graph):** `LB-T1` kills balanced `AC-6/8/10`; `K2/K5/K6/G_v^(4)` demand `>91.8% ϑ` (`108/105/146`).
- **W10 (Lattice):** Parseval (`||v_0||_2~2.11`) drops `d=6` Bragg `<1.85` (`B_6^*->1.39`), `K=2<=1,091`.
- **W11 (Rate/Flavor):** Sub-exp Grassmann/DPP (`p<<d*1.306^d`); super-PSD=`ϑ`; Kraft `0.3646`, mod-7, Galois.
- **W12 ($d=5$ Shared-$S_1$):** `baseR5` `S_1(I_W)=S_1(X)` (`|Stab|=40`); `cav2<=2`, 3-rep UNSAT, `Z_2<=3.25861`, `367`.
- **W13 ($d=6..8$ Korobov):** `7^5+1=44*382` lacks `d=6..8`; GPU `XOR+POPCOUNT`+$E_8$ hits `1102/3670/12111`.
- **W14 (Fubini/Sinc):** `E[sum p_1]=M(3/7)^d` (`1.397^d`); sinc^2 `1.91x` damps `±3`; `15k` Mahler/LLL/9D Borsuk.
- **W15 (`minrk>=3.5^d`):** `⊠`-closed `K<=COP` -> `ϑ`; `minrk_F>=3.5^d`; `D2` vacuous; `B3` `2.8x/dim`.
- **W16 (10D Hole/`E0K3`):** `27.3M`-ep ILS/`20B` BPZ `134,753`; `k<=107` `ϑ=α`; `E0K3` `367`; `|K|<=4<=134,811`.
- **W17 (S7 BPZ/`HE0`):** `m=63` `ub=135,080`, `H_705=367`, `1.28e9`=`baseR5`; `HE0=134,689`; `Var(P1)<=0.7659^d`.
- **W18 (S8 `T_c`/`d=6`):** `T_c` SOS breaks `d>=2`/W32.3; Bern `Var->0`, 2-slice `10.50`; `2.13e9` `d=6=1,109`.
- **W19 (S10 `UB-2`):** 32 S1 no-gos; `COP_0=ϑ`; Schur-Weyl+Bukh-Cox closes clique $m$-tensor CVZ (`>=2.5/3.5`); `9/4`.
- **W20 (S10 Quotients):** `H1–H3=ϑ^d`; `H4+marg` `3.3020`; `Psi_HC`; 2-arc `10.50`; Period-7 `35.0`; 2D-plaq+`WH-2`.
- **W21 (S10 MP):** `99.95–99.98%` phase cancellation; `H(X|Y)` tautological; 2D-rect matches MP bulk.
- **W22 (S10 `LB`):** `W_{7,1}` (`6,300`); `TCAP_6` (`664–720`); `KQC` (`<=686`); `Cl(0,6)` `1195.4`; `Vec16`; `±3` `1037/3362`.
- **W23 (S11):** `UB-1` `E1≡E2≡E3←E4`; `UB-2` `GR_m>=3.5^d`, `AR`, EG, `Vrana-Sion`, `Loz`; `LB` `S3b->3.2588268`, `.O`, `GLC/MAQ`.
- **W24 (S11 `LB`):** `S1-A1/A2` `Sep18`/`Subst`, `S1-B*` `OPT`, `1.2e9`+`U_X`=`baseR5`; `d=6,7 ±3 Cl(0,6)=1109/3686`.
- **W25 (S12):** Copy/`Gamma*->3.5`, deg>=2/`R>=3.5^d`, IS-3/SR; 4D washout; `λ_±3=0`, `|L|ϑ(Q_L)=ϑ^d`; MD `det=10`/`hw<=3`; `1092/3479/11319`; `#206`/`CaseIII`.
- **W26 (S13):** `Gamma_4^*/l_p/Fine/α*=10/Q3+K8`; `Theta_Z>=3.3206`, `L(d)`-Weil, `L_4`, `n3<=2` `0.5447^d`; $m$-OGP, `d=6..10`, `H-C1`.
- **W27 (S14):** `UB` `1A`/Void/Starling/`{0,±2}^d`/`O(d) Las_m` (`3.3247^d`); `LB` `Rauzy7`/`[12..13]` (`[10,6]+[3,2]<=0.7755`).
- **W28 (S15):** `UB-1` `T_ρ`/LSI/PFR/`U^3` fail `p=(0.7,0.1^3)+{±3}^d`; `UB-2` `Thm A1/B3`; `LB` `Z_49`/Fiber/`SL(2,7)`/nibble/`[18,23]`.
- **W29 (S16):** `UB` Cubic-Skew (`TTT=0`), `H_box_def`, `B_df<=1`, `α(C_7^3)=33` (`min_odd=21`), `C_7^4` `115.5/112`; `LB` `1109/3686/12111`+`Sep18`.
- **W30 (S17):** `2^dM` (`α<u_1`) Proj-Bern `d_peak=11` (`0.9717^d->0`), `D_opt` `1.005`, Parry `GCLP`, `Λ_brick`, flat `U(1)`, `S_m`/`C_5^2xC_{4,6}`, Bethe/Kikuchi`<0`, `d=6` cyc`<=1077`.
- **W31 (S18):** `31A` `P6` kills `P_+/E_{u1}` (`0.9066`); `31B` `T_{β7}≡T_{cHess}`, `SA3=0.928`, `α_*` `3.3138`, 1-graph/frac/meas `C2'` (`C_5^2=7`, `S^2`-rib), `K_{1,8/9/17}` break `p1/P5/P4`; `31C` LogGauss `2.434`, BP `1.75`, `GL2`, `HNF31`, disloc/coset; `31D` `LB-1` (`308<333`), Cayley/perf/`k<=2 VT_C5` `3.2076`.
- **W32 (S19):** `32` `C2'` `svc<=χ-1`, flat `R((t))->ϑ`, `49x10` Schur (`1.25M/5.57M`), `d<=4` phase (`>=0.309`); `32B` `C1''` `Thm B5` `COP->Θ_cat<=ϑ`, Iso VII, `D10A` 100% dom (`97.96%` 0s); `32C` `vt_equiv`, `C7^c×C7^2=21` (`<=3865`), `T_{5,2}=3.2141`/`H_8=3.2136`, `baseR5×H6=367.37`, `Z_4^d` `74.57`.

## 3. Post-Stage 19 Frontier (`Walls 1–32`, Stage 20 Reset)
- **Survivors Closed (`Stage19C2.lean` `0 sorry`, `85/85` audit):** Stage 20 (`STAGE19_RESET_BRIEF.md`): `S20-UB1` transverse/min-face dist (breaks `G↔G^c`); `S20-UB2` char-7 Nullstellensatz (`(x_i-y_i)^2∈{2,4}`) + `NCBC` check; `S20-LB1` intrinsic `d∈{6,7,8,10}` non-`baseR5` `Realisation`; `S20-LB2` Keevash/PDA; `S20-DIAG` `Θ(C_7^c)` & `α(C_7^4)<=111`.

## 4. Refs & Rules
- **Refs (RO):** OpenAI (`/mnt/nvme2tb/.../openai-math/`); SpiralCore (`uor-codex/.../spiralcore.md`).
- **Rules:** RO: `ShannonC7/`, `paper/`, `arxiv_paper_c7_lower/`, `/mnt/nvme2tb/`, `THEORY_LEDGER.md`, `research/stage10..19/`. Zero `/tmp`. Check `DEAD_ENDS_REGISTRY.md`+`^theorem `. Bit-sliced `XOR+POPCOUNT mod Z/256Z`.
