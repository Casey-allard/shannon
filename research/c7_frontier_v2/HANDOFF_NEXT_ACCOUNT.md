# Cross-Account Continuity Handoff: $\Theta(C_7)$ Discovery Lab (`c7_frontier_v2`)

**Last Updated:** 2026-12-05 (End of Stage 6, Published to GitHub `Casey-allard/shannon`)  
**Certified Lean 4 Bounds (Unchanged):** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`ShannonC7/Wave25Lower.lean`, `LovaszC7.lean`); complement `2.036699207167477 <= Theta(C_7^c) <= 2.109916264`; `Theta(C_7 ⊠ C_7^c) = 7`.  
**Best Known Finite Independent Sets (`C_7^{\boxtimes d}`):** `d=1..5`: `3, 10, 33, 108, 367`; `d=10`: `134,753` (`C2_S3B`, needs `>= 135,092` to beat `Wave25`); `d=15`: `49,496,015` (needs `>= 49,652,823`).

---

## 1. Compact Knowledge State (16 Sealed Structural Walls — Do Not Re-Test Twins!)

Load [CORE_THEORY_MAP.md](CORE_THEORY_MAP.md) (`<= 120` lines / `<= 6 KB`) directly as the next agent's compact working brain. Every approach inside Walls 1–16 has already been **mathematically closed or exhaustively refuted**:

- **Walls 1–5 (Classical Eras):** Convex/conic/entanglement relaxations (`Las_r^+`, `PPT`, `SEP`, `NPA`, shifted PSD) -> $\vartheta$; field-linear/rank/wire/sunflowers (`minrk_F`, `xi_f`, partition/slice rank) -> $\vartheta$ or `3.5`; zerosumfree semirings -> `3.5`; local moves (`K<=64`) / viscous flows freeze; fixed quotients / 1D gadgets stall `< 3.258839`.
- **Walls 6–11 (Seminars 1–3 & Stages 3–4):** Continuous positive-Gram exponential-flatness; indefinite $k$-loop Krein on $\Delta$; Farkas–Karp holonomy (`49/50`); co-graph efficiency inversion (`AC-6/8/10`, `K2/K5/K6`); single-lattice $L_2$-isotropy (`d=6 <= 1,091`); `UB-1` sub-exp Grassmann entropy swamping (`F-UB0`), `⊗`-closed convex super-PSD collapse (`UB-AC3`), single-vertex Kraft `0.3646 > 0.3098` (`UB-SR1`).
- **Walls 12–13 (Stage 5):** Complete $C_7^{\boxtimes 5}$ `ref367`/`baseR5` port, cavity (`>=106` v/port, `cav2<=2`), $q=3$ binary rounding, and $\mathbb{Z}_2$-gauge conservation seal (`5.27B` RTX 4090 ops keep `alpha(C_7^5)=367`, though discovering non-isomorphic `367` crystals `C367_B`, `phiB_K3_maxH3`, `WIT_CAL5` on the continuous $B_5(\phi)$ Bragg torus); $d=6..8$ Korobov/2-coset & `14.15 TOPS` unconstrained GPU slab ceiling (`1,102 / 3,670 / 12,111`).
- **Wall 14 (Stage 6 Phase 1 — Fubini $M(3/7)^d$ & Poisson Sinc-Damping):** Random continuous phase averaging gives $\mathbb{E}_\delta[\sum p_1] = M(3/7)^d$ (`1.39665^d = 21.91` at `d=9`, `30.50` at `d=10`) while trapezoid $\operatorname{sinc}^2$ damps $\widehat{p_1}(\pm 3)$ by `1.91x`, closing `15,048` $\mathcal{Z}_3$-Mahler polys, LLL $\mathbb{Q}(\cos 2\pi/19, 2\pi/23)$, 9D Borsuk $D_4/F_4/H_4$, and rank-1 `d=9,12` lattices (`min sum_p >= 1.4664..37.89`).
- **Wall 15 (Stage 6 Option A — Real-Matrix Closure, `minrk >= 3.5^d`, Pure-`D2` & `B3` Collapse):**
  - `Theorem 1`: NO $\otimes$-closed real matrix family $\mathcal{K}_n \subseteq \mathrm{COP}_n$ (even non-convex!) beats $\vartheta$ (`P_2`-amplification dichotomy: $\ge 3.5$ or $\ge \vartheta$).
  - Bukh–Cox multiplicativity + $\mathcal{H}_f^{\mathbb{F}}(C_7) = 3.5$ permanently closes finite-$d$ matrix minrank over ALL fields and ALL $d$ ($\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes d}) \ge \lceil 3.5^d \rceil$; verified `>=12` all fields & `=14` in $\mathbb{F}_2$ at `d=2`, `>=37` in $\mathbb{F}_2$ at `d=3`) and catalyst `9·W^{\otimes 4}` (`rk_1=144 < 151`), `0/8,141` `4×4×4` tight supports, and Gurvits-semistable Fano/$C_7^c$ 3-tensors.
  - Pure-$D_2$ `WH-3` template is vacuous (`L2` equivalence + Delsarte $g_1^{\otimes d}$ `D_2=eta=0`, `MeanDef = 86.8%` on `ref367`); `B_c` flow crystallizes onto `B_5` at `d=5, c=0.75` (`c_crit=1.0`, $\Theta_c^\infty < \vartheta \iff \Theta < \vartheta$); Wedderburn 3-point SDP `B3(1..3) = 3, 10.26, 35.13` collapses `2.8x/dim` toward $\vartheta$.
- **Wall 16 (Stage 6 Option B — 10D Hole-$\vartheta$, `E0K3` & BPZ Local Rigidity):** `27.3M`-episode full-`282.5M` RTX 4090 ILS (`134,753`, `0` gain), all box/layer `ref367` holes up to `k=107` ($\vartheta(H)=\alpha(H)$), `E0K3_744` ($\vartheta = 366.9962$), `HE0_2541` (`11.6B` moves `134,689`), `|K|<=4` local gadgets (`chi_bar = |K|`), `q=2/3` BPZ optimal codes & `20.6B`-move lopsided `A/D` `prod_sa` strikes (`3.2588202`) seal local tweaks around `baseR5` and product pairs.

---

## 2. Exact Next Frontiers (`Stage 7` — Where To Go Next Account)

Three genuinely non-incremental openings remain after 16 sealed walls:

1. **UB-1 (Root-Driven Galois Rate Inequality / Non-Conic `D_d ∩ CP_conv = ∅`):**
   - *Key mathematical asymmetry (`C_7` vs `C_5`):* $c_{\mathrm{Lov}}(C_7)$ solves $c^3 - 2c^2 - c + 1 = 0$, which uniquely has a **second positive Pisot root $t_2 = 2.246980 > 1$**. This proves **$v_I^{(0)}(y) \ne 1$ for EVERY $y \notin I$ and EVERY $d \ge 1$**, forcing `86.80%` of `ref367`'s gap into the unnormalized `MeanDef` ($-\frac{1}{d}\ln\mathbb{E}_{P_Y}[v_I^{(0)}]$).
   - *Target:* Prove a $d$-uniform upper bound $\Theta(C_7) < 3.317667$ that uses BOTH the **atomic scale** ($v_I^{(0)}(y) = 1$ on $I$, integer multiplicities of $\gamma^k$, forbidding scale-normalized pseudo-distributions) AND $t_2 = 2.247$ (e.g., proving $\inf_d \delta_d(C_7) > 0$ jointly with tube/fixed-$c$ non-SOS parity stability, since $B_{c_{\mathrm{Lov}}}$ `n_3=1` Fourier-shell duality gives $\mathcal{D}_d(C_7) \cap \mathcal{CP}_{\mathrm{conv}} = \emptyset \iff \delta_d(C_7) > 0$).
2. **UB-2 (Nonlinear $\mathrm{PSD}$-Incomparable Spectral Point $\Phi \in \Delta(\mathcal{G})$):**
   - Must satisfy `W32.3` ($\Phi(C_5) = \sqrt{5}$, $\Phi(C_7^c) \in (2.109916, \sqrt{5}]$) outside ALL real matrix cones inside `COP` (`Theorem 1`) and outside linear/multilinear ranks (`minrk`, slice rank, Bukh–Cox Haemers $\mathcal{H}_f$). Open candidates: non-multiplicative-matrix spectral constructions in $\Delta(\mathcal{G})$ (nonlinear polynomial hypergraph/catalytic constructions at $d \ge 4$ or non-rank-based asymptotic spectra).
3. **LB (Constrained Joint Multi-Phase 10D+ Constructions Beyond `baseR5`):**
   - Exploit `opus-lb-architect`'s exact feasibility window on `eval_bpz_tower_rate` (`N >= 323` with lopsided `A=8, D=36` at `b=8`, or `b>=9` lopsided windows in `stage6/opus_lb/cand_thresholds.log`) via **jointly constrained 3-phase $(I_0, I_1, X)$ `B_5(\phi,\phi',\psi)` co-evolution**, **refined BPZ letter alphabets** beyond the `B-A-V-H-D-N` 7-letter collapse (`theta_w` ceiling `368.0–368.2` vs `367.8178`), or bit-sliced `XOR+POPCOUNT` on `CORE_5D_HE0_2541` (`vartheta = 378.16`, `cap = 143,003`) / `CORE_5D_MAX_THETA` (`alpha >= 7,581` at 5D, `55,359` cold 10D).

---

## 3. Repository & Engineering Operating Manual for Next Account

- **Start by reading only 3 files:** `CORE_THEORY_MAP.md`, `stage6/STAGE6_SYNTHESIS.md`, and this `HANDOFF_NEXT_ACCOUNT.md` (do NOT re-scan old wave/archive logs unless checking a specific theorem!).
- **Key Verified Tools & Engines:**
  - RTX 4090 bit-sliced ternary `(pos, neg)` `XOR+POPCOUNT` mod $\mathbb{Z}/256\mathbb{Z}$ + $E_8$/Icosian/`Cl(0,6)` baseline (`14.15 TOPS`): `stage5/track1d_gpu_e8/c7_gpu_e8_master.cu` (`nvcc -O3 -arch=sm_89`).
  - Full-graph `282.5M`-vertex 10D ILS & bit-sliced `AND+POPCOUNT` core searcher: `stage6/exp6b1_d9_d10/gpu_hole_strike/{ils10d.cu,prod_sa.cu}`.
  - Standalone zero-edge independent-set verifier: `stage5/audit/verify_stage5_witness.py` (uses 100% exact $\mathbb{Z}_7^d$ `L_inf <= 1` check).
  - Global Constitution (Rule #7 bit-sliced compute multiplier, Theory Seminar First, no silent runs): `~/.gemini/config/rules/first-principles-discovery-lab.md` and `~/.gemini/config/skills/first-principles-discovery-lab/SKILL.md`.
- **Operational Lesson Learned:** Never detach `PPID=1` GPU jobs while sleeping on `swarm_wait`; keep a foreground watchdog or periodic wakeup timer so finished GPU runs immediately trigger synthesis.
- **Read-Only Paths:** `ShannonC7/`, `paper/`, `arxiv_paper_c7_lower/`, `/mnt/nvme2tb/`, `THEORY_LEDGER.md`. Zero `/tmp`. Reserve Lean 4 strictly for verified witnesses beating `3.258839180620259 <= Theta(C_7) <= 3.317667207395`.
