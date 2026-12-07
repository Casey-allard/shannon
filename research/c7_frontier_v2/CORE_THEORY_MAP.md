# $\Theta(C_7)$ Core Theory Map (Unshackled Working Discovery Brain)

## 1. Exact Target & Certified Ground Truth
- **Primary Open Problem:** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower`, `LovaszC7`).
- **Certified Finite-Power Primal Records (`d = 1..20`):**
  - `alpha(C_7^{1..9}) = 3, 10, 33, 108 (<= 112/114), 367, 1109, 3686, 12143, 39684` (`Stage21C2Records` / `Stage21Records`).
  - `d = 10: >= 134,753`; `d = 18: >= 1,643,048,719`; `d = 19: >= 5,359,696,580`; `d = 20: >= 18,184,849,857`.
- **Duality Lock (`W32.3`):** Any sound $\boxtimes$-submultiplicative upper bound `< 3.3176672074` that satisfies `Phi(C_5) = sqrt(5)` must assign `Phi(C_7^c) in (2.109916264, sqrt(5)]`.
- **Why $n = 7$ Is Structurally Unique:** `-1` is a quadratic non-residue mod 7 (`C_7^c <= C_5`); Lovász root $r_2 \approx 2.247 > 1$ forces non-Perron cancellation ($\lambda_3 \approx -11.59$); every 1D optimal Lovász density is the raised cosine $p^*(x) = \frac{\cos(\pi/7)+\cos(6\pi x/7)}{7\cos(\pi/7)}$ leaving 2 consecutive planes empty (`5/7` waveguide); $n=7$ is the smallest odd cycle with $C_7^{\boxtimes 6}$ Korobov lattice collapse and a `D_KL/d` gap between `0.0152` and `0.01789`.

---

## 2. The 7 Deep Conceptual Obstructions (Hidden Assumptions to Break — Not Bans!)
Full chronological history of Walls 1–35 lives in `DEAD_ENDS_REGISTRY.md`. To break through, explicitly break one of the hidden assumptions below:

1. **(O1) Tensor-Closed Conic & SDP Collapse:** Any $\otimes$-closed cone inside $\mathrm{COP}$ (PSD, Lasserre, NPA, PPT/CCNR, cellular sheaves, shifted PSD, Clifford algebras) collapses to $\vartheta(C_7)$ or $3.5$.
   *Assumption to break:* $\otimes$-closure, convexity, or real inner-product realizability.
2. **(O2) Field-Linear / Matrix-Rank / Tensor-Rank Ceiling ($\ge 3.5^d$):** Field minrank $\mathrm{minrk}_{\mathbb{F}}$, projective rank, Bukh–Cox $\mathcal{H}_f^{\mathbb{F}}$, clique $m$-tensors, $\otimes$-stable 3-tensor slice rank, and oriented/tournament-zero Haemers ($\alpha_{\mathbb{F}} = 2$ via $M_m$ of rank $2m-1$) all hit $\ge 3.5^d$.
   *Active crack:* `Conjecture B2.3` was just **REFUTED** (`Cay(Z_41, H10)^c` has `SR_F = 3 < 4 <= minrk_F`), and `Theorem A` proves $\mathrm{SR}_{\mathbb{F}}(G) = \alpha(G) \iff \mathrm{minrk}_{\mathbb{F}}(G) = \alpha(G)$ universally while leaving the $\delta = 1$ boundary ($\mathrm{SR}_{\mathbb{F}}(C_7^2) \stackrel{?}{=} 11 < \vartheta^2 = 11.007$) wide open!
3. **(O3) Zerosumfree, Equivariant Topology & Continuous Relaxation Collapse:** Nonnegative/tropical/Boolean semirings, all-$\alpha$ Rényi channels, Entropic OT (killed by $S_{85}, S_{150}$), `P7` box-complex / $\mathrm{Hom}(T, C_n^{\boxtimes d})$ equivariant chromatic bounds ($\tau(C_n) = 2 < 2.1099$), and continuous $(\|p\|_2^2, \|p\|_\infty)$ relaxations of $\mathcal{P}_0$ (killed in 3 lines by multi-valued $p_t = (1-t)p^{*\otimes d} + t\delta_0$ giving $\mathcal{L}_d = 1 - \vartheta^{-d} < 1$) all collapse.
   *Assumption to break:* Continuity/multi-valuedness! Every true discrete independent set $p = \mathbf{1}_S / M$ satisfies $p(x)^2 = \frac{1}{M} p(x)$, forcing the nonlinear Fourier self-convolution law $\widehat{p} * \widehat{p} = \frac{7^d}{M}\widehat{p}$ coupling $Z_3 * Z_3 \to B_d \setminus \{0\}$.
4. **(O4) Local-Search Spin-Glass Jamming & Product Traps:** Single-temperature local search on full $C_7^d$ or orbit quotients freezes in amorphous spin-glass around `318–338` (even on `Z_5` which contains `367`!), while naive `d >= 6` searches fall into `5+1` stacked product traps (`1,109`, `3,686`).
   *Assumption to break:* Single-temperature local moves; deploy Parallel Tempering + `(k,2)`-Tunneling + Multi-Vertex LNS, Function-Graph $K_{7/2}$-Coloring representations, and `5/7` Waveguides $W_a(5)$.
5. **(O5) Finite-State Perron / Fixed-Core Rigidity:** No finite integer transfer matrix hits $\vartheta(C_7)^d$; fixed `baseR5`/`Wave26` $C_5$-towers, Clos routing ($R \ge b$, phase-locked `b=2`), 1-NT Dyck/Motzkin CFGs, and large $B_5$ subgroups ($|K| \ge 20$, `399/399` closed) hit ceilings below `Wave26Lower`.
   *Active crack:* Theorem B2-1M proves that the **4 highest-LP Order-8 subgroups** ($Q_8$ classes `147, 150` & $\mathbb{Z}_8$ classes `151, 152`, `lp_ub = 510–511`) algebraically forbid `367` ($\equiv 7 \bmod 8$) while leaving **`368 = 46 \cdot 8 \equiv 0 \bmod 8`** wide open!
6. **(O6) Complement-Sacrifice Necessity (`D2-1B.2`):** Any sound $\boxtimes$-submultiplicative UB beating $\vartheta(C_7)$ MUST be strictly *looser* than $\mathrm{TH}(C_7^c)$ (`Phi(C_7^c) > 2.109916`) while strictly tighter on $C_7$.
7. **(O7) Exact-$\vartheta$ Compression Anomaly:** Deleting 6/7 of $C_7^5$ (`H_{(1,1,2,2,3)}`, `2,401`v, `34`-regular, crushing clique number $\omega: 32 \to 5$) leaves BOTH Lovász $\vartheta$ AND Schrijver $\vartheta'$ identically equal to $\vartheta(C_7)^5 = 401.942659$! Similarly `W_{(1,2,3)}({0,1,2,3})` (`196`v, $\omega=5$) has $\vartheta = \vartheta^3 = 36.517$ yet exact $\alpha = 32$, and `W_{(1,2,3,-1)}({0,3})` (`686`v, `[98, 108]`) satisfies $\alpha \le 104 \implies \alpha(H_{(1,1,2,2,3)}) \le 364 < 367$.

---

## 3. Unshackled Active Invention Frontier (Launchpads, NOT Cages!)
Every researcher has **full freedom to prototype immediately**, follow surprising anomalies, and cross-pollinate across disciplines:
- **Order-8 $Q_8/\mathbb{Z}_8$ (`147, 150, 151, 152`) & Low-Sym $B_5$ Parallel-Tempering GPU Attack ($\alpha(C_7^5) \ge 368$):** Recover `367` cold on `Z_5` first, then attack `368 = 46·8` on `147, 150, 151, 152` and top open Order-12/8/4 quotients (instant `3.25964 > Wave26Lower`).
- **Exact-$\vartheta$ Compressed Waveguides (`196`v / `686`v / `2,401`v) & Function-Graph $K_{7/2}$-Coloring:** Tighten `W_{(1,2,3,-1)}({0,2/3})` & `H_{(1,1,2,2,3)}`, settle $\alpha_{\text{func}}(C_7^4)$ (`107` vs `108`), and grow non-product $K_{7/2}$-colorable `d=5, 6` crystals escaping stacked-triple product traps.
- **Discrete $\{0,1\}$ Fourier Self-Convolution UB:** Exploit $\widehat{p} * \widehat{p} = \frac{7^d}{M}\widehat{p}$ coupling $Z_3 * Z_3 \to B_d \setminus \{0\}$, additive energy, higher moments, and `196`v/`686`v/`2,401`v exact-$\vartheta$ testbeds.
- **Twistor/Incidence Geometry & Post-`B2.3` Non-$\otimes$-Stable Slice Rank:** Settle $\delta = 1$ ($\mathrm{SR}_{\mathbb{F}}(C_7^2) \stackrel{?}{=} 11 < \vartheta^2$), projective/exterior incidence invariants, and multi-copy non-$\otimes$-stable slice rank.
- **Wide-Open Out-of-the-Box Invention Space:** Prime/divisor least-cost routing, chiral DNA-like phase shifts / Fibonacci triggers, holographic/twistor incidence duality, QFT/fluid symplectic flows, and non-Perron aperiodic / growing-alphabet constructions.

---

## 4. Essential Operational Rules (Zero Artificial Caps)
- **Two-Tier Primal Clarity:** Explore toy models (`C_5, C_7^c, Cay(41)^c`, waveguides) freely to invent mechanisms aimed at solving $\Theta(C_7)$; verify cleanly before promoting pure-kernel Lean 4 proofs (`0 sorry`) into `ShannonC7/`.
- **Real Hardware Hygiene Only:** Keep read-only archives/papers (`ShannonC7/`, `paper/`, `arxiv_paper_c7_lower/`, `research/stage10..21/`, `THEORY_LEDGER.md`) untouched. `/home/callard` has 202 GB free on NVMe; avoid filling Linux's small 30 GB RAM `/tmp` tmpfs by pointing `TMPDIR` to a local NVMe workspace dir for large builds. Never detach `PPID=1` GPU jobs behind `swarm_wait`. Use 100% Gemini models.
