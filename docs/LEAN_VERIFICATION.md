# Lean 4 Machine-Checked Verification Status & Formalization Backlog

This document provides an exact, disk-verified inventory of **what is machine-checked in Lean 4**, **what exists as verified standalone zero-`sorry` prototypes**, and **what remains unformalized** across the entire $\Theta(C_7)$ repository.

---

## 1. Trusted Kernel Base & Hygiene Summary

| Metric | Certified Core (`ShannonC7/`) | E2E Audit (`verify/e2e_audit.lean`) | Standalone Zero-`sorry` Prototypes (`Stage19C2..23C2`) | Conditional Scaffolds (`Stage14..19C1`) |
| :--- | ---: | ---: | ---: | ---: |
| **Lean 4 / Mathlib Toolchain** | `v4.32.2` / `v4.32.2` | `v4.32.2` / `v4.32.2` | `v4.32.2` / `v4.32.2` | `v4.32.2` / `v4.32.2` |
| **Total `.lean` Files** | **74** | **1** | **9** | **11** |
| **Total `theorem` / `lemma` Declarations** | **20,010** | **32** | **3,979** | **307** |
| **`sorry` / `admit` Count** | **0** | **0** | **0** | **24** *(intentional conjecture stubs)* |
| **`native_decide` / `partial` / Custom `axiom`** | **0** | **0** | **0** | **0** |
| **Allowed Kernel Axioms** | `{propext, Classical.choice, Quot.sound}` | `{propext, Classical.choice, Quot.sound}` | `{propext, Classical.choice, Quot.sound}` | N/A (`sorryAx` in stubs) |

### Automated Verification Pipeline
- **3-Stage Positive-Whitelist Axiom & Hygiene Audit ([`scripts/verify_axioms.sh`](../scripts/verify_axioms.sh)):** Uses Lean 4's real parser (`Lean.Parser.parseHeader` + `parseCommand`) to reject all arbitrary metaprogramming, macros, `native_decide`, `partial`, `sorry`, and custom axioms, verifies `.olean` freshness, and replays `#print axioms` with `trustLevel = 0`.
- **Opaque-Box End-to-End Suite ([`verify/run_e2e.sh`](../verify/run_e2e.sh), [`verify/e2e_audit.lean`](../verify/e2e_audit.lean)):** Checks textbook equivalence of all core definitions (`SimpleGraph.cycleGraph 7`, strong power `strongPowPi`, `shannonCapacity`, `lovaszThetaC7`) and exact numeric agreement across Lean, reports, and witnesses.

---

## 2. Complete Certified Inventory of `ShannonC7/` (`74` Files, `20,010` Theorems/Lemmas, `0 sorry`)

### 2.1 Core Definitions, Fekete Limit, Lovász Upper Bound & Verification Engines (`12` Files)

| Module | Lines | Thm/Lem | Certified Mathematical Content |
| :--- | ---: | ---: | :--- |
| [`ShannonC7/Defs.lean`](../ShannonC7/Defs.lean) | 345 | 19 | Core `strongPowPi`, `indepNum`, `shannonCapacity`, strong-product & isomorphism API. |
| [`ShannonC7/Fekete.lean`](../ShannonC7/Fekete.lean) | 157 | 4 | Fekete subadditivity/supermultiplicativity limit theorem (`shannonCapacity_tendsto`). |
| [`ShannonC7/CycleC7.lean`](../ShannonC7/CycleC7.lean) | 143 | 4 | `SimpleGraph.cycleGraph 7` & `ZMod 7` isomorphism (`c7IsoCycleGraph`). |
| [`ShannonC7/Lovasz.lean`](../ShannonC7/Lovasz.lean) | 398 | 11 | General Lovász $\vartheta(G)$ SDP / orthonormal-representation upper bound on $\Theta(G)$. |
| [`ShannonC7/LovaszC7.lean`](../ShannonC7/LovaszC7.lean) | 560 | 12 | Exact $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$, $\vartheta(\overline{C_7}) = 1 + \sec(\pi/7)$, $\Theta(C_5)=\sqrt{5}$, odd-cycle Lovász bound. |
| [`ShannonC7/CubicBounds.lean`](../ShannonC7/CubicBounds.lean) | 247 | 17 | Exact rational enclosure $\vartheta(C_7) < 3317667207395 / 10^{12}$ & Galois cubic unattainability. |
| [`ShannonC7/Haemers.lean`](../ShannonC7/Haemers.lean) | 185 | 9 | Haemers rank upper bound on $\Theta(G)$ over arbitrary fields & $\operatorname{minrk}_{\mathbb{F}}(C_7) \ge 4$. |
| [`ShannonC7/Decimal.lean`](../ShannonC7/Decimal.lean) | 63 | 5 | Pure-kernel integer-power rational comparison helper (zero `native_decide`). |
| [`ShannonC7/TrieVerifier.lean`](../ShannonC7/TrieVerifier.lean) | 832 | 39 | Pure-kernel 7-ary trie independent-set verifier for high-dimensional powers of $C_7$. |
| [`ShannonC7/ValidTuple.lean`](../ShannonC7/ValidTuple.lean) | 2,289 | 116 | Pure-kernel `ValidTuple` / gadget-composition verification engine. |
| [`ShannonC7/HeteroLayered.lean`](../ShannonC7/HeteroLayered.lean) | 3,212 | 117 | Heterogeneous layered substitution & `SepFamily` blowup framework. |
| [`ShannonC7/LayeredSubstLower.lean`](../ShannonC7/LayeredSubstLower.lean) | 1,079 | 37 | 7-letter separation system (`Letter.sep`, $H_6/H_7$) & `BPZTables` substitution engine. |

### 2.2 Asymptotic Lower-Bound Hierarchy (`18` Files — Strict Chain to `3.258840066218353`)

| Module | Lines | Thm/Lem | Certified Asymptotic Bound / Role |
| :--- | ---: | ---: | :--- |
| [`ShannonC7/FrontierLower.lean`](../ShannonC7/FrontierLower.lean) | 1,442 | 47 | `3.258822357711717` ($d = 220$, `PartGadget`). |
| [`ShannonC7/PortfolioLower.lean`](../ShannonC7/PortfolioLower.lean) | 643 | 41 | `3.258827798879807` ($d = 220$). |
| [`ShannonC7/TandonDataLower.lean`](../ShannonC7/TandonDataLower.lean) | 706 | 228 | 5D core `baseR5` trie & port weight data `[359,322,19,26,0,8,8]`. |
| [`ShannonC7/TandonLower.lean`](../ShannonC7/TandonLower.lean) | 3,550 | 235 | `3.258835618853760` ($d = 620$, beats BPZ v2 & Tandon). |
| [`ShannonC7/J10ppDataLower.lean`](../ShannonC7/J10ppDataLower.lean) | 6,379 | 2,793 | 10D `J10++` witness data tables. |
| [`ShannonC7/ParityPeakDataLower.lean`](../ShannonC7/ParityPeakDataLower.lean) | 446 | 193 | Parity-peak port signature data. |
| [`ShannonC7/ParityPeakLower.lean`](../ShannonC7/ParityPeakLower.lean) | 2,911 | 207 | `3.258838085571675` ($d = 660$, uniform `T₅`). |
| [`ShannonC7/W2BJ10Data.lean`](../ShannonC7/W2BJ10Data.lean) | 6,056 | 2,787 | 10D `J10^{W2B}` witness data tables. |
| [`ShannonC7/W2BJ15Data.lean`](../ShannonC7/W2BJ15Data.lean) | 1,071 | 219 | 15D `J15^{W2B}` witness data tables. |
| [`ShannonC7/W2BLower.lean`](../ShannonC7/W2BLower.lean) | 2,493 | 186 | `3.258838151461088` ($d = 660$, `J10^{W2B} + J15^{W2B}`). |
| [`ShannonC7/S3bJ45Lower.lean`](../ShannonC7/S3bJ45Lower.lean) | 887 | 66 | `3.258838602444507` ($d = 330$, `C21List + S3b + C2`). |
| [`ShannonC7/Wave18Data.lean`](../ShannonC7/Wave18Data.lean) | 7,977 | 3,225 | Wave 18 `Vec16` & port witness tables. |
| [`ShannonC7/Wave18Lower.lean`](../ShannonC7/Wave18Lower.lean) | 1,557 | 105 | `3.258838605574037` ($d = 330$). |
| [`ShannonC7/Wave20Lower.lean`](../ShannonC7/Wave20Lower.lean) | 748 | 71 | `3.258838605588745` ($d = 330$). |
| [`ShannonC7/Wave21Lower.lean`](../ShannonC7/Wave21Lower.lean) | 953 | 89 | `3.258838752429883` ($d = 330$). |
| [`ShannonC7/Wave22Lower.lean`](../ShannonC7/Wave22Lower.lean) | 3,013 | 1,147 | `3.258838754499826` ($d = 330$). |
| [`ShannonC7/Wave23Lower.lean`](../ShannonC7/Wave23Lower.lean) | 1,209 | 132 | `3.258838754551849` ($d = 330$). |
| [`ShannonC7/Wave24Lower.lean`](../ShannonC7/Wave24Lower.lean) | 1,583 | 143 | `3.258839177505738` ($d = 330$). |
| [`ShannonC7/Wave25Lower.lean`](../ShannonC7/Wave25Lower.lean) | 522 | 56 | `3.258839180620259` ($d = 330$). |
| [`ShannonC7/Wave26Lower.lean`](../ShannonC7/Wave26Lower.lean) | 2,170 | 196 | **`3.258840066218353`** ($d = 340$, **current record**) + $\alpha(C_7^{\boxtimes 20}) \ge 18{,}184{,}849{,}857$. |

*(Note: 20 files total in this group counting `Wave18Data` and `TandonDataLower`.)*

### 2.3 Finite-Power Exact & Record Certificates (`12` Files)

| Module | Lines | Thm/Lem | Certified Finite-Power / Catalytic Results |
| :--- | ---: | ---: | :--- |
| [`ShannonC7/SmallPowers.lean`](../ShannonC7/SmallPowers.lean) | 1,024 | 43 | $\alpha(C_7) = 3$, $\alpha(C_7^{\boxtimes 2}) = 10$, $\alpha(C_7^{\boxtimes 3}) \ge 33$, $\alpha(C_7^{\boxtimes 4}) \ge 108$, $\alpha(C_7^{\boxtimes 5}) \ge 367$. |
| [`ShannonC7/AlphaC7Cube.lean`](../ShannonC7/AlphaC7Cube.lean) | 5,684 | 232 | Exact pure-kernel proof of $\alpha(C_7^{\boxtimes 3}) = 33$. |
| [`ShannonC7/FinitePowerUpper.lean`](../ShannonC7/FinitePowerUpper.lean) | 108 | 9 | Conditional lifting inequalities ($\alpha(C_7^4) \le 112 \implies \alpha(C_7^5) \le 392$, etc.). |
| [`ShannonC7/AlphaC7Quad.lean`](../ShannonC7/AlphaC7Quad.lean) | 29,208 | 6,123 | Pure-kernel proof of $\alpha(C_7^{\boxtimes 4}) \le 114$ and $\alpha(C_7^{\boxtimes 5}) \le 399$. |
| [`ShannonC7/Pow6Lower.lean`](../ShannonC7/Pow6Lower.lean) | 61 | 17 | $\alpha(C_7^{\boxtimes 6}) \ge 1{,}109$. |
| [`ShannonC7/Pow8Lower.lean`](../ShannonC7/Pow8Lower.lean) | 467 | 23 | $\alpha(C_7^{\boxtimes 8}) \ge 12{,}119$ (upgraded to `12,143` in `Stage21Records.lean`). |
| [`ShannonC7/Pow9Lower.lean`](../ShannonC7/Pow9Lower.lean) | 57 | 5 | $\alpha(C_7^{\boxtimes 9}) \ge 39{,}652$ (upgraded to `39,684` in `Stage21C2Records.lean`). |
| [`ShannonC7/Pow15to19Lower.lean`](../ShannonC7/Pow15to19Lower.lean) | 856 | 59 | $\alpha(C_7^{\boxtimes 15..19}) \ge 49.5\text{M} .. 5.353\text{B}$ + catalytic $\alpha(C_7^2 \boxtimes C_5) \ge 23$. |
| [`ShannonC7/Pow20Lower.lean`](../ShannonC7/Pow20Lower.lean) | 224 | 13 | $\alpha(C_7^{\boxtimes 10}) \ge 134{,}753$ and $\alpha(C_7^{\boxtimes 20}) \ge 18{,}184{,}254{,}657$ (upgraded in `Wave26Lower`). |
| [`ShannonC7/Stage20Records.lean`](../ShannonC7/Stage20Records.lean) | 1,970 | 73 | **$\Theta(\overline{C_7}) \ge 2.056599295491104$**, $\alpha(C_7^3 \boxtimes C_5) \ge 74$, $\alpha(C_5 \boxtimes C_7^4) \ge 236$, $(\overline{C_7})^{\boxtimes 2..10}$ ladder. |
| [`ShannonC7/Stage21Records.lean`](../ShannonC7/Stage21Records.lean) | 2,870 | 121 | **$\alpha(C_7^{\boxtimes 8}) \ge 12{,}143$**, $\alpha(C_7^{\boxtimes 9}) \ge 39{,}676$, Paley($5,13,17,29$) quadratic lifts, $B_5$ symmetry obstructions. |
| [`ShannonC7/Stage21C2Records.lean`](../ShannonC7/Stage21C2Records.lean) | 4,054 | 151 | **$\alpha(C_7^{\boxtimes 9}) \ge 39{,}684$**, **$\alpha(C_7^{\boxtimes 18}) \ge 1{,}643{,}048{,}719$**, **$\alpha(C_7^{\boxtimes 19}) \ge 5{,}359{,}696{,}580$**, `Conj B2.3` refutation (`Cay(41)^c`), `p7_multilinear_biclique_separation` (equivariant topology seal). |

### 2.4 Complement Capacity, Continuous Torus & Linear Prime-Cayley Theory (`4` Files)

| Module | Lines | Thm/Lem | Certified Mathematical Content |
| :--- | ---: | ---: | :--- |
| [`ShannonC7/ComplementLower.lean`](../ShannonC7/ComplementLower.lean) | 468 | 31 | $\Theta(\overline{C_7}) \ge 2.036699207167477 > 17^{1/4}$ ($d = 140$, upgraded in `Stage20Records.lean`). |
| [`ShannonC7/ComplementDuality.lean`](../ShannonC7/ComplementDuality.lean) | 112 | 5 | Complement-sacrifice bottleneck: any submultiplicative $\Phi(C_7) < \vartheta(C_7)$ forces $\Phi(\overline{C_7}) > \vartheta(\overline{C_7})$. |
| [`ShannonC7/ContinuousTorusAndCatalytic.lean`](../ShannonC7/ContinuousTorusAndCatalytic.lean) | 855 | 33 | Continuous $(\mathbb{R}/7\mathbb{Z})^d$ open-cube packing $= \alpha(C_7^{\boxtimes d})$ for all $d \ge 1$; $\Theta(C_7 \boxtimes \overline{C_7}) = 7$. |
| [`ShannonC7/LinearPrimeCayley.lean`](../ShannonC7/LinearPrimeCayley.lean) | 1,161 | 61 | **Theorems G13, G15 & Cor G15b:** exact $\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3} < \Theta(\overline{C_7})$ & infinite separation family. |

### 2.5 Universal Barrier & Obstruction Library (`10` Files)

| Module | Lines | Thm/Lem | Certified Barrier / Structural Theorems |
| :--- | ---: | ---: | :--- |
| [`ShannonC7/StructuralBounds.lean`](../ShannonC7/StructuralBounds.lean) | 3,822 | 114 | Odd-cycle squares, fractional clique covers ($7/2, 7/3$), Gilbert-32 $\vartheta'$ non-submultiplicativity, Haemers-27 / Schläfli-27 Gate G3, Bukh–Cox fractional Haemers. |
| [`ShannonC7/NonPerronBarrier.lean`](../ShannonC7/NonPerronBarrier.lean) | 197 | 11 | Irreducibility of Lovász cubic; $\vartheta(C_7)^d$ is never a Perron number ($d > 0$). |
| [`ShannonC7/MinrankLower.lean`](../ShannonC7/MinrankLower.lean) | 2,401 | 53 | Universal-field $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 12$ and $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3}) \ge 35$. |
| [`ShannonC7/HigherOrderPartitionRank.lean`](../ShannonC7/HigherOrderPartitionRank.lean) | 783 | 23 | Clique-tensor partition-rank and slice-rank collapse $\ge \operatorname{minrk}_{\overline{\mathbb{F}}}$ for all $m \ge 2$ and all fields $\mathbb{F}$. |
| [`ShannonC7/SheafAndSFTBarriers.lean`](../ShannonC7/SheafAndSFTBarriers.lean) | 472 | 11 | Cellular sheaf block-PSD collapse, octonion $2I_3$ rank-2 witness, $S = 2$ delayed-separation SFT collapse. |
| [`ShannonC7/SlicePotentialBarrier.lean`](../ShannonC7/SlicePotentialBarrier.lean) | 591 | 25 | `1/2` cyclic slice-potential barrier on $C_7, C_7^{\boxtimes 2}, C_7^{\boxtimes 3}$. |
| [`ShannonC7/AsymptoticSpectrumProbe.lean`](../ShannonC7/AsymptoticSpectrumProbe.lean) | 1,056 | 26 | Lexicographic blowup $\vartheta$ invariance, $\xi_f(C_7) \ge 7/2$, $\vartheta'(C_7^{\boxtimes d}) = \vartheta(C_7)^d$, Vrana simplex collapse. |
| [`ShannonC7/ConicSubmultCollapse.lean`](../ShannonC7/ConicSubmultCollapse.lean) | 1,524 | 30 | Asymmetric all-power copositive collapse (zero symmetry/convexity/cone axioms) + explicit $A_3 \in \mathrm{PSD}+\mathrm{NN}$ counterexample. |
| [`ShannonC7/UniversalSOSAndTensorBarriers.lean`](../ShannonC7/UniversalSOSAndTensorBarriers.lean) | 2,273 | 59 | `Tier1a` (`SA_1 + PSD + 2^k-box`) collapse on $C_7^{\boxtimes 4q}$; low-degree Boolean & Coppersmith–Winograd tensor barriers. |
| [`ShannonC7/ConvexCornerAndQuad113Reduction.lean`](../ShannonC7/ConvexCornerAndQuad113Reduction.lean) | 220 | 7 | Shift-invariant convex corners / polar duality (`Thm O4`) + $\alpha(C_7^4) \le 113 \implies \alpha(C_7^5) \le 395$. |

### 2.6 Public Entrypoint & Test Suite (`16` Files)
- [`ShannonC7/Main.lean`](../ShannonC7/Main.lean) (`612` lines, `40` theorems): Canonical public API unifying all certified sandwiches, strict hierarchies, linear capacity separation, and formal open-problem propositions `OpenQuestion_StrictGap` and `OpenQuestion_ExactValue`.
- [`ShannonC7/Tests/`](../ShannonC7/Tests/) (`15` files, `56` theorems): Dedicated regression and signature test modules (`CoreTests`, `UpperTests`, `StructuralTests`, `LowerEngineTests`, `MainTests`, etc.).

---

## 3. Standalone Lean 4 Prototypes Outside `ShannonC7/` (`20` Files in `research/02_discovery_stages/stage14..23/lean_proto/`)

### 3.1 Zero-`sorry` Verified Standalone Prototypes (`9` Files, `3,979` Theorems/Lemmas, `0 sorry`, `0 native_decide`)

| Prototype File | Lines | Thm/Lem | Promotion Status | Key Certified Content |
| :--- | ---: | ---: | :--- | :--- |
| [`Stage19C2.lean`](../research/02_discovery_stages/stage19/lean_proto/Stage19C2.lean) | 2,260 | 48 | Unpromoted | Universal bilinear lock (`open_target_2A` refutation), `T_{5,2}` & `H_8` catalytic records, `baseR5 × H_6` melt, `Bilinear Iso VII`, `Thm B5`, universal $d \le 4$ phase-multiplicative no-go. |
| [`Stage20C1.lean`](../research/02_discovery_stages/stage20/lean_proto/Stage20C1.lean) | 1,817 | 53 | Partially promoted (`Stage20Records`) | Early $\Theta(\overline{C_7}) \ge 2.0446$, `Lemma A1/A3`, `Thm B2.1` ($\otimes$-stable 3-tensor SR), PDA/Dyck collapse suite (`D1.1..D1.6`). |
| [`Stage20C2.lean`](../research/02_discovery_stages/stage20/lean_proto/Stage20C2.lean) | 2,195 | 73 | Records promoted (`Stage20Records`) | $\Theta(\overline{C_7}) \ge 2.056599$ (`champR8`), unit-diagonal ring minrank `P2`, stiffness `P4`, Wall 33D torus-shear closures. |
| [`Stage21C1.lean`](../research/02_discovery_stages/stage21/lean_proto/Stage21C1.lean) | 2,870 | 121 | **Promoted** (`Stage21Records.lean`) | $\alpha(C_7^8) \ge 12{,}143$, Paley quadratic lifts, co-normal collapse, `B_5` symmetry obstructions. |
| [`Stage21C2.lean`](../research/02_discovery_stages/stage21/lean_proto/Stage21C2.lean) | 4,054 | 151 | **Promoted** (`Stage21C2Records.lean`) | $\alpha(C_7^{9,18,19})$ records, `Conj B2.3` refutation (`Cay(41)^c`), `p7_multilinear_biclique_separation`, `Q_8/Z_8` mod-8 obstruction, Rényi/Sibson collapse. |
| [`Stage22C1.lean`](../research/02_discovery_stages/stage22/lean_proto/Stage22C1.lean) | 6,568 | 132 | **Unpromoted** | All-field `T_ori` refutation of `Conj B2.3`, `QCQ` collapse, `Thm D1-CLQ-MET-SUBGRAPH` (all $d \ge 4$), exact $\alpha(W_{5555})=108$, `cls 147/151 <= 363`, `NucNorm`/`L_{2k}`/`PSDRank` no-gos, pure $K_{7/2}$ function-graph records ($d=4,5,6$: `108, 367, 1109`). |
| [`Stage22C2.lean`](../research/02_discovery_stages/stage22/lean_proto/Stage22C2.lean) | 4,699 | 213 | **Unpromoted** | Universal `PR_m <= 2` ($\forall m \ge 2, \forall \mathbb{F}$), `NumRad` no-go, `SA_3` tensor closure ($d=4k$), `Thm D2-NONPSD-QV`, $\alpha(C_5 \boxtimes G) \le 2\bar\chi(G)$, $\alpha(W_L^{\boxtimes 2}) \ge 1{,}108$, $\alpha_{\mathrm{func}}(C_7^7) \ge 3{,}684$. |
| [`Stage23C1.lean`](../research/02_discovery_stages/stage23/lean_proto/Stage23C1.lean) | 4,137 | 247 | **Unpromoted** | Frobenius `{4,5,6,7}` `SA_3` upgrade, quartic PSD minimax collapse, Mod-7 Beatty tower $\alpha(C_7^{2k}) \ge 105 \cdot 10^{k-2}$, `U_d` Lovász kernel, CVZ mode-1 bidiagonal rank $\ge 6$, $N(1+2\alpha_7)=-7$. |
| [`Stage23C2.lean`](../research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean) | 37,369 | 2,953 (`242` public) | **Unpromoted (Crown Jewel)** | **Unconditional ALL-$d \ge 4$ `THETA + SA_3 + CLQ + MET` collapse**, all-$d$ 1-vertex Schrijver $(3/7)^d$ collapse, all-field Grassmann fractional Haemers $= (2m+1)/2$, exact 5-diagonal $G_{35}$ ($\alpha=9$) waveguide bounds (`W_{(1,1,2,2)} \le 108`, `H_{(1,1,2,2,3)} \le 378`), chiral $C_7^7/\mathbb{Z}_7 \ge 3{,}426$, pure `Las_2` non-submultiplicativity. Independently compiled (`0` errors, `0` warnings) & `#print axioms`-verified (`242/242` public theorems). |

### 3.2 Conditional Top-Down Scaffolds (`11` Files: `Stage14..18 LB/UB`, `Stage19C1`)
These 11 earlier prototype files (`307` theorems/lemmas total) intentionally use `2` or `3` `sorry` placeholders each to isolate the open conjecture (e.g., existence of a witness beating `Wave26Lower` or an upper-bound functional beating $\vartheta(C_7)$) while proving the surrounding reduction lemmas with zero `sorry`. They are preserved in `research/02_discovery_stages/stage14..19/lean_proto/` as historical top-down proof architectures.

---

## 4. Formalization Backlog — What Is Left from a Lean-Checked Standpoint

| Priority | Category | Specific Targets Not Yet in `ShannonC7/` | Effort / Readiness |
| :---: | :--- | :--- | :--- |
| **Tier A** | **Modular Promotion of Existing Zero-`sorry` Lean Prototypes** | Promote the crown-jewel theorems from [`Stage23C2.lean`](../research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean) (`thm_THETA_SA3_CLQ_MET_collapse_all_d_ge_4`, `thm_D23C2_one_vtx_schrijver_asymptotic_collapse`, `thm_C23C2_fractional_haemers_odd_cycle/anticycle`, `thm_B23C2_W1122_04_le_108`, `thm_B23C2_H11223_le_378`, `thm_A23C2_C7_7_Z7_chiral_3426`), [`Stage22C1.lean`](../research/02_discovery_stages/stage22/lean_proto/Stage22C1.lean), [`Stage22C2.lean`](../research/02_discovery_stages/stage22/lean_proto/Stage22C2.lean), and [`Stage23C1.lean`](../research/02_discovery_stages/stage23/lean_proto/Stage23C1.lean) into `ShannonC7/` and export from `Main.lean`. | **Ready now** (already compiled with `0 sorry`, `0` warnings, `verify_axioms.sh`-compatible; note `Stage23C2.lean` is `14.8 MB` and should be split cleanly into modular subfiles). |
| **Tier B** | **Exact Finite-Power Certificates (Tier II $\to$ Tier I)** | Formalize in `ShannonC7/`: $\alpha(C_7^{\boxtimes 7}) \ge 3{,}686$ (currently Tier-II witness only), tightened upper bounds $\alpha(C_7^{\boxtimes 4}) \le 112$ & $\alpha(C_7^{\boxtimes 5}) \le 392$ (currently `114` & `399`), $d = 11..14$ exact-integer lower records (`407,155` .. `14,555,236`), and the strictly chiral $d = 7$ `3,430` witness. | **Moderate** (straightforward trie/branch-and-bound certificate generation using existing `TrieVerifier` / `AlphaC7Quad` infrastructure). |
| **Tier C** | **Major Verified Zero-Computer & Audited Theorems Not Yet in Lean 4** | Formalize from scratch: (1) `Thm W32.3` upper complement-sacrifice window $\Phi(\overline{C_7}) \le \sqrt{5}$; (2) `Thm S48'` sublinear Lovász–Schrijver $N_+^{o(n)}$ collapse; (3) `Thm W26.1` & `Thm W2-12/13/15` ($s$-tensor & 3-tensor Haemers fitting collapse); (4) `Thm W2-21` (Holevo–Restricted-Invertibility collapse of entangled-ONB stabilization); (5) `Thm S42` ($A_2$ cyclotomic unit lattice obstruction); (6) `Gen25–26` exact primal saturation witnesses for `H_{15,4}^{priv_glue}(2,2), (3,3), (2,3)` & Genus-2 Block-Kronecker No-Go theorem; (7) `Thm G78(c)` constant-edge 4-triple kernel ($\eta_{\mathrm{eq}} = -0.094413$). | **Substantial** (requires new Mathlib/Lean 4 formalization of Restricted Invertibility, tensor-support peeling, or rational Fourier certificates). |
| **Tier D** | **The Open Problem Itself** | Resolve `OpenQuestion_StrictGap` ($\Theta(C_7) < \vartheta(C_7)$) or `OpenQuestion_ExactValue` in [`ShannonC7/Main.lean`](../ShannonC7/Main.lean). | **Open mathematical problem** (see [`docs/OPEN_PROBLEMS.md`](OPEN_PROBLEMS.md)). |
