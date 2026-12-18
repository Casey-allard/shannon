# Stage 20 Cycle 2 — Independent Verification & Pure-Kernel Lean 4 Audit (`formal-verifier-20`, Wedge E)

**Date:** 2026-12-07 · **Audit Script:** [audit_stage20_c2.py](file:///home/callard/shannon/research/02_discovery_stages/stage20/audit_stage20_c2.py) (**19/19 PASS, 0 FAIL**, 3.0 s, zero shared code) · **Pure-Kernel Lean 4:** [Stage20C2.lean](file:///home/callard/shannon/research/02_discovery_stages/stage20/lean_proto/Stage20C2.lean) (**27 public `0 sorry` theorems**, exit `0`, `0` warnings, `0` `native_decide`, axioms strictly `⊆ {propext, Classical.choice, Quot.sound}`).

---

## 1. Plain-English Executive Translation

Stage 20 Cycle 2 delivered a **major certified world-record breakthrough on the complement 7-cycle $\Theta(C_7^c)$** while cleanly closing every remaining Stage 20 diagnostic and structural question across all four wedges:

1. **MASSIVE NEW PURE-KERNEL WORLD RECORD — $\Theta(C_7^c) \ge 2.056599295491104$:**
   - Wedge C's upgraded RTX 4090 `(2,1)`-gain forge discovered a **40-vertex** independent set in $C_5 \boxtimes (C_7^c)^4$ (`counts = [8,8,8,8,8]`), lifting via $C_5^2$ to **320 vertices** in $(C_7^c)^8$ (`2.056571188595779`) and via an exact 8D FFT to a perfectly balanced zero-double-hit $b=1$ $H_6$ `Realisation` (`w = [319, 308, 6, 6, 0, 1, 1]`).
   - Our independent audit discovered that the entire 641-vertex 8-dimensional `Realisation` compresses **100% algebraically** to just the **40 four-tuples**, a single shift `(4,6,3,5,5,4,5,0)`, and two port vertices `h, v` — compiling in `< 25 s` in Lean 4's pure kernel via `BPZTables` (`K4a(S3b(S2a^6))`, $d = 6{,}144$) to certify:
     $$\frac{2{,}056{,}599{,}295{,}491{,}104}{10^{15}} \le \Theta(C_7^c) \le 2.109916264.$$
   - This improves the pre-Stage-20 Lean 4 baseline (`ComplementLower.lean`: `2.036699207167477`) by **`+0.019900088`** and Cycle 1 (`Stage20C1.lean`: `2.044638199159922`) by **`+0.011961096`**, closing **`27.18%`** of the entire remaining gap on $\Theta(C_7^c)$!
   - **New companion pure-kernel records:** $\alpha((C_7^c)^4) \ge 17$ (Wedge B), $\alpha((C_7^c)^7) \ge 152$ (heterogeneous $40 \times 19$ lift), $\alpha(C_5 \boxtimes (C_7^c)^5) \ge 80$, $\alpha((C_7^c)^{10}) \ge 1{,}280$, $\alpha(C_5 \boxtimes C_7^4) \ge 236$ (Wedge C), plus exact small-power independence numbers $\alpha(C_5 \boxtimes C_7) = 7$, $\alpha((C_7^c)^2) = 4$, $\alpha(C_5 \boxtimes C_7^c) = 4$, $\alpha(C_5 \boxtimes (C_7^c)^2) = 9$, exact CP-SAT $\alpha((C_7^c)^3) = 8$ and $\alpha(C_5 \boxtimes C_7^2) = 23 \implies \alpha(C_5 \boxtimes C_7^3) \le 80 < 81 = \lfloor \sqrt{5}\,\vartheta(C_7)^3 \rfloor$ (Wedge D), and verified $b=2$ zero-double-hit `Realisation`s on $(C_7^c)^6$ (`2.044728442`) and $(C_7^c)^7$ (`2.049899366`).
2. **Primary $\Theta(C_7) \in [3.258840066218353,\, 3.317667207395]$ Unchanged — With Four Sharp Structural Closures:**
   - **Port-Channel Coherence Wall (`Thm C2.2` / `D2.2`):** Both Wedge C (126 fresh RTX 4090 `367`-orbits, `118/126` having collective $b \in [9,16]$) and Wedge D (exact $k \le 4$ `baseR5` optimality, $x^*$-eviction infeasibility, `baseR5` overlap `364/367` via `T5_fn`, 173 local basin neighbors) proved independently that generic high-port crystals fail `Wave 26` because their port-overlap fields are spatially incoherent (`minU ≥ 10` vs `baseR5`'s `0` protected by $|\mathrm{Stab}|=40$).
   - **$\alpha(C_7^4) \le 111$ (`B3`) Quantified Obstruction Closed for Stage 20:** Wedge A (`8/8` exact rational `F_1` LP duals, ladder stalling at `112` until `4..7` planes fixed, `~6·10^10` Aut-orbits, `Lemma B3.2+` verified in Lean 4) and Wedge B (`83%` split pass rate $\approx 7.1\times 10^9$/orbit, projected integer IP max `115`, `R4` residue `UNKNOWN` at 1800 s) jointly proved that no symmetric convex relaxation or shallow branching can close `111`.
   - **Wall 33D Permanently Sealed (100%):** Unconstrained exhaustive verification over all 3-pair Dyck CFGs on $C_7$ confirmed `0` unambiguous survivors at $d = 6$ (witness `(5,1,5,1,3,1)` formalized in Lean 4) and stack-top PDAs collapse verbatim on $Q \times \Gamma$ (`thmD2_1_stacktop_pda_collapse`).
   - **Post-Wall-33 Upper-Bound Paradigm Scout (`A1–A5` Minimal Axiom Barrier):** 7 paradigms vetted and peer red-teamed (Wedge B `#399` sharpened `P2` ring minrank to unit-diagonal over any ring — formalized in Lean 4 with explicit $\mathbb{Z}/6\mathbb{Z}$ non-unit counterexample — and corrected `P3` entanglement-sound ranks from kill to *demotion* because $\Theta^*(C_7) < \vartheta(C_7)$ is open). Only `P7` (non-invariant `svc` rate, kill-switch `≤ 2.1099`) remains as an open sub-question.

---

## 2. Independent Zero-Shared-Code Audit Table (`19/19 PASS, 0 FAIL`)

Executed via `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python research/02_discovery_stages/stage20/audit_stage20_c2.py` (3.0 s total; zero imports from any wedge script):

| Check | Wedge | Verified Claim / Artifact | Independent Result | Status |
|---|---|---|---|---|
| `WA2.1` | A | Exact `Fraction` re-verification of all 8 dual certificates in `probes/wedge_a/out/c2_lp_calibration.json` + 16-slice independence | `free=112`, `F0=112`, 6 `F1` slices exact `< 112` (`11111353/100000`, `11166389/100000`, `111501821/1000000`, `110`, `110`, `110`) | **PASS** |
| `WA2.2` | A | `c2_lp_ladder.json` (21 rows) & `c2_census_estimate.json` | All `|J| ≤ 3` equal `112.000`; rigorous `Aut(C_7^3)` floor `C(33,16)/16464 = 70870.0` | **PASS** |
| `WA2.3` | A | `P1` channel mutual information barrier (`c2_T1_channel_barrier.json`) | `C_5=2.5 > 2.2361`, `C_7=3.5 > 3.3177`, `C_7^c=7/3 > 2.1099` (all `= χ̄_f > ϑ`) | **PASS** |
| `WA2.4` | A | `Lemma B3.2+` & `P2` unit-diagonal necessity | `112 < ϑ(C_7)^4 = 121.1522`; over `ℤ/6ℤ`, `diag(2,3) = [2;3][4,3]` has rank `1 < 2` | **PASS** |
| `WC2.1` | C | 40v `witness_c2_c5_c7c_d4_v2.json` (`std_014`) + independent `C_5^2` lift + 320v `witness_c2_c7c_d8_M320_lifted.json` | 40v `[8,8,8,8,8]` 0 conflicts → 320v 0 conflicts (`320^{1/8} = 2.056571188595779`) | **PASS** |
| `WC2.2` | C | **CHAMPION** `witness_c2_c7c_d8_H6_CHAMPION.json` (`w=[319,308,6,6,0,1,1]`) | 0 internal conflicts, **11/11 `Letter.sep` exact**, CLARABEL `320.053514`, BPZ `k=5 (d=3072): 2.056598978`, BPZ `k=6 (d=6144) == HetGao: 2.056599295`, 17-triple `Cat17` sound & CW `2.056589077` | **PASS** |
| `WC2.3` | C | 152v `witness_c2_c7c_d7_M152_lifted.json` + Het `40×19` lift | 152v 0 conflicts (`152^{1/7} = 2.049707740`), `40·19/5 = 152` | **PASS** |
| `WC2.4` | C | 80v `witness_c2_c5_c7c_d5_v2.json` (`std_014`) | 80v `[16]^5` 0 conflicts, `C_5^2` lift `1,280 → 2.045130365` | **PASS** |
| `WC2.5` | C | 236v `witness_c2_c5_c7_d4_108split.json` (`std_014`) | 236v `[49,46,46,46,49]` 0 conflicts, `C_5^2` lift `11,141 → 3.205276665` | **PASS** |
| `WC2.6` | C | `witness_c2_baseR5X_self_b6.json` (`w=[361,339,10,18,0,6,6]`) | 0 conflicts, 11/11 `Letter.sep` exact, CLARABEL `367.762991`, BPZ `3.258687835` | **PASS** |
| `WC2.7` | C | `c2_highport_367_pool.json` (all 126 crystals) | **126/126 distinct** verified `367`-crystals (0 conflicts, exact `t1/t2` match, `max_t1=15`, `max_t2=243`) | **PASS** |
| `WD2.1` | D | Wall 33D exhaustive 3-pair Dyck CFGs on `C_7` | Across ALL unconstrained `C(49,3)` triples: `224` pass `d=4`, **`0` pass unambiguous `d=6`**; `(5,1,5,1,3,1)` has `2` parses | **PASS** |
| `WD2.2` | D | Independent exact CP-SAT on `C_5 ⊠ C_7` and `C_5 ⊠ C_7^2` | `α(C_5 ⊠ C_7) = 7` OPT, `α(C_5 ⊠ C_7^2) = 23` OPT → `α(C_5 ⊠ C_7^3) ≤ 80 < 81 = ⌊ϑ⌋` | **PASS** |
| `WD2.3` | D | All 4 Wedge D `(C_7^c)^{6,7,8}` `Realisation` champions (`O = H`) | All 4 pass 0 conflicts + 11/11 `Letter.sep` + exact BPZ/CLARABEL (`d=6 b=2: 2.044728442`; `d=7 b=2: 2.049899366`; `d=7 b=1: 2.049766610`; `d=8 b=1: 2.056584624`) | **PASS** |
| `WD2.4` | D | `baseR5` (`TandonDataLower.lean` `Trie7 5`) exact anatomy | `|I_0|=|X|=367`, aligned `|I_0 ∩ X|=32`, `fp=956`, `Aut`-overlap `364/367` | **PASS** |
| `WB2.1` | B | 17v `witness_wb_c2_c7c_d4_M17.json` + exact small `(C_7^c)^d` powers | 17v 0 conflicts (`17^{1/4}=2.030543`); exact CP-SAT `α((C_7^c)^2)=4`, `α((C_7^c)^3)=8`, `α(C_5⊠C_7^c)=4`, `α(C_5⊠(C_7^c)^2)=9` | **PASS** |
| `WB2.2` | B | Independent 3D projected integer IP (`T : ℤ_7^3 → {0..3}`) | Exact optimum `= 115` (`OPTIMAL`) | **PASS** |
| `WB2.3` | B | Independent `N=112` dihedral profile census & `R4` count | `133` profiles, `129` with `≥ 2` 33-bands, exact `max-consec-33` hist `{0:1,1:31,2:57,3:28,4:12,5:3,6:1}`, `R4 = 43` dihedral images | **PASS** |
| `WB2.4` | B | `P2` McCoy `ℤ/4ℤ` counterexample + real fitting rank sanity | `2·diag(2,2) = 0 mod 4` (McCoy rank `0`); explicit rank-3 real fitting matrices for `C_5` and `C_7^c` | **PASS** |

### Transparent Technical Audit Notes (Caught & Verified)
1. **Algebraic Identity `HetGao(J_out = A ∪ D, J_in = N) ≡ BPZTables.S2a`:** On `w = [319, 308, 6, 6, 0, 1, 1]`, Wedge C's 1-step `HetGao` output `[101785, 95008, 3696, 3696, 0, 616, 616]` equals **one step of `BPZTables.S2a`** verbatim (since `T2aList .N` already contains `[N,N], [A,A], [A,D], [D,A], [D,D]` giving `308² + 12² = 95,008`). Thus Wedge C's `2.056599295491` bound at `d = 6,144` is 100% mathematically sound AND is the exact global peak of `K4a(S3b(S2a^k))` (peaking at `k = 6`, dropping to `2.056598933` at `k = 7`), simplifying the Lean 4 proof directly to `S2a^6`.
2. **10th-Decimal Precision Fix on `320^{1/8}` (Caught by Pure Kernel):** Wedge C's markdown wrote `320^{1/8} = 2.056571189119201` (from a rounded `float`), whereas exact arbitrary-precision arithmetic gives `320^{1/8} = 2.0565711885957794...`. Lean 4's pure kernel rejected `2056571189119200^8 ≤ 320 · 10^{120}` and certified the exact 15-digit floor `2056571188595779 / 10^15` (and for `d = 6144`, the exact 15-digit floor `2056599295491104 / 10^15`).
3. **Minor Metadata Notes:** In `c2_highport_367_pool.json`, the true maximum `t2_ext` across all 126 verified crystals is **`243`** (even higher than `#398`'s `228`). In `WD2.1`, unconstrained enumeration over all `C(49,3)` 3-pair Dyck CFGs gives `224` `d=4` survivors (before symmetry/distinctness filtering to `48`), and still **exactly `0`** unambiguous `d=6` survivors — strictly strengthening the seal.

---

## 3. Pure-Kernel Lean 4 Verification ([Stage20C2.lean](file:///home/callard/shannon/research/02_discovery_stages/stage20/lean_proto/Stage20C2.lean))

- **Compilation Command:** `cd /home/callard/shannon && ~/.elan/bin/lake env ~/.elan/bin/lean research/02_discovery_stages/stage20/lean_proto/Stage20C2.lean` → **exit `0`, empty stdout/stderr (`0` warnings, `0` errors)**.
- **Axiom Audit (`#print axioms` piped via `--stdin`):** Every single one of the **27 public theorems** depends strictly on a subset of **`[propext, Classical.choice, Quot.sound]`** (`0` `sorryAx`, `0` `Lean.ofReduceBool`, `0` custom axioms).

| Theorem (`Stage20C2.*`) | Mathematical Statement | Wedge |
|---|---|---|
| `thmC2_c5_het_quad_lift` | `|U₁| · |U₂| ≤ 5 · α(G₁ ⊠ G₂)` for `U₁ ⊆ C₅ ⊠ G₁`, `U₂ ⊆ C₅ ⊠ G₂` | C |
| `thmD2_3_cyclic_2slab_c7` | `2 · α(G ⊠ C₇) ≤ 7 · α(G)` | D |
| `thmB2_cyclic_3slab_c7c` | `3 · α(G ⊠ C₇ᶜ) ≤ 7 · α(G)` | B |
| `thmB2_cyclic_2slab_c5` | `2 · α(C₅ ⊠ G) ≤ 5 · α(G)` | B |
| `thmC2_alpha_c5_c7c_pow4_ge_40` | `40 ≤ α(C₅ ⊠ (C₇ᶜ)⁴)` (40-vertex witness) | C |
| `thmC2_alpha_c7c_pow8_ge_320` | `320 ≤ α((C₇ᶜ)⁸)` (via `C₅²` lift) | C |
| `thmC2_c7c_lower_320` | `2056571188595779 / 10^15 ≤ Θ(C₇ᶜ)` (`320^{1/8}`) | C |
| `thmC2_alpha_c7c_pow7_ge_152` | `152 ≤ α((C₇ᶜ)⁷)` (heterogeneous `40 × 19` lift) | C |
| `thmC2_alpha_c5_c7c_pow5_ge_80` | `80 ≤ α(C₅ ⊠ (C₇ᶜ)⁵)` | C |
| `thmC2_alpha_c7c_pow10_ge_1280` | `1280 ≤ α((C₇ᶜ)¹⁰)` | C |
| **`thmC2_c7c_world_record_2056599295`** | **`2056599295491104 / 10^15 ≤ Θ(C₇ᶜ)` (`champR8` + `K4a(S3b(S2a^6))`, `d=6144`)** | **C** |
| `thmC2_c7c_strictly_beats_cycle1_and_complementLower` | Strictly beats BOTH `ComplementLower.lean` (`2.036699`) and `Stage20C1.lean` (`2.044638`) | C |
| `thmC2_alpha_c5_c7_pow4_ge_236` | `236 ≤ α(C₅ ⊠ C₇⁴)` (236-vertex 5-slice witness) | C |
| `thmA2_lemma_B32plus` | Convex, down-closed, `ℤ₇⁴`-invariant `R` with `max Σx ≥ 112` contains `(16/343)·1` (all slices `= 16`) | A |
| `thmA2_P2_ring_unit_fitting_transfer` | Unit-diagonal `G`-fitting `M = A * B` over ANY nontrivial commutative ring `R` reduces mod maximal `m` to `K = R/m` fitting matrix of rank `≤ r` (`Θ(G) ≤ r`) | A+B |
| `thmA2_P2_ring_unit_fitting_c7_ge_four` | Every unit-diagonal `C₇`-fitting matrix over ANY nontrivial commutative ring has factorization rank `≥ 4` | A+B |
| `thmA2_P2_nonunit_z6_unsound` | Over `ℤ/6ℤ`, `diag(2,3) = [2;3][4,3]` fits `⊥₂` with rank `1 < 2` (proving unit-diagonal necessity) | A+B |
| `thmA2_P4_stiffness_ceiling` | `0 < c ≤ ϑ(C₇ᶜ) → ϑ(C₇) ≤ 7 / c` | A |
| `thmD2_3_alpha_c5_c7_eq_7` | Exact `α(C₅ ⊠ C₇) = 7` | D |
| `thmD2_3_c5_c7_pow3_le_80_of_pow2_le_23` | `α(C₅ ⊠ C₇²) ≤ 23 → α(C₅ ⊠ C₇³) ≤ 80` | D |
| `thmB2_alpha_c7c_pow2_eq_4` | Exact `α((C₇ᶜ)²) = 4` | B |
| `thmB2_alpha_c5_c7c_eq_4` | Exact `α(C₅ ⊠ C₇ᶜ) = 4` | B |
| `thmB2_alpha_c5_c7c_pow2_eq_9` | Exact `α(C₅ ⊠ (C₇ᶜ)²) = 9` | B |
| `thmB2_alpha_c7c_pow4_ge_17` | `17 ≤ α((C₇ᶜ)⁴)` (17-vertex witness) | B |
| `thmB2_c7c_slicing_ceilings` | `α((C₇ᶜ)³) ≤ 8 → α((C₇ᶜ)⁴) ≤ 18 ∧ α(C₅ ⊠ (C₇ᶜ)³) ≤ 20` | B |
| `thmD2_1_dyck_ambiguity_witness` | Exact `d=6` Dyck ambiguity witness `[5,1,5,1,3,1]` over `[(1,3),(5,1),(6,3)]` | D |
| `thmD2_1_stacktop_pda_collapse` | Stack-top-conditioned PDA over `Q × Γ` obeys `vec d [] s₀ ≤ lam^d` | D |

---

## 4. Workspace Hygiene & Guardrail Audit (100% Clean)

- **Binary / Cache Scan:** `find /home/callard/shannon/research/02_discovery_stages/stage20 \( -type f -executable -o -name "*.pyc" -o -name "__pycache__" -o -name "*.olean" -o -name "_nvcc_tmp" \)` → **EMPTY** (`0` files).
- **Read-Only Path Integrity:** `git status --short ShannonC7 paper papers/arxiv_paper_c7_lower THEORY_LEDGER.md DEAD_ENDS_REGISTRY.md HANDOFF.md research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md research/02_discovery_stages/stage10..19` → **EMPTY** (`0` modified files).
- **GPU State:** `nvidia-smi --query-compute-apps=pid,used_memory --format=csv,noheader` → **EMPTY** (RTX 4090 100% idle).
- **Zero `/tmp` usage** across all Stage 20 scripts and audits.
