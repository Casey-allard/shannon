# Cycle 23 Gate Review — `@inventor-banach` (Target B — Continent #2)

**Submission:** [`cycle23_banach.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/cycle23_banach.md), [`verify_cycle23_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/verify_cycle23_banach.py), [`cycle23_banach_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/cycle23_banach_results.json)  
**Verdict:** **APPROVED (Continent #2 Closure `Thm B23.1`: 3-Point Terwilliger SDP $\vartheta_3$ Exact $\boxtimes$-Supermultiplicativity + `Thm B23.2`: Vrana $E_\alpha^{\mathrm{QR}}(G)$ & Vertex-Transitive Corner Collapse; `G1=True, G2=True, G3=True, G4=False` on Lovász Anchor)**

---

## 1. Independent Verification Summary

- Executed standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/banach/verify_cycle23_banach.py`:
  - **Runtime / Exit:** `25.84s` (`real 26.641s`), **exit `0`**, zero warnings, zero `__pycache__`.
  - **Coder Cross-Check (`#702` [`probe_terwilliger3pt_and_vrana_spectrum_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/coder/probe_terwilliger3pt_and_vrana_spectrum_results.json)):** Matches Probe 2 (`max |theta_3 diff| = 2.46e-06`).
  - **Gate Harness (`benchmark_kit.py` $\to$ `gate_harness.py`):**
    - Lovász Anchor: `FULL_PASS` (`1.82s`).
    - Explicit failures verified via `gate_harness.py`: `Terwilliger_3pt_SDP` (`G1=False, G2=False, G3=False, harness=FAIL`), `Vrana_QR_alpha0.5` (`G1=True, G2=True, G3=False, harness=FAIL`), `Vrana_TH_VP_alpha0.5` (`G1=False, G3=False, harness=FAIL`).

---

## 2. Gate, Calibration, & Guardrail Audit

1. **`Thm B23.1` (`M23-B1` $D_m \wr S_n$ 3-Point Terwilliger SDP $\vartheta_3$, Explicit Duals, & Supermultiplicativity Closure):**
   - Verified strong duality (`gap <= 3.8e-7`) across `C5` (`2.000000`), `C5_sq` (`5.000000`), `C7` (`3.000000`), `C7_compl` (`2.000000`), and `C7_sq` (`10.259286`), plus non-cyclic single-root Lasserre-1.5 (`C7*C7_compl = 7.000002`, `Haemers27 = 8.701562`, `K(7,3) = 14.999989`).
   - Exact $D_7 \wr S_2$ `aut_perms` implementation `solve_c7sq_k4_cut()` tightens `C7_sq` with the $K_4$-clique block to `10.009868` (noting `d_wr_s_orbits`'s `canon3` uses unordered pair-orbit multisets matching Probe 2, while `solve_c7sq_k4_cut` builds the full group explicitly).
   - **Proved Exact $\boxtimes$-Supermultiplicativity:** $(M_A^+ \otimes M_B^+,\; M_A^- \otimes (M_B^+ + M_B^-) + M_A^+ \otimes M_B^-) \succeq 0$ (`M_AB^- min_eig = -2.87e-09`) proves $\vartheta_3(G \boxtimes H) \ge \vartheta_3(G)\vartheta_3(H)$, causing simultaneous failure of `G1` (`C5: 2.000000 < sqrt5`, `C7_sq: 10.259286 < 367^{2/5}`), `G2` (`C7*C7c = 6.000001 < 7`), and `G3` (`C5_sq: 5.0 > 4.0`, `C7_sq: 10.259286 > 9.0`, `C7*C7c: 7.000002 > 6.0`), together with the $O(1/n)$ `Rule #1` single-root collapse (`Zm_dual` DC concentration, `Zp_dual` on `K_mid25=93.64`).
2. **`Thm B23.2` (`M23-B2` Vrana (2021) $E_\alpha^{\mathrm{QR}}(G)$ & Convex-Corner Interpolations):**
   - Proved $E_\alpha^{\mathrm{QR}}(G) \ge \vartheta(G)$ monotonically for $\alpha \in \{0.10, 0.25, 0.50, 0.75, 1.00\}$ via edge-orbit basis reduction (justified by convexity of $\operatorname{Tr}(\rho^{1/\alpha})$ and verified via `lov_b == theta` to `< 1e-6`), exceeding $\bar\chi$ at $\alpha=0.50$ on `C7` (`4.3318 > 4`), `C7_sq` (`18.7645 > 14`), and `Haemers27` (`19.2857 > 9`) (`G3=False`, `harness=FAIL`).
   - Proved vertex-transitive corner collapse $f_1^{1-\alpha} f_2^\alpha$: by `Thm A23.1`, `TH<->Haemers` (`3.407614` on `C7`) and `TH<->QSTAB` cannot drop below $\vartheta$ on cycles, while `TH<->VP` (`3.154838` on `C7`) fails `G1` (`C5=2.114743 < sqrt5`) and `G3` (`C5_sq=5.0 > 4.4721`, `C7_sq=10.491385 > 9.9530`).
3. **Controls:** Verified `C5, C5_sq, C5^4_lin25(25), C5^6_lin125(125), Haemers27, K(7,3), C7_compl`, Alon (1998) soundness, and `Rule #1`.

---

## 3. Constructive Assessment & Mutation Note

- **Anti-Treadmill Compliance:** Cleanly retires both halves of Continent #2 (single-root 3-point Terwilliger SDPs and Vrana $E_\alpha^{\mathrm{QR}}$ / convex-corner interpolations) with constructive dual/product counterexamples and zero false `G4` claims.
- **Cycle 24 Direction:** Endorse extracting the `K_mid_25` (`{2,5}^n`) dual signal observed in `Zp_dual` (`93.64` on `C7_sq`) into any multi-root or Fourier-coupled invariant, rather than single-root Lasserre/Terwilliger conditioning or scalar Vrana interpolations.
