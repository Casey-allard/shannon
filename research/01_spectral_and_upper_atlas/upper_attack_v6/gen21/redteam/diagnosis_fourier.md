# Generation 21 Phase A — Red-Team Surgical Diagnosis (Track Fourier, `#344`)

**Independent Audit Script:** [`audit_gen21_fourier_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/redteam/audit_gen21_fourier_a.py) (**`0.81s`**, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero imports from `fourier`/`oracle`).

---

## 1. Verdict Summary
- **`Thm G67(a)–(c)` (Linear Dual-Distance Dichotomy & $-\frac{1}{7}$ Negative-Coset Conspiracy Law):** **100% PASS.**
  - Independently certified $\kappa_7(1..4) = [0.301417, 0.635964, 0.635964, 0.876840]$ vs $C_5$ Gate `G1` $\kappa_5(2..4) \equiv 1.000000$ (noting `U_3^\perp` induces $7 C_7$, giving $\vartheta = 7\vartheta(C_7)$ exact!).
  - Independently verified GV edge distance `0.25621`, `2m = 12` single-edge (`-0.19080`) & Gaussian paired (`-0.01371`) exponents on $\mathcal{E}_{\mathrm{GV}}$, exact `rfftn == full fftn` symmetry on `Rand(8,3)`, and the exact $-\frac{6\cdot 7^{r-1}}{7^r-1}(1 - \frac{7^r}{(1+2\beta)^n})$ codim-1 conspiracy identity exhaustively across all codim-1 subcodes of `EF(5,2)` & `EF(7,3)` (`< 1e-13`).
- **`Thm G68(a)–(b)` (Exact $S_n \times \{\pm 1\}$ Schrijver Scaling & `n=7` Extinction):** **100% PASS.**
  - Rebuilt the $S_n \times \{\pm 1\}$ DP character-matrix engine from scratch and cross-checked against zero-orbit-trust unreduced LPs on $C_7^3, C_7^4, C_5^4$ (`< 1e-11`).
  - Confirmed peak strict drop at $n = 5$ (`2.867%`), drop at $n = 6$ (`0.712%`), exact extinction at $n = 7, 8$ (`0.000%`, `#neg_b = 0`), `100.0000%` purely radial capture, $C_5$ Gate `G1` `0/6` strict drops (`n = 3..8`), codim-2 `ovlp33` drop (`0.285%`), and `0.000%` on BOTH Gen 19 and Gen 21 `U6_nb` matrices.

---

## 2. Minor Precision Polish for Phase D (`F21-1`)
- **`F21-1` (`gen21_fourier_report.md` L15):** When bounding $|C_n|^{1/n} \le \vartheta(C_7)\cdot \kappa_7(w_0)^\eta$ for disjoint dual codewords of weight $\le w_0$, write $\kappa_q^{\le}(w_0) := \max_{1 \le w \le w_0} \kappa_q(w)$ (monotone for $w \le 4$: `0.3014 <= 0.6360 <= 0.6360 <= 0.8768`, so $\kappa_7^{\le}(w_0) = \kappa_7(w_0)$ for $w_0 \le 4$; writing $\max_{1 \le w \le w_0}$ makes the statement unconditionally exact for arbitrary $w_0$).
- No soundness blockers; proceed with Phase B/D (`#345`).
