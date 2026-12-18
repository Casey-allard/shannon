# Surgical Obstruction Diagnosis — Track Spectrum (Generation 15, Phase C)

**Target Audited:** [`gen15_spectrum_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/spectrum/gen15_spectrum_report.md) (`#237`, `Thm S45–S47`).
**Independent Audit Script:** [`audit_gen15_spectrum_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/redteam/audit_gen15_spectrum_a.py) (`6s`, single-threaded, `2 GiB`, `-u -W error`, exit `0`).

---

## Verdict Summary

| Result | Status | Independent Verification |
|---|---|---|
| **`Thm S45(a)–(b)`** (Zero-Computer Contraction & $d=4$ Wall) | **VERIFIED — LANDMARK TIER 2** | 6-line $W_1$-contraction / $X_1^*$-lifting proof airtight; exact single-shift screening `0/2` ($d=1$), `4/7` ($d=2$), `13/16` ($d=3$); `C_5` gate exact (`(2), (0,2)` infeas, `(1,2)` feas); exact $d=4$ wall in $\vartheta_{\mathrm{zero}}(\mathcal{I}_d)$ (`1.000, 5.312, 32.641 < th^d` vs exact `121.152193 == th^4`, `401.942659 == th^5`); joint `LP_3^{act}(C_7^2)` strictly infeasible even omitting $\mathcal{I}_2$ |
| **`Thm S45(c)`** (Full 30-Orbit `LP_3^{act}(C_7^4)` Infeasibility) | **PROVISIONAL — REQUIRES FARKAS CERTIFICATE (`G15-S2`)** | Reduction valid (pin DFT sign convention on L57!); **must attach exact Farkas dual certificate ($v^\top A_{\mathrm{eq}} \ge 0$, $v^\top b_{\mathrm{eq}} < 0$) from `G15-S2`** before banking as a formal pure-LP proof of $\mathrm{Las}_2^+(C_7^4) < \vartheta^4$ |
| **`Thm S46(a)–(c)`** (Pure 4-Pt Break, $N_+$ Congruence, `S37(e)` Rescue) | **VERIFIED — LANDMARK TIER 2** | `S_n` 0 triangles ($n=2,3,4$); `[(2,3),(3,3)] == 11.006916` vs `[(2,2),(2,3),(3,3)]` `Las_2^+ = 10.991999`, fully unsigned `Las_2 = 10.998603 < th^2` (clarify $y_2 \ge 0$ vs fully unsigned!); exact $N_+$ block-congruence `0.00e+00` (`det(T)=+-1`); exact $\beta_{S37} = 1/\rho_1$: `0.723607` ($C_5$), `0.591009` ($C_7$) |
| **`Thm S47`** (2-Core Census & Negative DRY Gate) | **VERIFIED — TIER 2 BANKABLE** | Exhaustive `2,200` triangles, `9` self-triangle orbits, `23` active triangle 2-orbit pairs, `0` strict 3-orbit 2-cores, `{(0,0,2,2),(0,1,1,2)}` exact `60` pairs & $\vartheta_{\mathrm{zero}} = 106.9448$; DRY veto fully justified |

---

## Surgical Obstruction Diagnoses & Phase D Targets

### Diagnosis 1 — Mandatory Farkas Certification & DFT Sign Pin for `Thm S45(c)`
- **Gap Found:** `Thm S45(c)` currently relies on a single `HiGHS Status 8` (`171s`, `4 GiB`) primal-infeasibility flag on `LP_3^{act}(C_7^{\boxtimes 4})`. A formal pure-LP proof of $\mathrm{Las}_2^+(C_7^{\boxtimes 4}) < \vartheta(C_7)^4$ requires an **explicit, independently verifiable Farkas dual vector** $v$ satisfying $v^\top A_{\mathrm{eq}} \ge 0$ (accounting for $A_{\mathrm{ub}}$ rows too!) and $v^\top b_{\mathrm{eq}} < 0$ verified to machine precision (`G15-S2`).
- **Sign Convention Pin (L57):** For standard DFT $\widehat{f_s}(\chi) = \sum_t f_s(t) e^{-2\pi i \chi \cdot t / 7}$, the symmetry $f_s(-s-t) = f_s(t)$ makes $e^{\mathbf{-}i\pi\chi\cdot s/7}\widehat{f_s}(\chi) = \sum_t f_s(t)\cos(\pi\chi\cdot(2t+s)/7)$ purely real (with $+2\pi i$ DFT it is $e^{+i\pi\chi\cdot s/7}$); pin the sign convention explicitly!

### Diagnosis 2 — Clarifying Unsigned `Las_2` in `Thm S46(a)` (`10.997884` vs `10.998603`)
- Independent `CLARABEL` verification of `[(2,2),(2,3),(3,3)]` on $C_7^{\boxtimes 2}$ confirms `Las_2^+ = 10.991999 < th^2`, and with **all** $y_2, y_3, y_4$ completely unsigned gives **`10.998603 < th^2`** (vs report `10.997884`, `7.2e-4` lower — likely keeping $y_2 \ge 0$ while freeing $y_3, y_4$). Both strictly break $\vartheta^2 = 11.006916$, confirming the pure 4-point break; please state exact nonnegativity constraints on $y_2$ vs $(y_3, y_4)$ in Phase D.

### Diagnosis 3 — Crucial Asymptotic Distinction (`Thm S45(c)` $\beta = 1$ vs `G15-S1` $\beta < 1$)
- **Root Mechanism:** `Thm S45(c)` only forbids exact equality $\mathrm{Las}_2^+(C_7^{\boxtimes 4}) = \vartheta(C_7)^4$ (where $\beta = 1$ enforces exact active-zeroing $\widehat{y_2}|_{\mathcal{A}_4} = 0$). By contrast, any fixed $\beta > 0$ in `Thm S37(e)` yields $(N y_1)^{1/n} \to \vartheta(C_7)$ with strictly positive active eigenvalues $A(\chi) \ge (1-\beta)y_1 > 0$.
- **Phase D Target:** Integrate **`G15-S1`** (FULL $C_7^{\boxtimes 3}$ connected-$y_4$ rescue of `S37(e)` at $\beta = 0.591009$) & **`G15-S2`** (exact machine-verified Farkas dual certificate + minimal infeasible cross-weight subset $|\mathcal{S}^*|$ of `LP_3^{act}(C_7^{\boxtimes 4})`) into `Thm S45(c)'` and `Thm S46(c)'`.
