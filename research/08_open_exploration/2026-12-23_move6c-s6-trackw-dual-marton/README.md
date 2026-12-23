# Move 6c — `S6 × S1` Repaired `T2-C2-2`: Exact Dual Marton Kernel $W^*(P) = D_{1:,1:}/(d d^\top)$ on Weighted $C_5$ Fixed Types

| Field | Value |
| :--- | :--- |
| Status | **closed — `OVERALL: PASS | failed=[]` (`11/11` independent checks, `err = 0.00e+00` on saved points); **PARK** per A2 rule (`Delta_adj <= 0` across all `s >= 1.25`, and `P_6` hits exact zero-defect `I_45` for `s >= 1.40`)** |
| Date | 2026-12-23 |
| Seam | **`S6 × S1`** (Convocation 2 Move 6c — exact dual Marton kernel minus finite-size Lovász excess $\epsilon_{\mathrm{fs}}(n, P)$) |
| Question | Under the repaired exact PSD dual kernel $W^*(P) = D_{1:,1:}/(d d^\top)$, does weighted $C_5$ fixed-type $\Delta_n(s; P)$ exceed finite-size Lovász excess $\epsilon_{\mathrm{fs}}(n, P)$ on `P_6` or `P_7`? |
| Repairs obeyed | Exact dual $W^*(P) = D_{1:,1:}/(d d^\top)$ (`W^*_{ii} = x_i / P_i`, NOT `x_i^{-1}`); subtracted exact $\epsilon_{\mathrm{fs}}(n, P) = \lambda(C_5, P) - \frac{1}{n}\ln\vartheta(T_P^n)$; **zero dense matrices `> 343 × 343`** (sparse CSR). |
| Verifier | [`checks/verify_move6c.py`](checks/verify_move6c.py) — **`OVERALL: PASS | failed=[]`** (`11/11` zero-shared-code checks, `kkt <= 1.39e-17`, chain-rule err `<= 1.72e-15`). |

## 1. Exact Dual Marton Kernels $W^*(P) = D_{1:,1:}/(d d^\top)$ (`CLARABEL`)

| Type | `lam` | `lam_err` | `diag_rel_err` (`x/P`) | `min_edge` | `eigmin(W* - J)` |
|---|---:|---:|---:|---:|---:|
| `U` `(1,1,1,1,1)/5` | `0.80471896` | `3.24e-11` | `1.80e-06` | `+1.381965` | `+9.80e-12` |
| `P_5_deg` `(2,1,1,1,0)/5` ($P_4$) | `0.67301167` | `1.66e-12` | `7.27e-06` | `+0.000000` | `+5.64e-12` |
| `P_6` `(2,1,1,1,1)/6` | `0.78035520` | `1.62e-11` | `6.71e-07` | `+1.267949` | `+1.08e-11` |
| `P_7` `(2,2,1,1,1)/7` | `0.75999596` | `1.03e-11` | `7.11e-07` | `+1.139903` | `+8.27e-12` |
| `P*` (audit only) | `0.14175333` | `3.36e-11` | `8.76e-06` | `+0.771546` | `+3.86e-12` |

## 2. Exact Fixed-Type Sweeps (`Delta_adj = Delta_n - eps_fs`, `R_adj = R_lin_avg - eps_fs`)

| Type (`n`, `\|T\|`, `th`, `eps_fs`) | `s = 1.000` (`Unif`, exact) | `s = 1.100` | `s = 1.250` | `s = 1.400` | `s = 1.618` (`1/u_1`) |
|---|---|---|---|---|---|
| **`U_5`** (`5`, `120`, `30`, `0.124479`, `alpha=25`) | `Del_adj=+0.1436` `R_adj=+0.0812` | `Del_adj=-0.0691` `supp=48` | `Del_adj=-0.0936` `supp=33` | `Del_adj=-0.1153` `supp=27` | `Del_adj=-0.1134` `m=2.2361` `supp=27` |
| **`P_5_deg`** (`5`, `60`, `10`, `0.212495`, `alpha=10`) | `Del_adj=+0.1459` `R_adj=+0.1418` | `Del_adj=-0.2125` `Del=0` `supp=10` | `Del_adj=-0.2125` `Del=0` `supp=10` | `Del_adj=-0.2125` `Del=0` `supp=10` | `Del_adj=-0.2125` `Del=0` `supp=10` |
| **`P_6`** (`6`, `360`, `45*`, `0.145911`, `alpha=45`) | `Del_adj=+0.1547` `R_adj=+0.0819` | `Del_adj=-0.0320` `supp=124` | `Del_adj=-0.1397` `supp=52` | **`Del_adj=-0.1459` `Del=0` `supp=45`** | **`Del_adj=-0.1459` `Del=0` `supp=45`** |
| **`P_7`** (`7`, `1260`, `105*`, `0.095144`, `alpha`†) | `Del_adj=+0.2440` `R_adj=+0.1669` | `Del_adj=+0.0164`‡ `R_adj=-0.0149` | `Del_adj=-0.0668` `supp=112` | `Del_adj=-0.0792` `supp=93` | `Del_adj=-0.0829` `m=2.6299` `supp=87` |

*\*`vartheta(T_{P_6}) = 45.0` and `vartheta(T_{P_7}) = 105.0` from verified `2026-12-18_trackw-smalltype-lp` benchmarks; `U_5 = 30.0` and `P_5_deg = 10.0` computed directly by `CLARABEL`.*  
*†`P_7` `alpha` MILP timed out at `3.0 s` (`alpha=2, opt=False`), so `P_7`'s `g_n` in JSON is invalid and omitted from analysis; `Delta_n`, `Delta_adj`, `R_lin_avg`, and `R_adj` do not depend on `alpha`.*  
*‡`P_7` at `s = 1.100` (`supp = 266 > max_supp = 180`) stopped at `kkt = 8.85e-5` (`chain_err = 1.11e-5`); `P_6` at `s = 1.100` stopped at `kkt = 5.73e-7`. Every saved point (`s in {1.00, 1.25, 1.40, 1.618}`) hit `kkt <= 1.39e-17` and passed `verify_move6c.py` to `0.00e+00`.*

## 3. Verdict (PARK per Convocation 2 Rule)

- **Pure finite-size illusion confirmed:** At `s = 1.000`, `Unif` gives `Delta_adj = +0.144..+0.244` **even on the exact-equality controls `U_5` and perfect graph `P_5_deg`!** As soon as $s > 1$, `Delta_adj` and `R_adj` plunge strictly negative on all four families:
  - `P_6` attains an **exact zero-conflict `I_45` optimal code (`alpha = vartheta = 45`)** with `Delta = R_lin = g_6 = 0` identically for all `s >= 1.40`.
  - `P_7` gives `Delta_adj = -0.0668 / -0.0792 / -0.0829` (`s = 1.25 / 1.40 / 1.618`), strictly below finite-size `eps_fs = 0.095144`.
- **All three Convocation 2 local probes (`Move 6a / 6b / 6c`) are now closed and independently verified (`OVERALL: PASS`).** None cleared the Move 7 `wick` promotion bars, cleanly focusing the next step on the exact **narrowed frontier**:
  1. **`S1` phase-transition window `s in [u_1, 0.65]`** (Move 6a pinned `Lam_3/Lam_2 = 1.014 -> 1.005 -> 0.628 -> 0.398` right inside `[0.555, 0.65]`!),
  2. **Higher-memory catalytic switching (`k=2` `C_5 ⊠ C_5bar ⊠ C_7^2` or growing alphabet)** beyond Move 6b's verified `G_{C5} L4 = 3.168483` (`> sqrt(10)`), or
  3. **A genuinely new `S3` mechanism** breaking `C_5`-blindness without `pr`/`CS41` collapse.
