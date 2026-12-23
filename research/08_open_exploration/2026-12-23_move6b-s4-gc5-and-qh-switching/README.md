# Move 6b — `S4` Repaired `T1-C2-L`: Twisted-Transpose Valid-Matrix `G_{C5}` & `C_5 ⊠ C_5bar ⊠ Q_H` Switching

| Field | Value |
| :--- | :--- |
| Status | **closed — `OVERALL: PASS | failed=[]` (`19/19` independent checks); genuine multi-step non-Perron climb verified (`G_{C5}`: `3.0000 -> 3.1635 -> 3.1685`, `C_5;Q_H`: `4.0000 -> 4.0153`), but below A2's Move 7 promote bars (`3.2075` / `3.2237` / `4.50`)** |
| Date | 2026-12-23 |
| Seam | **`S4`** (Convocation 2 Move 6b — valid-matrix-only, **zero local-clique / `sum(M)` polytope LP**) |
| Question | Does twisted-transpose-closed (`P_3 M^T P_3^{-1}`) valid-matrix switching on `G_{C5}` (`L=3, 4`) or `C_5 ⊠ C_5bar ⊠ Q_H` (`L=2`) beat `3.2075` / `3.2237` or `4.5826`, and where does cutting-plane valid-matrix `lyap_ub` settle? |
| Closed assumptions broken | `NonPerronBarrier.lean` (single Perron matrix) and `stage22`'s `C_5, k=1` `JSR=3.0` claim; also obeys Convocation 2's red-team ban on local-clique/`sum(M)` polytope LPs. |
| Verifier | [`checks/verify_move6b.py`](checks/verify_move6b.py) — **`OVERALL: PASS | failed=[]`** (`19/19` zero-shared-code checks, incl. exact twisted transpose + explicit 0-conflict closed-walk expansion in $C_5^{2,3,4}, C_7^{2,3,4}, Q_H^{2,3}$). |

## Summary Table (All Valid `D_5 + twisted-transpose`-Closed Pools)

| Family | `\|V\|` | `base` (MILP opt) | `pool` (`D_5+tw`) | `L=1` | `L=2` | `L=3` | `L=4` | `lyap_ub` (all pool) | Benchmark / Note |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`C_5 ⊠ C_5bar ⊠ C_5`** (control) | 125 | 24 (31) | 215 | `2.093833` | **`2.147899`** | `2.133656` | `2.147899` | `3.204805` | `<= sqrt(5) = 2.236068` (pass!) |
| **`G_{C5} = C_5 ⊠ C_5bar ⊠ C_7`** | 175 | 35 (50) | 405 | `3.000000` | **`3.163509`** | `3.145858` | **`3.168483`** | `4.808359` | Beats `sqrt(10)=3.1623` (`L=2,4`); `< 3.2075 / 3.2237` |
| **`C_5 ⊠ C_5bar ⊠ Q_H`** (bitmask LS) | 1,225 | 38 (LS*) | 425 | `4.000000` | **`4.015320`** | `4.012576` | — | `6.411145` | Implied $C_7$: `3.040461`; `< 4.50 / 4.5826` |

*\*`Q_H` (`deg=26, alpha=4, vartheta=5.21675476`) has `1,379` maximal cliques (`> 200` guard), so Part C used pure Python-int bitmask randomized greedy + 1-swap local search (45 queries + 10 twisted-Gram rounds).*

## Key Findings

1. **Verified multi-step non-Perron climb in `G_{C5}`:** Closed-walk expansion verified **0 conflicts** in $C_7^{\boxtimes L}$ for all winning words (`L=2`: `rho = 3.163509`, `trace = 9`; `L=3`: `rho = 3.145858`, `trace = 39`; `L=4`: **`rho = 3.168483`**, `trace = 100` — **strictly beating $\alpha(C_7^2)^{1/2} = \sqrt{10} = 3.162278$** via a `k=1` 5-state switching cycle!).
2. **Twisted-transpose symmetry verified on all 3 families:** `tau(u, v, x) = (3v mod 5, 3u mod 5, x)` preserves 0 conflicts and acts exactly as `M -> P_3 M^T P_3^{-1}`.
3. **Common quadratic Lyapunov `lyap_ub` is too loose on full `D_5 + tw`-closed pools** (`3.2048` on $C_5$ where JSR $\le 2.2361$; `4.8084` on `G_{C5}`; `6.4111` on `C_5; Q_H`), so it does **not** certify a tight upper wall on `G_{C5}` — only a polytope / Barabanov / Gripenberg JSR algorithm would tighten it.
4. **Honest branching verdict (vs. Convocation 2 Move 6b rules):** Neither `G_{C5}` (`L=3: 3.1459 < 3.2075`, `L=4: 3.1685 < 3.2237`) nor `C_5; Q_H` (`L=2: 4.0153 < 4.50`, bitmask LS only) cleared the Move 7 `wick` promotion threshold. Move 6c (repaired dual Marton Track W on `P_6 / P_5`) is the remaining untried Convocation 2 local move.
