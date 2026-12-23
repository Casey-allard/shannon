# Chunk 21 — `Beta-F13-Splitting-Prime-Audit` Report

- **Date:** 2026-12-23
- **Runtime:** `2.052 s` (single-threaded, `< 35 MB` RAM)
- **`results.json` SHA-256:** `f91564fc99fb95d08206bfba26ab9b92df679e6b80529cdbecacf96ad3daf191`

## 1. Part A — Splitting Primes `p in {13, 29, 41, 43}` (`p == +/-1 mod 7`)

| `p` | `p mod 7` | `r` roots (`x^3-x^2-2x+1`) | `C_7` min rk (`I+cA`) | `Cbar_7` min rk (`I+cA`) | `best_c(Cbar_7)` | `Cbar_7` sym circ rk=3 |
|---:|---:|---|---:|---:|---|---:|
| 13 | 6 | `[3, 5, 6]` | 5 | 4 | `[3]` | 3/169 |
| 29 | 1 | `[11, 22, 26]` | 5 | 5 | `[11, 22, 26]` | 3/841 |
| 41 | 6 | `[4, 11, 27]` | 5 | 5 | `[4, 11, 27]` | n/a |
| 43 | 1 | `[24, 28, 35]` | 5 | 5 | `[24, 28, 35]` | n/a |

## 2. Part B — `C_7^2` and `Cbar_7^{*2}` (`49x49`) Over Splitting Primes

- `C_7^2` `F_13` 2-orbit sweep (`I + a A_1 + b A_2`, 169 mats): min rank = `25` at `[[8, 12], [9, 3], [11, 4]]`
- `C_7^2` `I + c A(C_7^2)` min ranks: `p=13:37`, `p=29:41`, `p=41:41`, `p=43:41`
- `Cbar_7^{*2}` `I + c A` min ranks: `p=13:37`, `p=29:40`, `p=41:41`, `p=43:41`
- `Cbar_7^{*2}` `M_13 kron M_13` (`sym_circulant_[1, 0, 2, 10, 10, 2, 0]`): exact rank `9`
- `Cbar_7^{*2}` `M_29 kron M_29` (`sym_circulant_[1, 0, 10, 17, 17, 10, 0]`): exact rank `9`
- `F_13` perturbations: single (`84`) min rank = `9`; pair (`126`) min rank = `9`

## 3. Part C — Bukh–Cox Floor & Verdict

- Bukh–Cox floor: `minrk_F(C_7^2) >= ceil(3.5^2) = 13` > `vartheta(C_7)^2 = 11.006916`
- Min rank found on `C_7^2`: `25` (`< 16`: `False`)
- Min rank found on `Cbar_7^{*2}`: `9` (`< 9`: `False`)
