# `r2_p2_w14` — `G_27` Positive-Control Calibration of Pod 2 Asymmetric Corner Families

**Pod:** `pod2_vrana` | **Status:** `computer-assisted (exact arithmetic)` (`is_candidate: false`, `gate_passed: false`)  
**Closest obstruction buckets:** `2, 3, 16, 29, 30, 33, 36, 37` (New Exclusions 1–3 honored; `p2_w11` marked retired control only)  
**Files:** [script.py](script.py), [output.json](output.json), [submission.json](submission.json), [README.md](README.md)

## Executive Result

**0 of 15** audited Pod 2 corner families/controls is a valid non-Haemers functional detecting Haemers' strict gap $\Theta(G_{27}) \le 7 < 9 = \vartheta(G_{27})$, and **0** valid non-Haemers families reach $\phi(G_{27}) \le 7$. The only two entries reaching $7$ are the Haemers rank positive control itself (Buckets 2/16) and Bucket 30 diagonal-slice `Clique3`/`P_3` $k$-tensors, both of which collapse to $\mathcal{H}_f^{\mathbb{F}}(C_7) = 3.5 > \vartheta(C_7)$.

All **24/24** `CLARABEL` SDP solves are `optimal` and clear Gate v8 receipt tolerances:
- worst `min_dual_eig`: `-1.261e-10` (threshold `>= -1e-9`)
- worst `max_eq_residual`: `2.277e-10` (threshold `<= 1e-8`)
- worst `duality_gap`: `9.037e-09` (threshold `<= 1e-7`)
- `SCS` cross-check diff: `9.230e-10` (`G_27`), `1.359e-11` (`G_27_bar`)

---

## 1. Exact Ground Truth & Haemers Rank Positive Control (`computer-assisted (exact arithmetic)`)

- **`G_27 = complement(Schläfli) = SRG(27, 10, 1, 5)`** (spectrum `10^1, 1^20, (-5)^6`):
  - $\alpha(G_{27}) = 6$ (witness `[5,11,15,19,22,24]`), $\omega(G_{27}) = 3$, $\bar{\chi}_f(G_{27}) = 9.0$, $\vartheta(G_{27}) = 9.0000000009$ (`SCS`: `9.0000000000`).
  - **Exact Haemers rank:** $\operatorname{rank}_{\mathbb{F}}(I - A(G_{27})) = \mathbf{7}$ over **all** of $\mathbb{Q}$, $\mathrm{GF}(2)$, $\mathrm{GF}(3)$, $\mathrm{GF}(5)$, $\mathrm{GF}(7)$, and $\mathrm{GF}(11)$ (with $\min_c \operatorname{rank}(I + cA) = 7$ at $c = -1 \bmod p$).
  - Disjoint union `G_27 ⊔ K_1`: $\alpha = 7$, $\vartheta = 10.0000000000$, $\operatorname{rank}_{\mathbb{F}}(I - A) = 8$ over $\mathbb{Q}, \mathrm{GF}(2..11)$.
- **`G_27_bar = Schläfli = SRG(27, 16, 10, 8)`** (spectrum `16^1, 4^6, (-2)^20`):
  - $\alpha(\overline{G_{27}}) = 3$ (witness `[0,10,15]`), $\omega(\overline{G_{27}}) = 6$, $\bar{\chi}_f(\overline{G_{27}}) = 4.5$, $\vartheta(\overline{G_{27}}) = 3.0000000000$ (`SCS`: `3.0`).
  - Complement duality forces any functional with $\phi(G_{27}) \le 7$ to satisfy $\phi(\overline{G_{27}}) \ge 27/7 = \mathbf{3.857143} > 3.0 = \vartheta(\overline{G_{27}})$.
  - Note: $\operatorname{rank}_{\mathbb{F}}(I + 2^{-1} A(\overline{G_{27}})) = 7$ over $\mathrm{GF}(3,5,7,11)$ (at $c = 2,3,4,6$), while $\operatorname{rank}_{\mathbb{Q}}(I - A) = 27$ and $\min_c \operatorname{rank}_{\mathrm{GF}(2)}(I + cA) = 27$.
- **Contrast on `C_7`:** $\operatorname{rank}_{\mathbb{Q}}(I - A(C_7)) = 7$, $\min_c \operatorname{rank}_{\mathrm{GF}(p)}(I + cA(C_7)) \in \{5, 6, 7\}$ (`5` at $\mathrm{GF}(7), c=3$), fractional Haemers $\mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2 = 3.5 > \vartheta(C_7)$ (Buckets 2/16).

### Exact Embeddings & Co-homomorphisms (`verify_cohom`-verified)
- **Induced subgraphs:** `G_27` and `G_27_bar` each contain **2,592** induced $C_5$s; no induced $P_6$, $C_7$, or $\overline{C_7}$ was found (`node_limit = 100k–200k`, search not claimed exhaustive for absent subgraphs).
- **Co-homomorphisms into `G_27`:** all **12/12** tested graphs embed (`Kbar_3, Kbar_4, Kbar_6, P_6, C_5, C_7, Cbar_7, C_9, Cbar_9, Pet, Petbar, Paley(17) <= G_27`, all with explicit witnesses in `output.json`).
- **Co-homomorphisms into `G_27_bar`:** `Kbar_3, P_6, C_5, Cbar_7, Cbar_9, Petbar <= G_27_bar` (6/12); `Kbar_4, Kbar_6, C_7, C_9, Pet, Paley(17) <= G_27_bar` are **exhaustively false**.
- **Co-homomorphisms out of `G_27`:** **0/9** (`G_27 <= H` is **exhaustively false** for all of `P_6, C_5, C_7, Cbar_7, C_9, Cbar_9, Pet, Petbar, Paley(17)`). For `G_27_bar`, `C_5, Cbar_7, Cbar_9, Petbar` are exhaustively false; the remaining 5 hit the 40k node cap.
- **Strong-product anchors:** $\alpha(G_{27} \boxtimes \overline{G_{27}}) = 27$ (diagonal), $\alpha(C_5 \boxtimes G_{27}) = 13$ (exact MILP, pinch `5.813777` at $\phi(C_5)=\sqrt{5}$), $\alpha(C_5 \boxtimes \overline{G_{27}}) = 6$ (exact 1-line proof: $2\cdot 3 = 6 \le \alpha \le \lfloor 3\sqrt{5}\rfloor = 6$, explicit 6-set verified).

---

## 2. Full Audit Table — Pod 2 Corner Families on `G_27` & `G_27_bar`

| Family (Workers) | Pod 2 Status | `G_27` Value | `G_27_bar` Value | `< 9`? | `≤ 7`? | Haemers Collapse? | Exact Verdict |
|---|---|---:|---:|:---:|:---:|:---:|---|
| **Haemers rank (Buckets 2, 16)** | Closed positive control | `7` | `≥ 3.857143` | YES | YES | **YES** | Positive control only; collapses to `H_f^F(C_7)=3.5` |
| **Minimal frustum `K(r_0), P_{Gbar}(r_0)`** (`r2_p2_w01, w09, p2_w18`) | Surviving template (no global closure) | free `1/r_0 ∈ [6,9]` | free `1/r_0' ∈ [3,4.5]` | NO | NO | NO | `r_0=1/7` externally injected; `v_top(7)` stays **on `TH(G_27)`** (`1.000000000030` = $\frac13\cdot\frac13\mathbf{1}+\frac23\mathbf{1}_{I_6}$); `G_27_bar ⊔ K_1` leaks `9/7 = 1.285714 > 1` |
| **`P_G^{C_5}` (`QSTAB + C_5 ≤ √5`)** (`r2_p2_w02`) | Proved on `C_7 ⊠ Petbar` | `9.000000` | `4.500000` | NO | NO | NO | Zero tightening vs `QSTAB` (`5/3 < √5` and `5/6 < √5`) |
| **`B_5^*` / `S_1`-dual / `ε`-PSD / nonneg `S_1`** (`r2_p2_w03`) | Killed (matrix) / non-pinning (scalar) | `9.000000` (`nonneg`: `9.000000`) | `5.400000` (`nonneg`: `4.500000`) | NO | NO | NO | Relaxing PSD moves **up** (`ε`-slope `+0.000513` on `G_27`, `+18.0002` on `G_27_bar`); `n^{-γ}` fails `Kbar_2` |
| **`EXTENDED_17` poset LP & `Paley(17)`** (`r2_p2_w04, w10, p2_w17`) | Feasibility map | `[6.0, 9.0]` | `[3.0, 4.5]` | NO | NO | NO | Bare/TH poset axioms cannot force `< 9` or `> 3` |
| **Non-DD bilinear `‖B‖_op` & Regime 2a** (`r2_p2_w05`) | Proved collapse / killed | `9.000000` (all 3 modes) | `5.400000` (all 3 modes) | NO | NO | NO | `edge_skew`, `all_skew`, `complex_sym` all `≥ 9.0`; Regime 2a collapses to `TH(Gbar)=9` |
| **Non-scalar `k×k` `K_P` (`PPT*`)** (`r2_p2_w06`) | Proved Factorization Theorem | `9.0000000009` (`c·9`) | `3.0000000000` (`c·3`) | NO | NO | NO | Exact Kronecker cert (`c_K1=1.083347`); locked to `ϑ(G)` |
| **Galois closure `M1..M4, M5u, S3..S6`** (`r2_p2_w07`) | Fixed-point audit | `[6,7]` only if seeded | `9/7 = 1.285714 > 1` on leak | NO | NO | NO | Propagates seed, never derives rank-7 cut |
| **`F6_asym_split` (`κ=0.5`)** (`r2_p2_w08`) | Killed (`C9_sq, Pet`) | **`9.0000000009`** | `4.136855` | NO | NO | NO | `χ̄_f(G_27)=ϑ(G_27)=9` ⇒ `ratio_gap = log_2(9/9) = 0` for **all** `κ` |
| **`F3_deg1_asym` (`γ=0.05`)** (`r2_p2_w08`) | Killed (`C_5 ⊠ K_2`) | `8.719181` | `3.096621` | yes* | NO | NO | False signal from invalid `(ϑ, n)` tilt; misses `7` by `+1.7192` |
| **`F5_polar_KL` (`κ=0.0005`)** (`p2_w19`) | Killed (`C7_sq`) | `8.838148` | `3.054939` | yes* | NO | NO | False signal from `α>ω` KL heuristic; misses `7` by `+1.8381` (at `κ=0.05`: `7.575445`) |
| **`anti_sshaped` tilted-exp dual** (`p2_w23`) | Killed (Gate 1 all 3 + Ax 3) | `10.669899` | `4.127639` | NO | NO | NO | Overshoots `9`; `H_2(X_th)` gives `5.400` (`G_27`), `19.286` (`G_27_bar`) |
| **Bucket 30 `Clique3`/`P_3` $k$-tensors** (`p2_w05..w08, w15`) | Killed (Bucket 30) | `7` | `≥ 3.857143` | YES | YES | **YES** | Diagonal slice embeds `(I-A)`, locking `C_7 ≥ 3.5` |
| **Pietsch `π_p` & sign-flip pinching** (`p2_w21, w22`) | Killed (Bucket 33) | `≥ 9` / `≥ 27` | `≥ 3` / `≥ 27` | NO | NO | NO | Proved locked at `≥ ϑ(G_27) = 9` (or `≥ n = 27`) |
| **`p2_w11` `T_G(1.75)` [RETIRED]** | **RETIRED** (v7/v8 killed) | `6.277372` (`unif`) | `5.013774` (`> 4.5 = χ̄_f!`) | yes* | yes* | NO | Retired control only; also exceeds `χ̄_f(G_27_bar) = 4.5` |

*\*Not valid detections: either killed by Gate 1 / Axiom 3 / polar-reciprocal law, or retired under Gate v7/v8.*

Additional `r2_p2_w08` numerical values recorded in `output.json`:
- `F2`: `phi_S1=4.326749`, `phi_S2=5.000000`, `phi_S05=4.064591`, `phi_ent_cond=16.665745`, `phi_born_cond=15.157166` on `G_27`.
- `F4` (`β=1`): `tri_only=9.020600`, `tri_log=9.185185`, `tri_vs_edge=8.855089` on `G_27`.
- `F6_geo_mix`: `9.000000` for all `a ∈ {0.5, 0.75, 0.9}` on `G_27` (since $\bar{\chi}_f = \vartheta = 9$).
- `F8` Tsallis-$q$ (`γ=0.04`): `q=0.5 → 9.383885`, `q=1.0 → 8.774635`, `q=1.5 → 10.070027`, `q=2.0 → 12.127901`, `q=3.0 → 44.128810` on `G_27`.

---

## 3. Structural Takeaway

`G_27` is a **sharper discriminator than `C_7` for asymmetric entropy/frustum heuristics**:
1. Unlike $C_7$, **`G_27` has $\bar{\chi}_f(G_{27}) = \vartheta(G_{27}) = 9$** and **$v_{\text{top}}(7) = \frac13(\frac13\mathbf{1}_{27}) + \frac23\mathbf{1}_{I_6} \in \operatorname{TH}(G_{27})$**, so neither $\bar{\chi}_f$-vs-$\vartheta$ curvature splitting (`F6`) nor `QSTAB` frustum non-membership in $\operatorname{TH}$ (`r2_p2_w01/w09`) fires on `G_27`.
2. Any future Pod 2 candidate claiming to beat $\vartheta(C_7)$ via a genuinely new non-Haemers mechanism should pass **`G_27` `< 9` (ideally `≤ 7`) AND `G_27_bar` `> 3` (ideally `≥ 27/7`)** *without* failing `C_7` via Buckets 2/16/30.

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
