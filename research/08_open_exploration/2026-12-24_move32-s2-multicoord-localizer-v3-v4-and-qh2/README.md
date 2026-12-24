# Move 32 — Seam `S2` Multi-Coordinate Coupled Localizer `V_d(C_7)^{1/d}` (`d = 2, 3, 4`), `Q_H^1`, and Non-VT Envelopes

| Field | Value |
| :--- | :--- |
| Status | closed (`PASS 35/35`, zero-shared-code `-B -W error`) |
| Started / Closed | 2026-12-24 |
| Question | Does the full multi-coordinate coupled localizer $V_d(C_7)^{1/d}$ (coupling group-averaged $M$ with $W$ on $\overline N(0)$) stay bounded below $\vartheta(C_7) = 3.317667$ as $d = 2 \to 3 \to 4$, or collapse to $\vartheta(C_7)$? Plus exact calibrations on $C_5^2$, $G_{27}$, $Q_H^1$ (`Q_H one-way`), and non-VT graphs ($H_8, H_9, P_{29,12}, P_{37,12}$). |
| Builds on | [`Convocation 7`](../2026-12-24_convocation7-post-move30-review-board-and-blackboard/README.md) (`T1-2`, `Seam S2`) |
| Verdict | **DEPRIORITIZE Seam `S2`** — $V_d(C_7)^{1/d}$ collapses super-exponentially to $\vartheta(C_7)$ (`1.7968% -> 0.1786% -> <= 0.00035%`, $r_{2\to 3} = 0.0994$, $r_{3\to 4} \le 0.00195$). |

---

## Summary of Results (`wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`)

Verified independently locally by [`checks/verify_move32.py`](checks/verify_move32.py) (**`35/35 PASS, 0 FAIL`**, single-threaded `-B -W error`, zero shared orbit-folding or solver code). Remote `wick:/home/callard/shannon/scratch/move32_work/` deleted.

### 1. Main Theorem / Collapse Table: $C_5^2, C_7^2, C_7^3, C_7^4$

For Abelian Cayley graphs $C_q^d$, $V_d(C_q)$ is the maximum $k$ for which there exist an inversion-symmetric vector $q \ge 0$ (`q[0] = 1`, `q|_{N(0)} = 0`, $\sum |v| q_v = k$, $\widehat q = F_{\text{orb}} q \ge 0$) and a $B_d$-invariant PSD nonnegative matrix $W$ on $\overline N(0)$ with $W|_E = 0$, $\operatorname{diag}(W) = q|_{\overline N(0)}$, and $\sum W \ge (k - 1)^2$.

At $d = 4$ (`n_vorb = 35`, `n_porb = 9,040`, 19 blocks max dim `58`), `SCS CPU_INDIRECT` hit a 40.7M-nonzero (`24.3%` dense) CG bottleneck (`11.78 s/iter`, ~82 h/solve). Replacing it with exact **Parseval-isometry ADMM** (`P_orth` shape `(9514, 9040)`, `688.1 MB`, `P_orth^T P_orth = I` to `iso_err = 5.32e-15`, zero linear solves, `tr_scale = 120.0`) cut runtime by **>200x** and produced rigorous primal-dual `[LB_rig, UB_rig]` certificates.

| Graph | `n_porb` (max blk) | $1 + \vartheta'(\overline N(0))$ | $V_d$ | $V_d^{1/d}$ | Per-letter deficit vs $\vartheta$ | Raw gap vs $\vartheta^d$ | Ratio $r_{d-1\to d}$ (root / raw) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $C_5^2$ (`CL == SCS`) | `14` (`4`) | `5.000000` | `[4.999988, 5.000024]` | `2.236068` | `0.0000%` | `0.0000%` | — |
| $C_7^2$ (`CL == SCS`) | `96` (`10`) | `10.633271` | `[10.614919, 10.614932]` | `3.258055` | `1.7968%` | `3.5613%` | — |
| $C_7^3$ (`CL == SCS`) | `1,137` (`27`) | `36.347979` | `[36.321922, 36.321966]` | `3.311741` | `0.1786%` | `0.5349%` | **`0.0994` / `0.1502`** |
| $C_7^4$ (`Parseval ADMM`) | `9,040` (`58`) | `[120.930614, 121.152507]` | **`>= 121.15050`** (`cert`) · `121.15218` (`conv`) | **`>= 3.317656`** · `3.317667` | **`<= 0.00035%`** · `~0%` | **`<= 0.00139%`** · `~0%` | **`<= 0.00195` / `<= 0.00260`** |

*(Comparison: `core_NPA2` shrunk at ratio `0.4142`; $V_d(C_7)^{1/d}$ collapses even faster — reaching exact $\vartheta(C_7)^4 = 121.152180$ within solver precision by $d = 4$.)*

#### Exact $C_7^4$ Tight Certification Grid (`move32_c74_cert_wick.py`, `10k` iters, `iso_err = 2.32e-15`)

| Tested $k$ | Status | `sumW` (`raw`) | Rigorous `UB_rig` | Target $(k-1)^2$ | `min_peig` | `p_res` / `d_res` | Iters |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `121.14000` | `certified_feasible` | `14435.0773` | `14435.0912` | `14433.6196` | `-8.7e-6` | `1.2e-4` / `7.6e-5` | `8,900` |
| `121.14800` | `certified_feasible` | `14436.0376` | `14436.0531` | `14435.5419` | `-9.7e-6` | `1.3e-4` / `8.4e-5` | `8,900` |
| **`121.15050`** | **`certified_feasible`** | **`14436.3380`** | **`14436.3535`** | **`14436.1427`** | **`-9.7e-6`** | `1.3e-4` / `8.4e-5` | `8,900` |
| `121.15218` ($\vartheta_7^4$) | `converged` | `14436.5451` | `14436.5505` | `14436.5464` | `-3.4e-6` | `4.6e-5` / `3.0e-5` | `9,400` |

Note the conservative PSD-shift margin at `k = 121.15050` is `+0.1953 >> 2 * 2400 * 9.7e-6 = 0.0466`, confirming $V_4(C_7) \ge 121.15050$ rigorously. At $k = \vartheta(C_7)^4 = 121.15218$, `raw` is `-0.0013` (`9e-8` relative) from target and `UB_rig = 14436.5505 > 14436.5464`.

---

### 2. VT Controls & Non-VT Graphs (`move32b_pinch_and_qh2_wick.py`)

Using the valid lifted non-VT SDP $\overline M = \begin{pmatrix} 1 & q^T \\ q & M \end{pmatrix} \succeq 0$ with $\sum_v M_{uv} = k q_u$ (fixing the earlier constant-row-sum bug):

| Graph | Tag / Scope | $1 + \vartheta'(\overline N(u))$ | $V_1$ (`CLARABEL`) | `SCS` / Scale Note |
| :--- | :--- | :---: | :---: | :--- |
| $G_{27}$ | Calibration | `7.000000` | `[6.999995, 7.000006]` | `SCS: [7.000000, 7.000049]` |
| $Q_H^1$ (`49v`) | **`Q_H one-way`** | `4.000000` | `[3.999997, 4.000005]` | `SCS: [4.000000, 4.000049]`; $Q_H^2$: `m_nb=1,672`, `n_vorb=66` |
| $H_8^1$ (`8v`) | Non-VT control | `[3.0000, 3.0000]` | `[3.000006, 3.000014]` | Exact $\alpha = 3$ |
| $H_9^1$ (`9v`) | Non-VT control | `[3.0000, 3.0000]` | `[3.000090, 3.000098]` | Exact $\alpha = 3$ |
| $P_{29,12}^1$ (`12v`) | Non-VT control | `[3.0000, 3.0000]` | `[2.999998, 3.000006]` | Exact $\alpha = 3$ |
| $P_{37,12}^1$ (`12v`) | Non-VT control | `[2.0000, 3.0000]` | `[3.000065, 3.000073]` | Exact $\alpha = 3$ |
| $H_8^2$ (`64v`) | Non-VT envelope | `[10.532398, 10.605550]` | — | `rt: [3.2454, 3.2566]` (`10` unique deg seqs) |
| $H_9^2$ (`81v`) | Non-VT envelope | `[10.555435, 10.623692]` | — | `rt: [3.2489, 3.2594]` (`15` unique deg seqs) |

---

## Artifacts & Verification

- Scripts: [`move32_multicoord_v3_v4_qh2_wick.py`](move32_multicoord_v3_v4_qh2_wick.py) · [`move32b_pinch_and_qh2_wick.py`](move32b_pinch_and_qh2_wick.py) · [`move32_c74_scs_fast.py`](move32_c74_scs_fast.py) · [`move32_c74_parseval_admm_wick.py`](move32_c74_parseval_admm_wick.py) · [`move32_c74_cert_wick.py`](move32_c74_cert_wick.py)
- Outputs: [`move32_multicoord_v3_v4_qh2_wick_out.json`](move32_multicoord_v3_v4_qh2_wick_out.json) · [`move32b_pinch_and_qh2_wick_out.json`](move32b_pinch_and_qh2_wick_out.json)
- Independent Verifier: [`checks/verify_move32.py`](checks/verify_move32.py) (**`35 PASS, 0 FAIL`**)

## Verdict

- **Close & DEPRIORITIZE Seam `S2`:** Coupling the outer Abelian Cayley $M$ with the inner $\overline N(0)$ localizer $W$ tightens $d = 2$ (`10.6149` vs `10.6333`) and $d = 3$ (`36.3219` vs `36.3480`), but the per-letter deficit collapses super-exponentially (`1.7968% -> 0.1786% -> <= 0.00035%`, with $V_4(C_7) \approx \vartheta(C_7)^4 = 121.15218$ within `9e-8` relative). This mirrors the finite-power collapse of `core_NPA2` and does **not** separate $\Theta(C_7) < \vartheta(C_7)$.
