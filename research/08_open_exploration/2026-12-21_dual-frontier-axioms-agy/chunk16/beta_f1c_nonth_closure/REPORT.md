# Team `Beta-F1c-NonTH-Closure-Or-Impossibility` — Chunk 16 Report

**Program:** Dual-Frontier First-Principles Program for $\Theta(C_7)$ (`chunk16/beta_f1c_nonth_closure/`, Asymptotic Pivot Wave 2)  
**Reproducibility:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`  
**Runtime:** `612.58 s`, exit `0`, **zero warnings under `-W error`** (`-m py_compile` clean, `--verify-only` passed without overwriting `results.json`)  
**Deliverables:** [script.py](script.py) · [results.json](results.json) (`55,631` bytes, strict RFC 8259 JSON, `allow_nan=False`, zero compiled binaries, zero `__pycache__`, zero `* 2.*` files, zero arbitrary `time_limit` caps on exact `HiGHS` MILPs) · [REPORT.md](REPORT.md)  
**Constants:** $r_0 = 1/\Theta_{\mathrm{LB}}(C_{23}) = 0.30685758380295836$ ($1/r_0 = 3.2588407547461085$), $\vartheta(C_7) = 3.3176672074$, $1/\vartheta(C_7) = 0.3014166086$, $\vartheta(\overline{C_7}) = 2.1099162642$, $1/\vartheta(\overline{C_7}) = 0.4739524582$, $1/\sqrt{5} = 0.4472135955$, $r_0\vartheta(C_7) = 1.0180513431$.  
**Total 9-chain verified (`45/45` transitive co-homomorphism pairs):** $K_2 < H_1 < \overline{C_7} < C_5 < P_6 < H_8 < C_7 < \overline{H_1} < K_1$.

---

## Executive Summary

| Part | Verdict | Headline Certified Result |
|---|---|---|
| **Part A — Exact Iterated Minimal `⊗`-Closure $D_{\mathrm{bare}}^{(t)}$** | **`PROVED` + `NO_VIOLATION`** | Proved **`STAB(Ḡ)` is already self-closed** under `conv`, `down`, all `45/45` $P_9$ pullbacks $f^*$, `⊗`, and induced-subgraph restriction (`phi = chi_bar_f`). Therefore the exact minimal closure of $\mathrm{STAB}(\overline{G}) \cup \{r_0\mathbf{1}_7 \in D(C_7)\}$ (with zero-ext) is $D_{\mathrm{bare}}(G) = \operatorname{conv}\{r_0^k \mathbf{1}_S : G[S] \le C_7^k,\, k \ge 0\}$, whose global soundness $D_{\mathrm{bare}}(G) \subseteq \mathrm{STAB}^\circ(G)\ \forall G$ holds **iff $\forall k \ge 0,\ \alpha(C_7^k) \le r_0^{-k} \iff r_0 \le 1/\Theta(C_7)$**. All iterations `t = 0, 1, 2, 3` on $P_9$ and all **12 requested products** satisfy `STAB°` (`max_lhs ≤ 1.000000`). |
| **Part B, Case 1 — Adding `(1/√5) 1_5 ∈ D(C_5)`** | **`NO_VIOLATION_AT_a+b≤4`** | Pulls back strictly above `STAB` on `C̄_7` (`0.447214 > 3/7 = 0.428571`) and `H_1` (`0.447214 > 4/9 = 0.444444`). **Exact `HiGHS` MILP proves $\alpha(C_7^2 \boxtimes C_5) = 23$** *(correcting the prompt note `22`!)*, giving **`23 r_0^2 / √5 = 0.968538 < 1`**, and $\alpha(C_7 \boxtimes C_5^2) = 15$ (`0.920573`). All `28/28` exact pairs on $P_9 \setminus \{K_2, K_1\}$ satisfy `STAB°` (`worst = 1.000000`). At $a+b=4$, verified ILS lower bounds stay `< 1` (`C_7^3⊠C_5 ≥ 71`, `C_7^2⊠C_5^2 ≥ 50`, `C_7⊠C_5^3 ≥ 35`), while `ϑ`-ceilings allow kills at `C_7^2⊠C_5^2 ≥ 54` (`ϑ = 55.035`), `C_7⊠C_5^3 = 37` (`ϑ = 37.093`), `C_7^3⊠C_5 ≥ 78` (`ϑ = 81.655`). |
| **Part B, Case 2 — Scaling `s · z*(C̄_7)` vs. `r_0 1_7`** | **`EXACT_S_MAX = 0.982269`** | Across all `C_7^a ⊠ C̄_7^b` ($a+b \le 4$), exact largest $s \in [0, 1]$ keeping $\operatorname{conv}(\mathrm{STAB}(C_7) \cup \{s \cdot z^*(\overline{C_7})\})$ compatible with $r_0 \mathbf{1}_7$ is **$s_{\max} = \vartheta(\overline{C_7})/(7 r_0) = 1/(r_0\vartheta(C_7)) = 0.982269$** (achieved at `(1,1)` where $\alpha = 7$; exact `(2,1)=21`, `(1,2)=14`, `(0,2)=4`, `(0,3)=8` give $s_{\max} > 1$; bonus verified witness **`α(C̄_7^4) ≥ 17`**!). At $s_{\max}$, the $\overline{C_7}$ density is **`0.465549`**, strictly above $C_5$'s pullback density **`1/√5 = 0.447214`**. |
| **Part B, Case 3 — Full $D_{\mathcal{S}}$ with `(1/9) 1_81 ∈ D(K_1)`** | **`NO_VIOLATION` + `EXCLUDES y_t`** | `C̄_7 ↪ K_1` restricts `(1/9) 1_81` to `1/9` (`< 3/7 < 1/√5`). Crucial separation from `TH(K̄_1)`: Chunk 11/15's pullback-defeating witness $y_t \in \mathrm{TH}(\overline{K_1})$ (`r_0 m(I_8)^T y_t = 1.005441 > 1`, entry `0.465549` on `emb(C̄_7)`) is **strictly excluded** from $D_{\mathcal{S}}(K_1)$ (max entry on `emb(C̄_7)` is `1/√5 = 0.447214`, giving `r_0 m(I_8)^T y = 0.960616 < 1`!). Unconditionally proved safe by `ϑ`: `C_5⊠K_1` (`ϑ = 9√5 = cap`), `C_5^2⊠C_7⊠C̄_7` (`ϑ = 35 < 36.435`). |
| **Part C — Theoretical Verdict on Non-`TH` $D_{\mathcal{S}}$** | **`NO_FREE_LUNCH`** | $D_{\mathcal{S}}$ IS a genuinely non-Lovász, `STAB`-containing, strictly `⊗`-closed, pullback-closed corner family hitting $\phi(C_5)=\sqrt{5}$, $\phi(K_1)=9$, $\phi(C_7)=1/r_0$. **HOWEVER**, it fails strict disjoint-union additivity (`(C_7^2 \ N[0]) ⊔ {0}`, strict gap `0.008103`), grows as a non-finite tower (with `ϑ`-ceiling crossing `> 1` at `(a, d) = (4, 1)`, ratio `1.013582`), and its global soundness is **EXACTLY equivalent to assuming $\alpha(C_7^a \boxtimes C_5^b \boxtimes K_1^c) \le r_0^{-a} 5^{b/2} 9^c$ for all $a,b,c \ge 0$** — collapsing back to $\alpha(C_7^a) \le r_0^{-a}$ as an unproven axiom. |

---

## 1. Part A — Exact Iterated Minimal `⊗`-Closure $D_{\mathrm{bare}}^{(t)}$

### 1.1 Exact Self-Closure of `STAB(Ḡ)` (Theorem A1)
- **Co-homomorphism pullback (`45/45` pairs in $P_9$ verified):** If $f:\overline{G}\to\overline{H}$ and $K$ is a clique of $H$, then $f^{-1}(K)$ is a clique of $G$ (distinct $u,v$ with $uv\notin E(G)$ satisfy $f(u)\neq f(v)$ and $f(u)f(v)\notin E(H)$). Hence $f^*(\mathbf{1}_K) = \mathbf{1}_{f^{-1}(K)} \in \mathrm{STAB}(\overline{G})$.
- **Strong product `⊗`:** If $K_1, K_2$ are cliques of $G, H$, then $K_1\times K_2$ is a clique of $G\boxtimes H$. Hence $\mathrm{STAB}(\overline{G})\otimes\mathrm{STAB}(\overline{H}) \subseteq \mathrm{STAB}(\overline{G\boxtimes H})$.
- **Corollary:** Under `{conv, down, f^*, ⊗, zero-ext}`, the exact minimal closure of $\mathrm{STAB}(\overline{G}) \cup \{r_0\mathbf{1}_7 \in D(C_7)\}$ is
  $$D_{\mathrm{bare}}(G) = \operatorname{conv}\bigl\{ r_0^k \mathbf{1}_S : S \subseteq V(G),\ k \ge 0,\ G[S] \le C_7^k \bigr\}.$$

### 1.2 Explicit Iteration Table on $P_9$ (`t = 0, 1, 2, 3`)

| Step | Extremal Rays (`K_2, H_1, C̄_7, C_5, P_6, H_8, C_7, H̄_1, K_1`) | $\phi_D(H_8)$ | $\phi_D(C_7)$ | $\phi_D(C_5)$ | $\phi_D(K_1)$ | All in `STAB°`? |
|---|---|---:|---:|---:|---:|---|
| **`t=0` (no seed)** | `[1, 12, 7, 5, 5, 9, 7, 9, 108]` | `3.500000` | `3.500000` | `2.500000` | `10.125` | **`YES`** |
| **`t=0` (+`r_0 1_7`)** | `[1, 12, 7, 5, 5, 9, 8, 9, 108]` | `3.500000` | **`3.258841`** | `2.500000` | `10.125` | **`YES`** |
| **`t=1` (pull+`⊗`+restr)** | `[1, 13, 8, 6, 6, 10, 8, 17, 108]` *(+13 net)* | **`3.258841`** | **`3.258841`** | `2.500000` | `10.125` | **`YES`** |
| **`t=2` (no zero-ext)** | `[1, 13, 8, 6, 6, 10, 8, 18, 108]` *(+1 net)* | `3.258841` | `3.258841` | `2.500000` | `10.125` | **`YES`** |
| **`t=3` (+zero-ext $C_7$-sub)** | `[1, 13, 8, 6, 6, 10, 8, 20, 108]` *(+2 net)* | `3.258841` | `3.258841` | `2.500000` | `10.125` | **`YES`** |

*(Exact `phi_D` remains unchanged on `K_2=1.0, H_1=2.25, C̄_7=2.333333, C_5=2.5, P_6=3.0, H̄_1=4.5, K_1=10.125` across all steps! Note why the extra rays appear on `H̄_1` without improving `phi_D`: after anti-blocking pruning they are not pointwise dominated by any single clique, yet exact `HiGHS` LP confirms the max $C_7$-cohomomorphic subsets all satisfy $\bar\chi_f(G[S]) = 3.000000$, so $r_0\mathbf{1}_S \in \mathrm{STAB}(\overline{G})$ since $3 r_0 = 0.920573 < 1$.)*

### 1.3 Exact Max $C_7$-Cohomomorphic Subsets ($G[S] \le C_7$)
- **`H̄_1` (`n=9`):** exact `max |S| = 6` (`[0,1,2,3,4,5]`), $\bar\chi_f(G[S]) = 3.0$, $r_0 \bar\chi_f = 0.920573 < 1$ (VT cover $\phi \le 4.888261$).
- **`C_5^2` (`n=25`):** exact MILP `max |S| = 12`, $\bar\chi_f(G[S]) = 3.0$, $r_0 \bar\chi_f = 0.920573 < 1$ (VT cover $\phi \le 6.789252$).
- **`C_5 ⊠ C̄_7` (`n=35`):** exact MILP `max |S| = 18`, $\bar\chi_f(G[S]) = 3.0$, $r_0 \bar\chi_f = 0.920573 < 1$ (VT cover $\phi \le 6.336635$).
- **`C̄_7^2` (`n=49`):** exact MILP `max |S| = 27`, $\bar\chi_f(G[S]) = 3.0$, $r_0 \bar\chi_f = 0.920573 < 1$ (VT cover $\phi \le 5.914192$).

### 1.4 All 12 Requested Products Checked Under $D_{\mathrm{bare}}^{(3)}$

| Product | $n$ | Exact / Bounded $\alpha$ | `max D_3 (x) D_3` `STAB°` LHS | Worst Pair Type | Violates? |
|---|---:|---:|---:|---|---|
| `C_5^2` | `25` | `5` *(exact)* | `1.000000` | `clique × clique` | `False` |
| `C_7^2` | `49` | `10` *(exact)* | `1.000000` | `clique × clique` | `False` |
| `C_7 ⊠ C̄_7` | `49` | `7` *(exact)* | `1.000000` | `clique × clique` | `False` |
| `C̄_7^2` | `49` | `4` *(exact)* | `1.000000` | `clique × clique` | `False` |
| `H_8^2` | `64` | `10` *(exact)* | `1.000000` | `clique × clique` | `False` |
| `C_7 ⊠ H_8` | `56` | `10` *(exact)* | `1.000000` | `clique × clique` | `False` |
| `C_7 ⊠ C_5` | `35` | `7` *(exact)* | `1.000000` | `clique × clique` | `False` |
| `C_7 ⊠ H_1` | `63` | `6` *(exact)* | `1.000000` | `clique × clique` | `False` |
| `C_7 ⊠ K_1` | `567` | `27` *(exact sandwich)* | `0.920573` | `r_0 1_7 × clique(K_1)` | `False` |
| **`C_7^2 ⊠ C̄_7`** | `343` | **`21`** *(exact)* | `0.941616` | `r_0^2 1_49 × clique(C̄_7)` | `False` |
| **`C_7^2 ⊠ C_5`** | `245` | **`23`** *(exact!)* | `0.941616` | `r_0^2 1_49 × edge(C_5)` | `False` |
| `C_7^3 ⊠ C̄_7` | `2401` | `[70, 77]` *(`ϑ=77.05`)* | `0.953508` | `r_0^3 1_343 × clique(C̄_7)` | `False` |

*(Disjoint-union amplification on `G \ N[0] ⊔ {0}`: for `C_7` (`α=2, amp=0.442705`, `lhs=0.885410`), `C_7^2` (`α=9, amp=0.103950`, `lhs=0.935547`), and `(C_7^2 \ N[0]) ⊠ C_5` (`α=20`, `lhs=0.929754`) — all `< 1`, since $r_0^k(\alpha-1)\le 1-r_0^k \iff r_0^k\alpha \le 1$.)*

---

## 2. Part B — Adding `TH(C_5)`, `s · z*(C̄_7)`, and `(1/9) 1_81` Seeds

### 2.1 Case 1 — Adding `(1/√5) 1_5 ∈ D(C_5)` Alongside `r_0 1_7 ∈ D(C_7)`
- **$P_9$ Pullbacks ($K_2 < H_1 < \overline{C_7} < C_5$):** strictly improves over `STAB` on `H_1` (`1/√5 = 0.447214 > 4/9 = 0.444444`, $\phi \le \sqrt{5}$) and `C̄_7` (`0.447214 > 3/7 = 0.428571`, $\phi \le \sqrt{5}$); dominated on `K_2`.
- **All `28/28` pairs on `{H_1, C̄_7, C_5, P_6, H_8, C_7, H̄_1}`:** exact `HiGHS` MILPs verify `lhs ≤ 1.000000` everywhere (`worst = P_6 × P_6: 1.0`).
- **Exact `C_7^a ⊠ C_5^b` Table ($a + b \le 4$):**

| Product | $n$ | $\alpha$ (Status) | Cap $r_0^{-a} 5^{b/2}$ | $\vartheta$ | `LHS` (`α/cap`) | `ϑ / cap` | Kill $\alpha$ |
|---|---:|---|---:|---:|---:|---:|---:|
| `C_7` | `7` | `3` *(exact)* | `3.2588` | `3.3177` | `0.920573` | `1.018051` | `4` |
| `C_5` | `5` | `2` *(exact)* | `2.2361` | `2.2361` | `0.894427` | `1.000000` | `3` |
| `C_7^2` | `49` | `10` *(exact)* | `10.6200` | `11.0069` | `0.941616` | `1.036429` | `11` |
| `C_7 ⊠ C_5` | `35` | `7` *(exact)* | `7.2870` | `7.4185` | `0.960616` | `1.018051` | `8` |
| `C_5^2` | `25` | `5` *(exact)* | `5.0000` | `5.0000` | `1.000000` | `1.000000` | `6` |
| `C_7^3` | `343` | `33` *(exact)* | `34.6090` | `36.5173` | `0.953508` | `1.055137` | `35` |
| **`C_7^2 ⊠ C_5`** | `245` | **`23`** *(exact MILP!)* | `23.7471` | `24.6122` | **`0.968538`** | `1.036429` | `24` |
| `C_7 ⊠ C_5^2` | `175` | `15` *(exact MILP)* | `16.2942` | `16.5883` | `0.920573` | `1.018051` | `17` |
| `C_5^3` | `125` | `10` *(exact)* | `11.1803` | `11.1803` | `0.894427` | `1.000000` | `12` |
| `C_7^4` | `2401` | `≥ 108` *(`ub=121`)* | `112.7853` | `121.1522` | `0.957571` | `1.074184` | `113` |
| `C_7^3 ⊠ C_5` | `1715` | `≥ 71` *(`ILS, ub=81`)* | `77.3881` | `81.6551` | `0.917453` | `1.055137` | `78` |
| `C_7^2 ⊠ C_5^2` | `1225` | `≥ 50` *(`ILS, ub=55`)* | `53.1002` | `55.0346` | `0.941616` | `1.036429` | **`54`** |
| `C_7 ⊠ C_5^3` | `875` | `≥ 35` *(`ILS, ub=37`)* | `36.4349` | `37.0926` | `0.960616` | `1.018051` | **`37`** |
| `C_5^4` | `625` | `25` *(exact)* | `25.0000` | `25.0000` | `1.000000` | `1.000000` | `26` |

*(Note: The prompt mentioned `α(C_7^2 ⊠ C_5) = 22`, but exact zero-time-limit `HiGHS` MILP finds and verifies a 0-edge witness of size **`23`** (`[3,4,3,3,3,3,4]` slice profile), raising `LHS` from `0.9264` to **`0.968538`** — still safely `< 1`!)*

### 2.2 Case 2 — Exact Largest $s \in [0, 1]$ for $\operatorname{conv}(\mathrm{STAB}(C_7) \cup \{s \cdot z^*(\overline{C_7})\})$ vs. `r_0 1_7`
With $z^*(\overline{C_7}) = \frac{1}{\vartheta(\overline{C_7})}\mathbf{1}_7 \in \mathrm{TH}(C_7)$ (`1/ϑ(C̄_7) = 0.473952`):

| $(a, b)$ | $\alpha$ or LB (Status) | `LHS` at $s = 1$ | $s_{\max}$ (at $\alpha$/LB) | $\vartheta$-ceiling $s_{\max}$ |
|---|---|---:|---:|---:|
| **`(1, 1)`** | **`7`** *(exact MILP)* | **`1.018051`** | **`0.982269`** | **`0.982269`** |
| `(2, 1)` | `21` *(exact MILP)* | `0.937190` | `1.067019` | `0.964852` |
| `(1, 2)` | `14` *(exact MILP)* | `0.965016` | `1.017965` | `0.991095` |
| `(0, 2)` | `4` *(exact MILP)* | `0.898524` | `1.054958` | `1.000000` |
| `(0, 3)` | `8` *(exact MILP)* | `0.851715` | `1.054958` | `1.000000` |
| `(3, 1)` | `≥ 66` *(`ILS, ub=77`)* | `0.903835` | `1.106396` | `0.947744` |
| `(2, 2)` | `≥ 43` *(`ILS, ub=49`)* | `0.909519` | `1.048562` | `0.982269` |
| `(1, 3)` | `≥ 28` *(`ILS, ub=31`)* | `0.914743` | `1.030149` | `0.994054` |
| **`(0, 4)`** | **`≥ 17`** *(`ILS, ub=19`!)* | `0.857804` | `1.039090` | `1.000000` |
| `(4, 1)` | *(diagnostic)* | — | — | **`0.930939`** |

- **Exact analytic optimum on all tested $(a,b)$:** $s_{\max} = \frac{\vartheta(\overline{C_7})}{7 r_0} = \frac{1}{r_0\vartheta(C_7)} = \mathbf{0.982269}$, giving $\overline{C_7}$ density **`0.465549`**.
- **Strict ordering:** `3/7 = 0.428571 < 4/9 = 0.444444 < 1/√5 = 0.447214 < s_max/ϑ(C̄_7) = 0.465549 < 1/ϑ(C̄_7) = 0.473952`. Hence $C_5$'s pullback stays strictly safe at `(1, 1)` (`7 r_0 / √5 = 0.960616 < 1`).

### 2.3 Case 3 — Full $D_{\mathcal{S}}$ with `(1/9) 1_81 ∈ D(K_1)`
- **`C̄_7 ↪ K_1` restriction:** `emb = [0, 9, 18, 27, 36, 46, 80]` is an exact induced $\overline{C_7}$; `(1/9) 1_81` restricts to `1/9 = 0.111111 < 3/7 < 1/√5`.
- **Exact `I_8` separation between $D_{\mathcal{S}}(K_1)$ and $\mathrm{TH}(\overline{K_1})$:**
  - `r_0 m(I_8)^T u_81 = 0.272762 < 1`.
  - Chunk 11/15's $y_t \in \mathrm{TH}(\overline{K_1})$ hits `r_0 m(I_8)^T y_t = 1.005441 > 1` with entry `0.465549` on `emb(C̄_7)`.
  - In $D_{\mathcal{S}}(K_1)$, the strongest ray supported on `emb(C̄_7)` has entry **`1/√5 = 0.447214 < 0.465549`**, so **$y_t \notin D_{\mathcal{S}}(K_1)$**, and `r_0 m(I_8)^T ((1/√5) 1_emb) = 0.960616 < 1`!
- **Key Products:**
  - `C_5 ⊠ K_1` (`n=405`, `LB=18`): `ϑ = 9√5 = cap = 20.1246` $\implies$ **unconditionally safe (`α ≤ 20 < 9√5`)**.
  - `H_8 ⊠ K_1` (`n=648`, exact sandwich `α = 27`): `LHS = 3 r_0 = 0.920573 < 1`.
  - `C_7 ⊠ K_1` (`n=567`, exact `α = 27`): `LHS = 3 r_0 = 0.920573 < 1`.
  - `C_7^2 ⊠ K_1` (`n=3969`, `LB=90`, `ϑ = 99.0622`): `cap = 95.5804` (`LHS_LB = 0.941616`; kill threshold `α ≥ 96`).
  - `C_5 ⊠ C_7 ⊠ C̄_7` (`n=245`, exact MILP `α = 14`): `LHS = 0.859201` (with `1/√5` on `C̄_7`), `0.640411` (with `STAB` on `C̄_7`).
  - `C_5^2 ⊠ C_7 ⊠ C̄_7` (`n=1225`, `LB=35`): `ϑ = 35` exact $\implies$ **unconditionally safe (`LHS ≤ 7 r_0 / √5 = 0.960616`)**.
- **`ϑ`-ceiling crossover table for $C_7^a \boxtimes C_5^b \boxtimes \overline{C_7}^d \boxtimes K_1^c$** (`ratio = (r_0 ϑ(C_7))^a (ϑ(C̄_7)/√5)^d`, independent of $b, c$):
  - `d = 0`: `> 1` for all $a \ge 1$ (`a=1: 1.018051`, `a=2: 1.036429`, `a=3: 1.055137`, `a=4: 1.074184`).
  - `d = 1`: `a=1: 0.960616`, `a=2: 0.977957`, `a=3: 0.995610`, **`a=4: 1.013582 > 1`** (first crossover!).
  - `d = 2`: stays `< 1` through `a = 4` (`0.956399`).

---

## 3. Part C — Exact Equivalence, Non-Finiteness & Additivity-Defect Theorems

1. **Theorem C1 ($D_{\mathrm{bare}}$ Soundness Equivalence):** Under `{conv, down, f^*, ⊗, zero-ext}`, $D_{\mathrm{bare}}(G) = \operatorname{conv}\{r_0^k \mathbf{1}_S : G[S] \le C_7^k,\, k \ge 0\}$, and
   $$D_{\mathrm{bare}}(G) \subseteq \mathrm{STAB}^\circ(G)\ \forall G \iff \forall k \ge 0,\ \alpha(C_7^k) \le r_0^{-k} \iff r_0 \le 1/\Theta(C_7).$$
2. **Theorem C2 ($D_{\mathcal{S}}$ Soundness Equivalence — No Free Lunch):** For $\mathcal{S} = \{r_0\mathbf{1}_7, \frac{1}{\sqrt{5}}\mathbf{1}_5, \frac{1}{9}\mathbf{1}_{81}\}$,
   $$D_{\mathcal{S}}(G) = \operatorname{conv}\bigl\{ r_0^a 5^{-b/2} 9^{-c} \mathbf{1}_S : S \subseteq V(G),\ a,b,c \ge 0,\ G[S] \le C_7^a \boxtimes C_5^b \boxtimes K_1^c \bigr\}.$$
   - $D_{\mathcal{S}}$ is **genuinely non-Lovász** ($r_0\mathbf{1}_7 \notin \mathrm{TH}(\overline{C_7})$ at gauge `1.018051`; $\frac{1}{\sqrt{5}}\mathbf{1}_5 \notin \mathrm{STAB}(\overline{C_5})$; $y_t \notin D_{\mathcal{S}}(K_1)$), contains $\mathrm{STAB}(\overline{G})$ (and $e_v$), is strictly closed under `conv`, `down`, `f^*`, `⊗`, and induced-subgraph restriction, and achieves $\phi_{D_{\mathcal{S}}}(C_5)=\sqrt{5}$, $\phi_{D_{\mathcal{S}}}(K_1)=9$, $\phi_{D_{\mathcal{S}}}(C_7)=1/r_0$.
   - **Global soundness equivalence:** $D_{\mathcal{S}}(G) \subseteq \mathrm{STAB}^\circ(G)\ \forall G \iff \forall a,b,c \ge 0,\ \alpha(C_7^a \boxtimes C_5^b \boxtimes K_1^c) \le r_0^{-a} 5^{b/2} 9^c$, which **directly encodes $\alpha(C_7^a) \le r_0^{-a}$ as an unproven axiom** (at $b=c=0$).
   - **Conditional consistency:** If $\exists \phi \in \Delta(\mathcal{G})$ with $\phi(C_7) \le 1/r_0$, $\phi(C_5)=\sqrt{5}$, $\phi(K_1)=9$, then $D_{\mathcal{S}}$ is globally sound, strictly `⊗`-closed, strictly non-`TH`, and strictly smaller than $D_\infty$ (since $D_{\mathcal{S}}(C_5) \subsetneq D_\infty(C_5)$).
3. **Theorem C3 (Non-Finiteness):** No finite truncation certifies soundness; even with $\frac{1}{\sqrt{5}}\mathbf{1}_5$ suppressing $\overline{C_7}$, the `ϑ`-ceiling crosses `> 1` at $(a, d) = (4, 1)$ (`1.013582`).
4. **Theorem C4 (Disjoint-Union Additivity Defect):** Both $D_{\mathrm{bare}}$ and $D_{\mathcal{S}}$ **fail strict Vrana disjoint-union gauge additivity** $D(G\sqcup H) = \operatorname{conv}((D(G)\times 0)\cup(0\times D(H)))$ on the 41-vertex induced subgraph $R = (C_7^2 \setminus N[0]) \sqcup \{0\} \hookrightarrow C_7^2$: restriction yields uniform density $r_0^2 = 0.094162$, whereas $\operatorname{conv}((D(G_1)\times 0)\cup(0\times [0,1]))$ caps uniform density at $r_0^2/(1+r_0^2) = 0.086058$ (**strict gap `0.008103`**).

| Axiom | $D_{\mathrm{bare}}$ | $D_{\mathcal{S}}$ | $\mathrm{TH}(\overline{G})$ | $D_\infty$ |
|---|---|---|---|---|
| Anti-blocking, $e_v$, $\mathrm{STAB}(\overline{G})$, $f^*$-closed | `YES` | `YES` | `YES` | `YES` *(for $r_0\le 1/\Theta$)* |
| Strictly `⊗`-closed | **`YES`** | **`YES`** | `YES` | **`NO`** *(fails $C_5^2$)* |
| Strict disjoint-union gauge additivity | **`NO`** *(gap `0.0081`)* | **`NO`** *(gap `0.0081`)* | `YES` | `YES` |
| Non-`TH` (hits `F1c` on $C_7$) | **`YES`** | **`YES`** | **`NO`** | `YES` |
| $\phi(C_5) / \phi(C_7) / \phi(K_1)$ | `2.5 / 3.2588 / 10.125` | `√5 / 3.2588 / 9.0` | `√5 / 3.3177 / 9.0` | `— / 3.2588 / 9.0` |
| Soundness | *Conditional ($\alpha(C_7^k)\le r_0^{-k}$)* | *Conditional ($\alpha(C_7^a C_5^b K_1^c)\le r_0^{-a}5^{b/2}9^c$)* | **Unconditional** | *Fails `⊗`-closure* |
