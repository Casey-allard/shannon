# Generation 18 Phase C — Surgical Obstruction Diagnosis (Track Wild, `#285`)

**Independent Audit Script:** [`audit_gen18_wild_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen18/redteam/audit_gen18_wild_a.py) (`0.22s`, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings).

---

## 1. Overall Phase A Verdict
- **Route B (`Thm W26.1(a)–(b)` & `Cor W26.1(c)`): 100% SOUND — LANDMARK TIER 2 (ZERO BARRIER DUPLICATION).**
  - Independently verified all `16/16` Cayley spanning trees on `[4]` (`x 6` orderings = `96/96` ordered trees): every tree satisfies $(u, v, v, v) \in \mathcal{M}_4^T(C_7) \iff u \simeq v$, confirming `Cor W26.1(c)` universally across ALL spanning trees (not just mode-1-first trees).
  - Verified `|M_3^max(C_5)| = 65 > 45 > 35`, `W_3(C_5)` non-closure counterexample `(0,1,3) x (0,3,1) -> IS {(0,0),(1,3),(3,1)}`, oblique (non-orthogonal, arbitrary-field) telescoping peeling identity `< 1e-12`, and Rotfel'd `15/15` collapse.
- **Route A (`Thm W26.2(a)–(d)`): STRONG TIER 2 CORE, BUT `Thm W26.2(c)` L73 IS FALSIFIED IN UNQUALIFIED FORM (`CE A` & `CE B`) AND `verify_gen18_wild.py` USED A NON-CONSERVATIVE I.I.D. SWEEP — REQUIRES SURGICAL PHASE D REPAIR (`W-1`, `W-2`).**
  - `Thm W26.2(a)` (exact Prefix-Cliff $\leftrightarrow$ Dual Box-Kernel DFT) and `Thm W26.2(b)` (hardcoded zero-solver-trust 4-vertex dual floor **`0.12906878`**, excluding $q_{\mathrm{unif}}$ with $E_{\mathrm{box}} = 0.4839 > R_W^*$) and `Thm W26.2(d)` ($C_5^{\boxtimes 4}$ calibration) are **100% sound**.

---

## 2. Surgical Obstructions & Concrete Phase D Repair / Mutation Targets

### Obstruction W-1 (EXACT COUNTEREXAMPLE TO UNQUALIFIED `Thm W26.2(c)` L73: Sublinear-Weight $E_{\mathrm{box}}(q^*) \to 0^+$ Blowup)
- **Minimal counterexamples (verified in `audit_gen18_wild_a.py` Audit 4):**
  1. **CE A ($U_n = \{0\} \times U'_{n-1}$, $W_r = \mathbb{F}_7 \times W'_{r-1}$):** A 100% valid near-Lovász linear edge-free code ($R_W = R_W^* + O(1/n)$, $\sum_{W_r} \hat{\psi}_1 = O(1)\cdot 7^{o(n)}$). The 2 weight-1 vectors $\{(\pm 3, 0, \dots, 0)\} \subset W_r^{\mathrm{odd}}$ have type $q^* = (1 - 1/n, 0, 0, 1/n)$ and already supply **`53.5%`** of $3^n$, so $|S_{\mathrm{box}}| = 2$ (NOT exponential!). At $n = 100$, $k = \lceil R_W^* / E_{\mathrm{box}}(q^*) \rceil = 57 = \Theta(n)$:
     - **TRUE** $\frac{1}{n}\log_7 E_{2k}(S_{\mathrm{box}}) = \frac{1}{n}\log_7 \binom{2k}{k} = \mathbf{0.39273}$.
     - **L73 CLAIMED** $\Delta_k^{\mathrm{box}} + \frac{1}{n}\log_7(|S_{\mathrm{box}}|^k) = \mathbf{0.47457}$ — **VIOLATED BY `+0.08184` IN THE EXPONENT!**
     - **TRUE 2nd term** $\Delta_k^{\mathrm{box}} + \frac{1}{n}\log_7(|S_{\mathrm{box}}|^{2k}/|W_r|) = 0.29391 \le 0.39273$ (**STILL HOLDS!**).
  2. **CE B (ZERO dummy coordinates: $U_n = \mathrm{EF}(5, 2) \oplus U'_{n-5}$):** Dominant low-weight odd-$n_3$ type $q^* = (n-4, 3, 0, 1)$ has $|S_{\mathrm{box}}| = 4$, $k = 35$ at $n = 100$, giving $\frac{1}{n}\log_7(|S_{\mathrm{box}}|^k) = \mathbf{0.24935} \ll \mathbf{0.38370} = R_W^*$, so $|S_{\mathrm{box}}|^k < |W_r|$ by `0.13436` in the exponent!
- **Root mathematical mechanism:** `Thm W26.2(a)` L57 only gives $|S_{\mathrm{box}}| \ge 7^{n E_{\mathrm{box}}(q^*) - c \log_7 n}$ ($c \approx 3$ from pigeonhole over $O(n^3)$ types). When $E_{\mathrm{box}}(q^*) = O(\frac{\log n}{n})$ (arising whenever $W_r^{\mathrm{odd}}$ has $o(n)$-weight box-dominating codewords, i.e., $d(W_r) = o(n)$), $k = \lceil R_W^* / E_{\mathrm{box}}(q^*) \rceil = \Omega(n/\log n)$ amplifies the $O(\log n)$ pigeonhole loss into **$\Omega(n)$** (or $\Theta(n \log n)$), destroying $|S_{\mathrm{box}}|^k \ge |W_r|$!
- **Concrete Phase D patch (`Thm W26.2(c)'`):** Split L73 into an exact, airtight dichotomy:
  1. **Unconditionally (every near-Lovász $W_r$, zero distance hypothesis):** For every fixed $k \ge 1$,
     $$E_{2k}(S_{\mathrm{box}}) \;\ge\; 7^{n(\Delta_k^{\mathrm{box}}(q^*) - o(1))}\,\frac{|S_{\mathrm{box}}|^{2k}}{|W_r|}.$$
  2. **Non-degenerate / linear-weight regime ($E_{\mathrm{box}}(q^*) \ge \varepsilon_0 > 0$, automatically implied by linear dual distance $d(W_r) \ge \delta n$, since $E_{\mathrm{box}}(q^*) \ge \delta \log_7(3/|b_1|) = 0.1485\,\delta > 0$):** Then $k = \lceil R_W^* / E_{\mathrm{box}}(q^*) \rceil = O(1)$ is **constant in $n$**, so $c k \log_7 n = o(n)$, $|S_{\mathrm{box}}|^k \ge 7^{(R_W^* - o(1)) n}$, and **BOTH** floors $\max(|S_{\mathrm{box}}|^k,\, |S_{\mathrm{box}}|^{2k}/|W_r|)$ are shattered simultaneously! (Meanwhile, the complementary failure mode $E_{\mathrm{box}}(q^*) = o(1)$ immediately forces a sublinear-weight odd-$n_3$ codeword $\mathrm{wt}(v) = o(n)$ in $W_r$, i.e. $d(W_r) = o(n)$!)

### Obstruction W-2 (Non-Conservative I.I.D. Sweep in `verify_gen18_wild.py` & Exact Fixed-Type Gap Revision)
- **Exact collapse point:** `verify_gen18_wild.py` L268/L274 swept `9,012` points of $\Delta_3$ using the **i.i.d.** expression `log_7(A0 + A1 * r_max^{2k})`, testing exact fixed-type without-replacement only at a single point `[0.20, 0.38, 0.14, 0.28]`.
- **Root mathematical mechanism:** Because of Maclaurin's inequality and mixed-sign cancellation in $[t^w]\prod (1+c_j t)^{n_j}$, $\mathbb{E}_{\mathrm{fixed}} \le \mathbb{E}_{\mathrm{iid}}$, so the i.i.d. formula is **NON-CONSERVATIVE** (overestimates the true fixed-type gap by up to **`+0.041272`** at `qc = (14, 0, 3, 8)` in our `n = 25` audit: `fixed = +0.094373` vs `IID = +0.135645`!).
- **Concrete Phase D patch:**
  1. Replace the i.i.d. sweep in `verify_gen18_wild.py` with the exact fixed-type Polynomial-Bochner sweep (`0 / 1,167` at `n = 25` in our audit; `0 / 15,476` at `n = 60` in Oracle `W18-P1(a)`!) and update the certified collision-honest global minimum from `+0.000403` to **`+0.000340`** at `q = (11, 24, 8, 17)/60, c = 3, k = 2` (`13.2x` `Thm G53(b)`).
  2. Minor polish in `Thm W26.2(b)`: normalize the 6-decimal printed weights so $\alpha_1 + \alpha_2 + \alpha_3 = 1$ **exactly** (`0.523400 + 0.288210 + 0.188390 = 1`, vs `1.000001` in Phase A).

### Obstruction W-3 (Route B — Permanently Park Weakly-Fitting $\mathcal{W}_3$)
- Both `Thm W26.1(a)` and Oracle `W18-P2` confirm $\mathcal{W}_3(C_5), \mathcal{W}_3(C_7)$ fail $\boxtimes$-closure (`G3`) immediately and `0` bounded-norm (`||T||_F <= 20`) weakly-fitting 3-tensors achieve $F < 4$ even at $n = 1$.
- **Concrete Phase B/D directive:** Park $\mathcal{W}_3$ permanently alongside all sound $\boxtimes$-closed $s$-tensor supports (`Thm W26.1`), and focus Phase B/D on coupling `Thm W26.2(a)–(c)'` into **Branch (i)** (e.g. comparing $S_{\mathrm{box}} \subseteq W_r^{\mathrm{odd}}$ against type-weighted Young–Beckner / Fourier's `G54(a)'`/`G55` or sublinear-dual-distance structural elimination!).
