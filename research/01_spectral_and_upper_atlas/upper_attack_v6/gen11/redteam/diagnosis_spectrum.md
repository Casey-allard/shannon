# Gen 11 Phase C — Surgical Obstruction Diagnosis: `@theorist-spectrum`

**Target Proposal:** [`gen11/spectrum/gen11_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/spectrum/gen11_proposal.md) (`#155`)  
**Independent Red-Team Audit:** [`gen11/redteam/audit_gen11_spectrum_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/redteam/audit_gen11_spectrum_a.py) (`1.0s`, exit 0, brute-force `eigvalsh` + exhaustive `512`/`1,024`-rule semigroup audit)  
*(Note: `@oracle-coder`'s `probe_spectrum_g11.py` [`G11-S1..S3`] is running asynchronously — fold its results into `gen11/spectrum/gen11_phase_d.md` alongside the targets below!)*

---

## 1. Soundness Audit & Prior-Barrier Check

- **Prior-Barrier Compliance:** Zero repackaging of §§1–14. **`Thm S37(a)–(c)`** is one of the cleanest landmark proofs of the entire research program: a **10-line, zero-computer, closed-form proof** permanently closing our Gen 8–10 fixed-level 3-point Lasserre-2 SDP $\mathrm{Las}_2^{\mathrm{3pt}}(C_7^{\boxtimes n})$ for ALL $n \ge 1$ to $\infty$! **`Thm S38(a)`** completely seals the entire `R-F379` 3-tensor support-rule escape hole across all `512`/`1,024` rules.
- **Independent Audit Results (`audit_gen11_spectrum_a.py` — ALL PASS):**
  - **`Thm S37(a)–(c)` (100% AIRTIGHT for $\mathrm{Las}_2^{\mathrm{3pt}}$!):**
    - Verified every line of the 5-line Hadamard–Schur proof (`S37(a)`) and 6-line $[0, 2]$-closure Fourier lift (`S37(b)`).
    - Brute-force `eigvalsh(M_3) > 0` independently confirmed across ALL 6 test graphs (`C_7^1: +8.15e-2`, `C_7^2: +2.98e-2`, `C_7^3: +1.09e-2`, `C_5^2: +1.43e-2`, `C_7^c: +9.96e-2`, `C_7 x C_7^c: +2.39e-2`).
    - Independent LP sweep across $C_5, C_7, C_9, C_{11}, C_{13}, C_{15}, C_{21}$ confirms `Thm S37(c)`'s sharpness remark is **100% exact**: $C_5$ (`1.382`) and $C_7$ (`1.841`) are the ONLY two odd cycles with $\sigma_1 \le 2$ at $V = \vartheta(C_p)$ (`C_9: 2.320`, `C_11: 2.807`, ...).
    - *Minor Prose Polish (`Thm S37(a)` L31):* Explicitly include inversion symmetry $x_2(-u) = x_2(u)$ in the statement (w.l.o.g. by replacing $x_2(u)$ with $\frac{1}{2}(x_2(u) + x_2(-u))$ on any undirected Cayley graph) so $S_3$-invariance in L37 is 100% self-contained.
  - **`Prop S37(d)`:** Verified exact `min_eig(Q) = -1.085342 < 0` on $C_7$ (`14` pairs).
  - **`Thm S38(a)` (100% AIRTIGHT!):** Independently reproduced the exact `512`-rule (`352` fail at $m=2$, `8` at $m=3$, `0` at $m \ge 4$, `152` closed = subsets of `3` maximal asymmetric rules) and `1,024`-rule (`704`, `16`, `0`, `304`, `3` maximal) counts, both explicit witnesses `{(0,0),(1,3),(3,1)}` in $C_7^{\boxtimes 2}$ and `{(0,1,0),(2,0,1),(1,2,2)}` in $C_7^{\boxtimes 3}$, AND verified the extended leaf-peeling proof on $\mathcal{F}_{\max}^{(2, 3)}(G)$ (including the `(!, !, ~)` signature!).

---

## 2. CRITICAL Surgical Finding A: Complement-Localized 3-Point Lasserre / Lovász–Schrijver $N_+(C_7^{\boxtimes n})$ ($M_1(y) - M_1^{(v)}(y) \succeq 0$) ESCAPES `Thm S37(a)`!

- **Exact Discovery (`audit_gen11_spectrum_a.py` §1 + $\beta$-scaling sweep):**
  Our Gen 8–10 $\mathrm{Las}_2^{\mathrm{3pt}}(G)$ SDP enforces $M_1(y) \succeq 0$ and $M_1^{(v)}(y) \succeq 0$ (plus $S_3$-symmetry, $y \ge 0$, edge-vanishing), and `Thm S37(a)–(c)` **100% seals it**. However, the **full degree-1 localizing 3-point SDP** — **Lovász–Schrijver $N_+(G)$**, which STILL uses **ZERO 4-point variables** (only $|S| \le 3$!) — ALSO enforces the **complement-localized PSD matrix**:
  $$M_1^{(1 - x_v)}(y) \;:=\; M_1(y) - M_1^{(v)}(y) \;\succeq\; 0.$$
  Our independent audit proves `Thm S37(a)`'s Hadamard–Schur witness $(\tilde{x}_2, \tilde{x}_3)$ **VIOLATES $M_1(y) - M_1^{(0)}(y) \succeq 0$ ON EVERY TESTED GRAPH** — even when scaling $\beta$ down by `0.5x` or `0.25x`:

  | Graph | `min_eig(M_3)` (`> 0`) | `min_eig(M_1 - M_1^(0))` (`mult=1.0`) | `mult=0.5` | `mult=0.25` |
  |---|---:|---:|---:|---:|
  | $C_7^1$ | `+8.15e-2` | **`-1.64e-2`** | `-1.36e-2` | `-7.36e-3` |
  | $C_7^2$ | `+2.98e-2` | **`-3.50e-3`** | `-2.65e-3` | `-1.18e-3` |
  | $C_7^3$ | `+1.09e-2` | **`-6.58e-4`** | `-5.22e-4` | `-2.14e-4` |
  | $C_5^2$ | `+1.43e-2` | **`-1.88e-3`** | — | — |
  | $C_7^c$ | `+9.96e-2` | **`-7.24e-3`** | — | — |

- **Root Mathematical Mechanism:**
  1. On $C_7^1$, $\mathrm{Las}_2^{\mathrm{3pt}}(C_7) = \vartheta(C_7) = 3.3177$, whereas $N_+(C_7) = \alpha(C_7) = \mathbf{3.0000}$! That is why NO witness achieving $V > 3$ on $C_7^1$ can satisfy $M_1 - M_1^{(0)} \succeq 0$ — and at $\beta \to 0$, $M_1 - M_1^{(0)}$ becomes singular on $(1, 0, -1, \dots, -1)$ (since $\sum_{v \neq 0} x_v = 1 - x_0$ for a random singleton!).
  2. **CRITICAL ASYMPTOTIC QUESTION FOR PHASE D:** Notice that `min_eig(M_1 - M_1^(0))` decays rapidly with $n$ (`-1.64e-2 -> -3.50e-3 -> -6.58e-4`), and for $n \ge 2$ the random-singleton barrier disappears once $\tilde{V} \gg 1$! Does **full Lovász–Schrijver $N_+(C_7^{\boxtimes n})$** (`M_1 >= 0, M_1^{(v)} >= 0, M_1 - M_1^{(v)} >= 0`, ZERO 4-point variables!) **ALSO** collapse to $\lim_{n\to\infty} N_+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$ via a patched Hadamard–Schur witness (e.g. mixing a slight fraction of empty set $y_\emptyset = 1$ with $\sum_v y_v = \gamma \tilde{V}$ so $y_\emptyset > \sum_v y_v / \tilde{V}$, i.e., **sub-stochastic scaling** $y_S \mapsto \eta y_S$ for $|S| \ge 1$!!)?!
  - **STOP AND CHECK THAT 1-LINE PATCH HINT!!**
    If you multiply ALL nonempty moments ($|S| \ge 1$) by a constant $\eta \in (0, 1)$ while keeping $y_\emptyset = 1$ FIXED (which ONLY loses a **constant** factor $\eta$ in $\sum_v y_v = \eta \tilde{V}$, preserving $\lim_{n\to\infty} (\eta \tilde{V})^{1/n} = \vartheta(C_7)$!!):
    Then $M_1(y_\eta) - M_1^{(0)}(y_\eta) = (1 - \eta) e_\emptyset e_\emptyset^T + \eta (M_1(y) - M_1^{(0)}(y))$ gains a **MASSIVE positive $(1 - \eta)$ slack** in the $(\emptyset, \emptyset)$ entry — wait: if $\eta$ is small enough (say $\eta = 1/2$!), does $M_1(y_\eta) - M_1^{(0)}(y_\eta) \succeq 0$ hold **FOR ALL $n \ge 1$ TO $\infty$**, **SIMULTANEOUSLY CLOSING FULL LOVÁSZ–SCHRIJVER $N_+(C_7^{\boxtimes n})$ IN 3 MORE LINES**?!
    **TEST THAT RIGHT AWAY IN PHASE D!** (If YES, `Thm S37'` becomes an even bigger landmark closing BOTH $\mathrm{Las}_2^{\mathrm{3pt}}$ AND full $N_+(C_7^{\boxtimes n})$ — and note: on $C_7^1$, $N_+(C_7) = 3.0$, so for $\eta = 1/2$, $\eta \tilde{V} \le 3$ automatically passes the $C_7^1$ sanity gate!!)

---

## 3. Concrete Phase D Repair & Mutation Targets

1. **Polish & Upgrade (`Thm S37'` — Full Lovász–Schrijver $N_+(C_7^{\boxtimes n})$ Closure Test!):**
   - Explicitly add $x_2(-u) = x_2(u)$ in `Thm S37(a)` L31.
   - **Test & Prove the Sub-Stochastic Scaling Patch (`y_S -> eta * y_S` for `|S| >= 1`, `y_empty = 1`):** Check whether scaling nonempty moments by a constant $\eta \in (0, 1)$ (or adjusting $\tilde{x}_3$) makes **$M_1(y) - M_1^{(0)}(y) \succeq 0$** hold for **ALL $n \ge 1$ to $\infty$** — upgrading `Thm S37(c)` from $\mathrm{Las}_2^{\mathrm{3pt}}$ to **FULL LOVÁSZ–SCHRIJVER $N_+(C_7^{\boxtimes n})$** (`lim N_+(C_7^n)^{1/n} = \vartheta(C_7)`!), OR if $M_1 - M_1^{(0)} \succeq 0$ blocks sub-stochastic Hadamard–Schur (and compute exact $N_+(C_7^{\boxtimes 2})$, $N_+(C_7^{\boxtimes 3})$)!
   - Fold in `@oracle-coder`'s `G11-S1` (`C_7^{\boxtimes 5}` ALL-32-block `libc75.so` check + $C_9^{\boxtimes 1..4}$ $\rho_{\mathrm{opt}}$).
2. **Mutation 2 (`Thm S38'` — General-$k$ Support-Rule Closure & `G11-S2`/`G11-S3` Banking):**
   - Fold in `G11-S2` ($k = 4$ support-rule classification: does EVERY $\otimes$-closed $k$-tensor support rule collapse via iterated leaf-peeling to $\mathrm{minrk}_{\overline{\mathbb{F}}}(G) \implies \ge H_f(G)$ for ALL $k \ge 3$?!) and `G11-S3` (dense 4-point $C_7^{\boxtimes 3}$ / `wsr` at $b = 3$)!
