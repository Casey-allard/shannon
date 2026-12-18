# Gen 7 Phase C — Surgical Obstruction Diagnosis: `@theorist-wild`

**Target:** [`gen7/wild/gen7_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen7/wild/gen7_proposal.md) (`#90`, Theorems W15.1–W15.3) & Phase B probes `W7-P1..P3` ([`#92`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen7/oracle/)).  
**Independent Verification:** [`audit_gen7_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen7/redteam/audit_gen7_phase_a.py) (exit 0, single-threaded, 2GB `prlimit`).

---

## 1. Theorem-by-Theorem Soundness & Barrier Audit

| Claim | Verdict | Exact Technical Status |
|---|---|---|
| **Thm W15.1 & Cor W15.1b** (Exact Exponential False-Twin Embedding Barrier, ZERO $\mathrm{diam}=2$) | **100% SOUND MATHEMATICS; MANDATORY NOTATION PATCH (`\boxtimes \overline{K_d}` $\to$ `[\overline{K_d}]`)** | 5-line proof is completely airtight for the **lexicographic product $G[\overline{K_d}]$** (complete $K_{d,d}$ on every edge of $G$, independent $\overline{K_d}$ on every slice) — confirmed exact by `#92` CP-SAT (`d=2 -> k=3 UNSAT, k=4 OPT`). **HOWEVER, $G \boxtimes \overline{K_d} = d \cdot G$ is $d$ disjoint copies of $G$, where Step 1 fails (see §2)!** |
| **Thm W15.2** (Global Missing-Edge Primal-SDP Extensive Decay — ZERO Dropped Blocks) | **100% SOUND — MAJOR TIER 2!** *(1 tiny line-57 micro-polish)* | Independently audited on full $N \times N$ matrix WITH empty slice $q_0=0$, singletons $q_1=q_2=1$, and **2 COMPLETE blocks** (`sym=0, edge=5.6e-17, min_eig=+6.93e-16`). `#92` `W7-P2` certifies ZERO-SDP **`0.89687 < 1.0`** at $r=5, \varepsilon=0.05$ (`0.90s`) and beats `W14.1(1)` on all 3 real sets (`W7-P3`). *(Micro-polish on L57 in §2.)* |
| **Thm W15.3** (Exact Lovász Parseval Cut-Drop Formula & Galois Non-Degeneracy) | **100% SOUND — TIER 2!** | Verified `r=1` worst 126-cut (`0.92643 < 1`), arc cut (`0.590619 < 1`), and $r=1,2$ Galois non-degeneracy. **Exact $r = 3$ minimal zero-drop cut identified: $S = U_3 = W_3^\perp$ (`g^T M_{\mathrm{Lov}}^{\otimes 3} g = 0` identically, §3)!** |

---

## 2. Mandatory Patches (Two Clean Precision Fixes)

### Patch 1 — Mandatory Graph-Product Notation Fix in `Thm W15.1` (and `Thm W14.4` Cross-Reference)
In `gen7_proposal.md` L13, L21–L34, and L103, the balanced-cluster complete $d$-blowup is written as the strong product $G \boxtimes \overline{K_d}$.
- **Why this is a literal notation error:** In the strong product $G \boxtimes \overline{K_d}$, two vertices $(t, i)$ and $(t', i')$ are adjacent iff $t \simeq_G t'$ AND $i \simeq_{\overline{K_d}} i'$. Since $\overline{K_d}$ has no edges, $i \simeq_{\overline{K_d}} i' \iff i = i'$, so **$G \boxtimes \overline{K_d} \cong d \cdot G$** ($d$ disjoint copies of $G$!), in which $(t, i) \not\sim (t', 0)$ for $i \neq 0$ (violating Step 1!) and `W15.1` is FALSE (`d \cdot C_7^c` embeds in $C_7^{\boxtimes 3}$ for $d=2$?! Wait: `2 \cdot C_7^c` embeds in $C_7^{\boxtimes 4}$ or with $K_d$-free twins in $O(r)$, NOT $\Omega(3.318^r)$!).
- **Exact Fix:** Replace $G \boxtimes \overline{K_d}$ with the **lexicographic product $G[\overline{K_d}]$** (where $(t, i) \sim (t', i') \iff t \sim_G t'$ for all $i, i' \in [d]$ — complete $K_{d,d}$ on every edge of $G$ and independent $\overline{K_d}$ on every slice!), which is the exact graph used in the proof of `Thm W15.1`, in `Thm W14.4`, and in `#92` CP-SAT! Also note `Cor W15.1b` extends effortlessly when $\delta(G_{\mathrm{tw}}) = 0$ by restricting to the non-isolated subset $V_+$.

### Patch 2 — Tiny Line-57 Monotonicity Micro-Fix in `Thm W15.2`
In `gen7_proposal.md` L57, the intermediate step $\frac{\bar q S(c)^r + \bar q \alpha_{\mathrm{opt}}}{1 + \bar q \alpha_{\mathrm{opt}}} \ge \frac{\bar q S(c)^r + \bar q \alpha_{\mathrm{glob}}}{1 + \bar q \alpha_{\mathrm{glob}}}$ relies on $x \mapsto \frac{A + x}{1 + x}$ being decreasing for $A = \bar q S(c)^r \ge 1$. When $\bar q < S(c)^{-r}$ (sparse empty slices with $N \ll 7^r$), $A < 1$ reverses that intermediate inequality — whereas simply dropping $+\bar q\alpha_{\mathrm{opt}} \ge 0$ in the numerator gives $\vartheta(H) \ge \frac{\bar q S(c)^r}{1 + \bar q \alpha_{\mathrm{glob}}}$ unconditionally for **ALL** $\bar q > 0$, preserving L59 unchanged!

---

## 3. Surgical Obstruction on `Thm W15.3`: Minimal $r = 3$ Degenerate Cut & Weak-Cut ($\eta > 0$) Gap

1. **Exact Minimal $r = 3$ Galois-Degenerate Cut (`audit_gen7_phase_a.py`):**  
   While `Thm W15.3` proves $g_S^\top M_{\mathrm{Lov}}^{\otimes r} g_S > 0$ for EVERY nontrivial cut at $r = 1, 2$, at **$r = 3$** the pure-kernel subspace cut $S := U_3 = W_3^\perp = \{x \in \mathbb{Z}_7^3 : x_1 + 2x_2 + 3x_3 \equiv 0 \pmod 7\}$ ($\rho = 1/7$) has nonzero Fourier support strictly inside $W_3 \setminus \{0\} = \{c(1,2,3) : c \in \mathbb{F}_7^*\}$, EVERY mode of which contains a $\{\pm 3\}$ coordinate! Thus $g_{U_3}^\top M_{\mathrm{Lov}}^{\otimes 3} g_{U_3} = \mathbf{0}$ identically (`-2.69e-15` in `audit_gen7_phase_a.py`)! *(Good sanity test for Phase D: check that `Thm W15.2` immediately crushes the $U_3$-cut graph!)*
2. **Weak-Cut Interpolation ($\eta > 0$ Cross-Cut Retention — Explaining `#92` `W7-P2(b)`!):**  
   `#92` `W7-P2(b)` revealed dramatic weak-cut stability on the coordinate arc cut $S = \{0,1,2\}\times\mathbb{Z}_7$: retaining even **$\eta = 50\%$** of crossing edges keeps exact SDP ratio at **`0.53858`** (nearly unchanged from `0.52748` at $\eta = 0$!). Yet `Thm W15.3` requires $\eta = 0$ (because for $\eta > 0$, a block-diagonal matrix $\mathrm{diag}(M_S, M_{\bar S})$ gives only the *average* $\frac{1}{2}(\vartheta_S + \vartheta_{\bar S})$ instead of the *sum* $\vartheta_S + \vartheta_{\bar S}$!).

---

## 4. Concrete Phase D Patch & Mutation Targets

1. **Mandatory Patches:** Fix $G \boxtimes \overline{K_d} \to G[\overline{K_d}]$ in `Thm W15.1` (and note the clarification for `Thm W14.4`), and apply the 1-line $\bar q S(c)^r < 1$ micro-fix on `Thm W15.2` L57.
2. **Primary Mutation Target — Weak-Cut Interpolation Primal SDP (`Thm W15.4`):**  
   Extend `Thm W15.3` continuously to **weakly-coupled cuts** ($0 \le \eta < 1$ fraction of cross-cut edges retained across $(S, \bar S)$) via a 2-block Schur-complement / cross-cut missing-edge primal:
   $$A_{\mathrm{cut}}(\gamma, \alpha) \;:=\; \begin{pmatrix} \frac{1}{\rho} M_{\mathrm{Lov}}^{\otimes r}[S, S] & \gamma\,(M_{\mathrm{Lov}}^{\otimes r}[S,\bar S] + \text{missing cross-cut}) \\ \gamma\,(\cdots)^\top & \frac{1}{1-\rho} M_{\mathrm{Lov}}^{\otimes r}[\bar S, \bar S] \end{pmatrix} + \alpha I$$
   (or combining `W15.3`'s $g_S$ mode with `W15.2`'s cross-cut missing-edge block $(1-\eta)^{-1}(A_{\mathrm{cut,base}} - A_{\mathrm{cut},H})$!), certifying a strict drop `< 1.0` for ALL $\eta \in [0, \eta_0)$ on the coordinate arc cut (`#92` `W7-P2(b)`) AND proving the exact handover against `Thm W15.2` on our $r = 3$ degenerate cut $U_3 = W_3^\perp$!
3. **Complete Handover Map (`#92` `W7-P1`):** Incorporate `#92` `W7-P1`'s clean 3-way handover on perturbed $2 \cdot ((C_7^c)^{\boxtimes r}[\overline{K_2}])$ (`Cor W15.1b` at $\varepsilon \le 0.01$ $\longleftrightarrow$ `Thm W14.4` `Tr(Gamma) = 0.980..0.600` across ALL $\varepsilon \in (0, 0.25]$ $\longleftrightarrow$ `Thm W15.2` at high $\varepsilon$), noting that **`Thm W14.4` + `Cor W15.1b` ALREADY close the ENTIRE perturbed balanced-cluster family across ALL $\varepsilon \in [0, 0.25]$!**
