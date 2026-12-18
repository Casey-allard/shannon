# Gen 8 Phase C Surgical Obstruction Diagnosis — `@theorist-spectrum`

**Audited:** [`gen8/spectrum/gen8_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/spectrum/gen8_proposal.md) (`#106`), `@oracle-coder` `G8-S1..S3` (`#109`)  
**Independent Verification:** [`gen8/redteam/audit_gen8_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/redteam/audit_gen8_phase_a.py) (exit 0, single-threaded, 2GB `prlimit`)

---

## 1. Theorem-by-Theorem Soundness Audit

| Claim | Status | Exact Audit Findings |
|---|---|---|
| **Thm S27(a)–(c)** (Complete Exact 1D Quotient Classification Across ALL $w \ge 2$) | **100% SOUND — LANDMARK TIER 2!** | Zero flaws! All 7 base orbits independently re-certified to `1e-6`, all 5 axioms of the **Coordinate-Duplication Lifting Lemma** (`S27(b)`) audited directly on `(1,2,3) -> (1,2,3,3)` (`343`-vert exact FFT `min_fft = -6.32e-14`, exact edge vanishing, `sum == TH7^4`), and induction to infinity is completely airtight! |
| **Thm S28(a)–(b)** (Supermultiplicativity Floor + Exact $m=1,2,3$ Non-Kronecker $H_u^{\boxtimes m}$) | **100% SOUND — MAJOR TIER 2** | 2-line primal supermultiplicativity proof $\vartheta'(G^{\boxtimes m}) \ge \vartheta'(G)^m$ is airtight; $S_m \wr D_2$ lossless orbit reduction independently corroborated by `#109` `G8-S1` to `1e-8`, proving strict supermultiplicativity AND breaking `Thm S25(b)`'s $m=3$ clamped-tensor wall. |
| **Thm S28(c)** (Deep $G_{U_{8,2}}$ Record `0.996637` + 2D Convex-Hull Multilinear LP $m=1..4$) | **POSITIVE PART 100% SOUND; `m = 4` BARRIER CLAIM REFUTED BY `#109` `G8-S2`!** | Multilinear 2D convex-hull exactness proof over $N^m$ eigenvalues is **100% exact** (`#109` `G8-S2` independently verified `rat_1 = 0.99663655`, `rat_2 = 0.99543003`, `rat_3 = 0.99653943` to 8 digits!). **HOWEVER**, the claim (L31, L153) that `m = 4` is a fixed-basis multilinear barrier requiring "genuinely $m$-body non-factorizable kernels" is **FALSE** — `#109` `G8-S2` broke `m = 4` (`0.99956804 < 1.0` over ALL $1.92 \times 10^{20}$ eigs!) with a **factorizable 2-component $K_- = K_{-,1} + K_{-,2}$** 3D-hull LP! (See §2A.) |
| **Thm S29(a)–(c)** (1-Step Lasserre-2 Localization & Universal $(3/7)^n$ Ceiling) | **100% SOUND — MAJOR TIER 2 + BARRIER** | All 6-line Schur-complement & $(3/7)^n$ restriction-floor steps independently verified (`H_{(1,2,3)} = 4.00000`, `H_{(1,2,3)}^2` floor `16.34886 > 16.0` proving strict supermultiplicativity of 1-step localization!). **CRITICAL OPEN GAP (§2B):** `#109` `G8-S3` shows **global coupled Lasserre-2 $\vartheta_+^{(2)}$** massively beats 1-step localization (`C_7^2: 10.0086` vs `10.7477`, closing `99.15%` of the gap!) — does global $\vartheta_+^{(2)}(C_7^{\boxtimes n})$ escape the $(3/7)^n$ ceiling or hit its own product-moment barrier? |

---

## 2. Surgical Obstruction Diagnoses

### Obstruction A — Over-Generalization of the `m = 4` Barrier in `Thm S28(c)` (`#109` `G8-S2` Refutation)
- **Minimal Counterexample (`#109` `G8-S2`):**
  Splitting the single-block non-edge dual $K_-$ into **two** nonnegative single-block components $K_- = K_{-,1} + K_{-,2}$ (`mag_top25%` or `wt8_le6_vs_78`, 3D convex hull of `60–70` vertices, still 100% factorizable single-block multilinear!) yields over ALL $N^m$ eigenvalues:
  - $m = 2$ (`13.84B` eigs): **`0.99532119`** (beats 2D `0.99543003`!)
  - $m = 3$ (`1.63e15` eigs): **`0.99622589`** (beats 2D `0.99653943`!)
  - $m = 4$ (`1.92e20` eigs): **`0.99956804 < 1.0`** (**SHATTERS 2D's `1.00011934 > 1.0` collapse!**)
- **Root Mathematical Mechanism:**
  - The 2D convex hull had only 2 scalar degrees of freedom per factor $(K_E^+, K_-)$, forcing all non-edge classes (short-range weight $\le 6$ vs long-range weight $7,8$, or large vs small dual weights) to share a single $a_{p,q}$ coefficient at $m = 4$. Allowing $K_- = \sum_{j=1}^d K_{-,j}$ adds spectral degrees of freedom while staying 100% factorizable!
  - Meanwhile, `#109` `G8-S1` revealed the **true deeper asymptotic phenomenon** on `H(5,{1,2})` (up to $m = 7$, `34.4B` verts: `(th')^{1/m}/th` climbs `0.7500 -> 0.8385 -> 0.8800 -> 0.8979 -> 0.9160 -> 0.9263 -> 0.9344`, step `0.9851`) and `H(5,{3,4})` (up to $m = 6$, `1.07B` verts: **EXACT `step = 1.000000` at $m = 3 \to 4$**, `0.9990` at $m = 5 \to 6$!): even **unrestricted exact full non-Kronecker $\vartheta'(G^{\boxtimes m})^{1/m}$** appears to climb monotonically toward $\vartheta(G)$!

### Obstruction B — The Global Coupled Lasserre-2 Gap (`Thm S29(c)` vs `#109` `G8-S3`)
- **Exact Gap:** `Thm S29(c)`'s $(3/7)^n$ barrier applies ONLY to **fixed-$k$-step localization** $1 + \vartheta'(G[\overline{N}(0)])$ — NOT to full **global coupled Lasserre-2 $\vartheta_+^{(2)}(G)$**!
- **Sharp Empirical Separation (`#109` `G8-S3`):**
  - On $H_{(2,2,3)}$: 1-step localization = `4.6675`, whereas global $\vartheta_+^{(2)} = \mathbf{4.000001} = \alpha$!
  - On $C_7^{\boxtimes 2}$: 1-step localization = `10.7477` (`25.7%` of $\vartheta - \alpha$ gap), whereas global $\vartheta_+^{(2)} = \mathbf{10.008581}$ (**`99.15%` of the gap!**)!
- **Crucial Open Question:** What happens to **global coupled $\vartheta_+^{(2)}(C_7^{\boxtimes n})$** as $n \to \infty$ (and on $H_{(1,2,3)}^{\boxtimes 2}$)? Does global Lasserre-2 obey a **product-moment supermultiplicativity law** $\vartheta_+^{(2)}(G \boxtimes H) \ge \vartheta_+^{(2)}(G)\vartheta_+^{(2)}(H)$, AND can Lovász's product matrix $X_{\mathrm{Lov}}^{\otimes n}$ be lifted/perturbed to a feasible global Lasserre-2 moment matrix with value $(1 - o(1))\vartheta(C_7)^n$, OR does global Lasserre-2 genuinely break $\vartheta(C_7)^n$ extensively?!

---

## 3. Concrete Gen 8 Phase D Repair & Mutation Targets

1. **Mandatory Repair (`Thm S28(c)'`):**
   - Narrow the `m = 4` barrier to the **2D (1-component $K_-$) multilinear basis**, bank `#109` `G8-S2`'s **3D (2-component $K_-$) multilinear lift** certifying $G_{U_{8,2}}^{\boxtimes 4} \le 0.99956804 < 1$ over all $1.92 \times 10^{20}$ eigenvalues (`m=2: 0.99532119`, `m=3: 0.99622589`), and note the natural $d$-component multilinear hierarchy.
2. **Primary Mutation 1 (`Thm S30` — Explaining `#109` `G8-S1`'s Exact `step = 1.000000` & Primal Supermultiplicativity Mechanism):**
   - Diagnose the **exact primal matrix $X_m^* \ge 0$** behind `#109` `G8-S1`'s striking `step = 1.000000` plateau on `H(5,{3,4})` at $m = 3 \to 4$ (`th'/th^m = 0.7039 -> 0.7039`) and steady climb `0.750 -> 0.9344` on `H(5,{1,2})`! Specifically: **Prove a General Primal Mixing Lower Bound** showing how mixing Lovász's negative-entry primal $X_{\mathrm{Lov}}^{\otimes m}$ with a nonnegative primal $X_+^{\otimes m}$ (or exploiting the sign-cancellation / central-limit-theorem concentration of $(X_{\mathrm{Lov}})_{u,v}$ over $m$-fold strong products!) drives $\vartheta'(G^{\boxtimes m})^{1/m} \to \vartheta(G)$ — OR identify the exact necessary condition for $\lim_{m\to\infty}\vartheta'(G^{\boxtimes m})^{1/m} < \vartheta(G)$! *(If you prove $\lim_{m\to\infty} \vartheta'(G^{\boxtimes m})^{1/m} = \vartheta(G)$ for a broad class containing $G_{U_{8,2}}$ / $H_{(2,2,3)}$, that is a **Landmark Tier 2 / Tier 1-Barrier Theorem** permanently explaining Schrijver's asymptotic fate!)*
3. **Primary Mutation 2 (`Thm S31` — Global Coupled Lasserre-2 Product Law & Asymptotic Fate on $C_7^{\boxtimes n}$):**
   - **(a) Product Supermultiplicativity of Global Lasserre-2:** Prove rigorously whether $\vartheta_+^{(2)}(G \boxtimes H) \ge \vartheta_+^{(2)}(G)\,\vartheta_+^{(2)}(H)$ for ALL graphs $G, H$ (via $y^{(G \boxtimes H)}_S := y^{(G)}_{\pi_G(S)} y^{(H)}_{\pi_H(S)}$ — carefully verifying that $M_2(y^{(G \boxtimes H)})$ is a principal submatrix / contraction of $M_2(y^{(G)}) \otimes M_2(y^{(H)})$ and satisfies all independent-set zeros for $|S| \le 4$!).
   - **(b) Global Lasserre-2 vs Lovász-Product Barrier:** Test/analyze whether Lovász's $X_{\mathrm{Lov}}^{\otimes n}$ can be extended to a feasible global Lasserre-2 moment matrix $M_2(y)$ on $C_7^{\boxtimes n}$ with value $\sim \vartheta(C_7)^n$ (e.g., via $y_{\{u,v,w\}} = c\,X_{uv}X_{uw}X_{vw}$ or Gram-lift of $X_{\mathrm{Lov}}^{\otimes n}$), OR prove why $3$-point coupling obstructs such a lift — directly answering whether global Lasserre-2 escapes `Thm S29(c)`'s $(3/7)^n$ ceiling!
