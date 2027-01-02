# Move 154 · Dedicated Specialist Dossier — Human DNA, Genetic Code, Chromatin Geometry, RNA Splicing & Human Genome Project Mathematics (`dna-genomics-scout`)

**Author:** `dna-genomics-scout` (Gemini Neon XHigh) · **Campaign:** `research/08_open_exploration/2027-01-02_move154-three-door-invention-teams/` · **Date:** 2027-01-02 UTC · **Base HEAD:** `f947b19c7` (post-Move 153)
**Target:**
$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$
**Certified Corridor (UNCHANGED):**
$$3.258840066218353\;[\text{Lean 4}] \;<\; \mathbf{3.25885888404125}\;[\text{Move 152 Ocean}] \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954\;[\text{Lean 4}].$$
Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **OPEN**.

**Epistemic Tags Used Strictly Throughout:** `proved` · `computer-assisted (exact)` · `numerical` · `conjecture` · `refuted`.

---

## 0. Executive Summary & 5-Domain Verdict Matrix

A first-principles mathematical translation and live computational audit of all five human DNA / genetic code / chromatin / RNA splicing / Human Genome Project (HGP) mechanisms yields **zero pop-science illusions**, **four new exact theorems/obstructions**, **one major constructive roadmap diagnostic for Door 1B (`S_2` de Bruijn potential surge to `420.035 = 3.3470^5 > \vartheta_7^5`)**, **one sharp structural no-go for Door 1A (`H2` Watson–Crick cross-link & diploid rigidity)**, and **clean calibration-verified no-gos & cross-pollination hooks for Doors 2–3**.

| # | Genomic / HGP Domain & Math Primitive | Repo Prior-Art Lineage (`atlas_query` + `archive_search`) | Live Move 154 Door Target | Honest Verdict & Exact Result | Epistemic Tag |
| :-: | :--- | :--- | :---: | :--- | :--- |
| **1** | **Genetic Code, Crick Wobble & Arquès–Michel $C^3$ Circular / Comma-Free Codes** (Confusable Sardinas–Patterson Flower Automaton) | `genetic`/`codon`/`Lyndon`/`Sardinas`: **`0` hits**; relates to `B91`, `B191`, `FLOW_PRICE.md`, `seat_psiC Thm C` | **Door 1B** (`>3.2623`) | **Exact Theorem + Kill-Test:** Global reading-frame multiplexing buys only $O(1)$ bits (0 rate gain). Local frameshifting requires a **Confusable Sardinas–Patterson DAG** (`Thm D1.1`). Exhaustive exact MILP over all $\{1,2\}$ codes & safe overhangs $R \subseteq \mathbb{Z}_7$ locks at **`3.000000`** (`0` gain from `delay >= 1` over `delay = 0`); single 1-pitch acceptor splicing on $I_{10}$ stays locked at **`\sqrt{10}`**. | `proved` (`Thm D1.1`) · `computer-assisted (exact)` (`Proto 1A`) |
| **2** | **Exon–Intron Splicing, Phase `0/1/2` Tracking, Donor/Acceptor Motifs & Recursive Splicing** (`delay = 1` splicing on $I_{367}$, multi-phase $S_2$) | `exon`/`intron`: **`0` hits**; `splicing`: only M118 `ACT16`; extends Move 153 `Probe IIb` (`delay=0`, `-2.50` wall) & `Thm 5.1` (`3.262327`) | **Door 1B** (`>3.2623`) | **Major Extension of Move 153 `Probe IIb`:** `Lemma D2.1` proves 0-deletion splicing fails on any maximal IS. Allowing deletions with **1-pitch acceptor motifs `S`** slashes single-word deficit **`54×`** (`-2.7421 -> -0.0502` at `|S|=2`, `min_del=1`, `cS=107`). Yet **exact full-$\mathbb{Z}_7^4$ MILP** (`8/8` `|S|<=4` `kOptimal`) proves massive LP-to-MIP collapse: `+62..+265` fractional LP surplus $\to$ **exact `0.0000` (`|Y|=0`)**. Escaping requires multi-frame acceptor states (`cS > r^4`) or multi-phase recursive splicing. | `proved` (`Lemma D2.1`) · `computer-assisted (exact)` (`Proto 1B`, `8/9` `opt=True`) |
| **3** | **B-DNA `10.5 bp/turn` (`= 3 × 3.5`), 147 bp Nucleosomes, Supercoiling $Lk = Tw + Wr$ & CTCF Loops** | `supercoiling`/`writhe`/`nucleosome`/`chromatin`: **`0` hits**; reduces to `B186` (Bianchi), `B188` (Snapping), `Thm H6.2` (`T_MDS`), M153 `Lemma 4.1`, `Asset #9` | **Upper (DEAD) / Door 1B (Shear)** | **Mirage Refuted Cleanly:** (a) `10.5 = 3 × 3.5` is trivial homothety; Universal Snapping $\lfloor 2x\rfloor \bmod 7$ maps any $(\mathbb{R}/3.5\mathbb{Z})^n$ packing losslessly to $C_7^{\boxtimes n}$ (`22,065` separated pairs, `0` violations). (b) Any local twist-strain / writhe upper bound is **unconditionally killed** by `Thm H6.2` (`\Theta_{\mathrm{lift}} = \Theta` via `T_MDS`) + M153 `Lemma 4.1`. Only residue is nonlinear shear (`Asset #9`). | `proved` (`B188`, `H6.2`, `L4.1`) · `computer-assisted (exact)` (`Proto 3B`) |
| **4** | **HGP Sequence Assembly (Pevzner De Bruijn Eulerian Flow, Paired-End Mate-Pair Bridging, BWT, Nanopore $k$-mer) & DNA Storage** | `Eulerian`/`mate-pair`/`nanopore`/`Burrows`: **`0` hits**; M100 `ocean_flow.txt` implicitly used a $B(7,4)$ circulation; `FLOW_PRICE.md` characterizes state graphs | **Door 1B** (`S_2` & `k^*=3` escape) | **Two Breakthrough Exact Diagnostics:** (a) **`Thm D4.1` (`proved`):** Raw 1-step de Bruijn subgraphs on $H_{\text{state}} = C_7^{\boxtimes m}$ obey $\deg_{\text{in}}(w) \le 3 \implies \rho \le 3$ for **all $m \ge 1$**; escaping requires **HGP paired de Bruijn (mate-pair)** state-graph thinning (`FLOW_PRICE.md`). (b) **Exact De Bruijn Potential Dual (`Proto 1C`):** Proves **`X_0` (`I_367`) has ZERO de Bruijn flow jump (`367.000000`, `0` overloaded cells, `phi_span=0`)** — explaining M153 `7-bar` collapse at ALL $k \to \infty$! Meanwhile **`U_{1352}` jumps `+8.55` to `380.548099`** (`2,853` overloaded cells) and **`S_2` surges `+24.02` to `420.035486 = 3.347011^5 > \vartheta_7^5`** (`3,716` overloaded cells, `phi_span=1.1613`)! | `proved` (`Thm D4.1`, Dual) · `computer-assisted (exact)` (`Proto 1C`, `gap < 1e-8`) |
| **5** | **Watson–Crick Complementarity, Hopfield–Ninio Kinetic Proofreading, Diploid Masking & CRISPR** | `Watson`/`proofreading`/`diploid`/`histone`/`CRISPR`: **`0` hits**; connects to M153 Track 3 (`W_H^{Aut}`), `ConicSubmultCollapse.lean`, `G0`, `D3-M3` | **Door 1A (`H2`) & Door 3** | **Two Exact Obstructions + Calibration:** (a) **Door 1A (`H2`):** `Prop D5.1` proves diploid recessive vertices leave $J'(H)$ unchanged (`lin_W_supp=0`), and strict $J'(H) > J'_{\mathrm{prop}}$ requires an **irrational** direction in $W_H^{\mathrm{Aut}}|_{\mathrm{supp}(F_H)}$. Adding **`+114` simultaneous Watson–Crick cross-links to $C_7^2$** (`+50` to $G_{43}$, `+35` to $K_{42}$) keeps $\vartheta = \vartheta_7^2$ yet stays locked at **`ker_M=25`, `lin_W=psd_W=0`** (`d_sym=325 << 700..866` non-edges); complements `G_43_bar`/`K_42_bar` break linear overdetermination (`lin_W_supp=7,3`) yet collapse to **`psd_W_supp=0`**. (b) **Door 3:** `Prop D5.2` proves linear non-reversible proofreading $M(\gamma)$ fails at **`n = 2`** for all $\gamma \neq 0$; nonlinear excision $E(f)=f\cdot\mathbf{1}_{Af=0}$ kills `100%` of `G0` and `46.4%` of `S_401` (`0%` on true ISs), mapping directly onto `D3-M3`. | `proved` (`Props D5.1–D5.2`) · `numerical` (`CLARABEL` `Proto 2/2B`) · `computer-assisted (exact)` (`Proto 3A`) |

---

## 1. Domain 1 — Genetic Code, Crick Wobble & Arquès–Michel $C^3$ Circular / Comma-Free Codes

### 1.1 Exact Mathematical Translation & Prior-Art Lineage
- **Prior-Art Check:** `atlas_query.py --search` and `archive_search.py` return **`0` hits** for `genetic`, `codon`, `Lyndon`, `Sardinas`, and `wobble` (only Move 153 Track 5 used the colloquial word "wobble" for sliding bars). Mathematically, finite-state frame-synchronizing codes sit adjacent to `B91` (bounded continuation width), `B191` (1-step Markov renewal), `FLOW_PRICE.md` (state-graph transition tables), and `seat_psiC Thm C` (bounded-complexity ceiling $< \vartheta_7$).
- **Crick Wobble (1966) vs. $C_7^{\boxtimes n}$:** In biological translation, codon positions 1–2 are strict Watson–Crick while position 3 has asymmetric wobble confusability (`G-U`, `I-U/C/A`), giving a non-isotropic strong product $K_4^{\mathrm{ind}} \boxtimes K_4^{\mathrm{ind}} \boxtimes G_{\mathrm{wobble}}$. By contrast, $C_7^{\boxtimes n}$ is isotropic across all $n$ coordinates. Hence biological wobble coloring maps to standard graph coloring / fractional clique cover (`B1`), not a new attack on $\Theta(C_7)$.
- **Comma-Free Codes (Crick–Griffith–Orgel 1957; Eastman 1965) & Arquès–Michel $C^3$ Circular Codes (1996):** A code $X \subseteq \Sigma^\ell$ is **circular** iff every circular concatenation has a unique parsing into $X$ — equivalently, its **flower / overlap automaton** is acyclic (a DAG), guaranteeing reading-frame synchronization within bounded delay $k_{\max} < \infty$ (in human genes, the maximal 20-codon $C^3$ circular code $X_0$ synchronizes within $\le 13$ nucleotides, zero punctuation).
- **Rate-Arithmetic Trap (Global vs. Local Frame Multiplexing — `proved`):** A common mirage is proposing a union of $K$ globally frame-shifted codes $\bigcup_{r=0}^{\ell-1} \sigma^r(C^m)$. That multiplies code size by at most $\ell = O(1)$, contributing $\ell^{1/(\ell m)} \to 1$ (**zero asymptotic rate gain**). To beat `3.258859` or Move 153 `Thm 5.1`'s `3.262327`, reading-frame switches must occur **locally at $\Omega(n)$ positions** (analogous to ribosomal frameshifting and variable-length intron splicing), while maintaining zero-error decodability across $C_7$ confusion edges.

### 1.2 Theorem D1.1 — Exact Confusable Sardinas–Patterson / Circular-Code Criterion (`proved`)
Let $\mathcal{D} \subset \bigcup_{L=1}^{L_{\max}} \mathbb{Z}_7^L$ be a finite variable-length dictionary. Define the **Confusable Overlap Automaton** $\mathcal{F}_{C_7}(\mathcal{D})$:
- **Initial overhangs** $\mathcal{I}_0$: all proper suffixes $v[|u|:]$ for distinct $u, v \in \mathcal{D}$ with $|u| < |v|$ and $u \sim_{C_7^{|u|}} v[:|u|]$ (requiring pairwise separation among equal-length words in $\mathcal{D}$).
- **Overhang transitions:** From overhang $r$ and any $w \in \mathcal{D}$ with $r[:m] \sim w[:m]$ ($m = \min(|r|, |w|)$): if $|w| = |r|$, transition to **`ALIGNED_DIFF`** (conflict); if $|w| < |r|$, transition to $r[|w|:]$; if $|w| > |r|$, transition to $w[|r|:]$.

**Theorem D1.1 (`proved`).**
1. *Exact Zero-Error Unique Decodability:* For every $n \ge 1$, distinct concatenations in $\mathcal{D}^* \cap \mathbb{Z}_7^n$ are pairwise separated in $C_7^{\boxtimes n}$ **if and only if** `ALIGNED_DIFF` is unreachable from $\mathcal{I}_0$ in $\mathcal{F}_{C_7}(\mathcal{D})$.
2. *Finite-Delay Circular Rate Transfer:* If `ALIGNED_DIFF` is unreachable **and** the reachable subgraph from $\mathcal{I}_0$ is a **DAG** (longest path length $k_{\max} < \infty$), then every pair of distinct messages separates within bounded pitch delay, yielding the exact asymptotic lower bound $\Theta(C_7) \ge \rho(\mathcal{D})$, where $\rho(\mathcal{D})$ is the unique positive Kraft–Perron root of $\sum_{w \in \mathcal{D}} \rho^{-|w|} = 1$.

*Broken Assumption vs. Move 153:* Escapes Move 153 `Probe IIb` / `IIc`'s **delay-0 (prefix-free)** assumption by permitting initial prefix collisions resolved within finite overhang delay $k_{\max} \ge 1$ (still bounded below $\vartheta_7$ for fixed finite $\mathcal{D}$ by `seat_psiC Thm C`).

### 1.3 Prototype 1A Kill-Test (`scripts/dna_proto1_splicing_circular_debruijn.py`, `computer-assisted (exact)`)
Receipt: [`data/dna_proto1_splicing_circular_debruijn.json`](../data/dna_proto1_splicing_circular_debruijn.json) (`part1a_circular_codes`).
- **Calibration (`C_5`):** Optimal 5-code `{(t, 2t mod 5)}` passes `confusably_ud = True`, `rate = 2.236068 == sqrt(5)`; conflicting `{0, 2, (0,2)}` is caught immediately (`aligned_diff_reachable`).
- **Exact $\{1, 2\}$ Exhaustive Optimization on $C_7$:** For all four canonical length-1 independent sets $S_1 \in \{\{0\}, \{0,2\}, \{0,3\}, \{0,2,4\}\}$ and **all** invariant safe overhang subsets $R \subseteq \mathbb{Z}_7 \setminus N[S_1]$ (exact MILP over all 49 length-2 words):

| Length-1 Core $S_1$ | Delay-0 (`prefix-free`) $|W_2|$ & Rate | Delay $\ge 1$ (`Confusable UD` OPT over all $R$) | Optimal Overhang Set $R$ | Circular DAG? | Comparison vs $\alpha(C_7^2)^{1/2} = 3.162278$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `S1 = {0}` | `6` / `3.000000` | `6` / **`3.000000`** | `[]` | `True` (`delay=0`) | `-0.162278` (zero delay gain) |
| `S1 = {0, 2}` | `3` / `3.000000` | `3` / **`3.000000`** | `[]` | `True` (`delay=0`) | `-0.162278` (zero delay gain) |
| `S1 = {0, 3}` | `3` / `3.000000` | `3` / **`3.000000`** | `[]` | `True` (`delay=0`) | `-0.162278` (zero delay gain) |
| `S1 = {0, 2, 4}` | `0` / `3.000000` | `0` / **`3.000000`** | `[]` | `True` (`delay=0`) | `-0.162278` (zero delay gain) |

- **2D Splice-Acceptor Check on $I_{10}$ ($C_7^{\boxtimes 2}$):** Across all `2 × 7 × 127 = 1,778` `(axis, y, S)` 1-pitch frameshift triples on $I_{10}$, optimal rate stays strictly locked at **`3.162278 == \sqrt{10}`** (`0` gain).
- **Verdict for Domain 1:** Short variable-length circular codes at $L \le 2$ gain **nothing** from delayed overhangs over $C_7$ because a single length-1 letter blocks `3/7` of $\mathbb{Z}_7$ and any invariant overhang set $R$ enforces $a \in N[R] \implies b \in R$, choking length-2 capacity back down to `3.000000`.

---

## 2. Domain 2 — Exon–Intron Splicing, Reading-Frame Phase Tracking (`phase 0/1/2`) & Alternative / Recursive Splicing

### 2.1 Exact Mathematical Translation & Prior-Art Lineage
- **Prior-Art Check:** `exon` and `intron` have **`0` hits** in `archive_search.py`; `splicing` appears only once (Move 118 `ACT16` 2D staggered catalyst splicing, capped at `364/357`). Ocean itself (`U_{1352}`, `Thm 5.1 <= 3.262327`) operates purely as **phase-0 symmetric splicing** (every block aligned to $0 \pmod 5$).
- **Biological Mechanism $\to$ Splice-Acceptor Phase Automaton:** Human genes track reading-frame phases `(p_in, p_out) ∈ {0, 1, 2}²` across exons and constrain exon–intron boundaries with short conserved splice donor/acceptor consensus motifs (`GT...AG`). Translating to $C_7^{\boxtimes n}$ on a length-5 exon library $X_0 = I_{367}$:
  - Instead of Move 153 `Probe IIb`'s **zero-delay** 1-star line `(y, *)` (which must separate from ALL of $X_0$ on 4 coordinates, touching $\ge 6$ words and suffering Hall surplus `-2.50` even at $t = 3.5$), a **length-4 phase-shifting splice exon** $y \in \mathbb{Z}_7^4$ transitions into an **acceptor motif state** $S \subseteq \mathbb{Z}_7$ whose outgoing length-5 exons satisfy $w[0] \in S$.
  - Any $x \in X_0$ that collides with $y$ on pitches $0..3$ **automatically separates at pitch $4$** whenever $d_{C_7}(x[4], S) \ge 2$! Thus only the **reduced deletion set**
    $$D(y, S) := \big\{x \in X_0 : x[0..3] \sim y \;\text{ and }\; x[4] \in N_{C_7}[S]\big\}$$
    must be deleted from $X_0$. Letting $c_S := |\{x' \in X_0 \setminus D : x'[0] \in S\}|$, adding an independent cluster $Y \subset C_7^{\boxtimes 4}$ of length-4 splice exons yields the exact 2-state characteristic equation
    $$1 = (367 - |D(Y, S)|)\, r^{-5} + |Y|\, c_S\, r^{-9} \quad\Longleftrightarrow\quad r > r_0 \iff |Y|\,\frac{c_S}{r_0^4} - |D(Y, S)| > 0.$$

**Lemma D2.1 (Zero-Deletion 1-Pitch Splicing Impossibility on Maximal IS — `proved`).**
*If $X_0 \subset C_7^{\boxtimes 5}$ is any maximal independent set (such as $I_{367}$), then for every $y \in \mathbb{Z}_7^4$ and every nonempty acceptor motif $S \subseteq \mathbb{Z}_7$, $|D(y, S)| \ge 1$.*
*Proof:* If $D(y, S) = \emptyset$ for some $a \in S$, then every $x \in X_0$ confusable with $y$ on pitches $0..3$ satisfies $d_{C_7}(x[4], a) \ge 2$, meaning $(y, a) \in \mathbb{Z}_7^5$ is separated from every $x \in X_0$ — contradicting maximality of $X_0$. $\square$

### 2.2 Prototype 1B Exact Full-$\mathbb{Z}_7^4$ MILP Audit on `I_367` (`scripts/dna_proto1_splicing_circular_debruijn.py`)
Receipt: [`data/dna_proto1_splicing_circular_debruijn.json`](../data/dna_proto1_splicing_circular_debruijn.json) (`part1b_splicing_i367`, `computer-assisted (exact)`).
1. **Exhaustive Single-Exon Scan (`12,005` 1-star lines $\times$ `127` acceptor motifs $= 1{,}524{,}635$ configs):**
   - Confirm Move 153 `Probe IIb`: global minimum 1-star degree across all `12,005` lines is `6` (`|S|=7` delay-0 single-word surplus `-2.7421` at $r_0 = 367^{1/5} = 3.257866$).
   - **Splice-acceptor motif conditioning (`delay = 1`) slashes the single-word deficit `54×`:** at **`|S| = 2`** (`S = {2, 3}`, `ax = 3`, `y = [6, 6, 1, 0]`), `min_del` drops `6×` from `6` to **`1`** (out of `8` total hits), with `cS = 107` (`107 / 367^{4/5} = 0.9498`), giving single-word surplus **`-0.0502`** (exact 2-state rate `3.257777` vs `3.257866`)!
2. **Exact Full-$\mathbb{Z}_7^4$ Box-Disjoint Cluster MILP (All `2,401` Prefixes Simultaneously!):**
   Encoding $C_7^{\boxtimes 4}$ independence losslessly via exact $\mathbb{Z}_7^4$ box-disjointness (`2,401` constraints instead of `96,040` edges!) and solving both the LP relaxation and exact `mip_rel_gap = 0` HiGHS MILP:

| Acceptor Motif Config `(ax, S)` | $|N[S]|$ | $c_S$ | Weight $w_y = c_S / 367^{4/5}$ | **LP Relaxation Surplus** (`@367` / `@\vartheta_7`) | **Exact MILP Surplus (`@367`)** | Exact Optimal? (`mip_rel_gap=0`) |
| :--- | :---: | ---: | :---: | :---: | :---: | :---: |
| `ax0_arc1_{0}` | `3` | `54` | `0.4794` | `+62.1838` / `+57.1359` | **`0.0000`** (`|Y|=0`) | **`True` (EXACT)** |
| `ax0_arc2_{0,1}` | `4` | `106` | `0.9410` | `+128.0784` / `+118.1696` | **`0.0000`** (`|Y|=0`) | **`True` (EXACT)** |
| `ax0_arc3_{0,1,2}` | `5` | `161` | `1.4292` | `+198.0318` / `+182.9816` | **`0.0000`** (`|Y|=0`) | **`True` (EXACT)** |
| `ax0_arc4_{0,1,2,3}` | `6` | `213` | `1.8908` | `+264.0514` / `+244.1403` | **`0.0000`** (`|Y|=0`) | **`True` (EXACT)** |
| `ax0_arc5_{0,1,2,3,4}` | `7` | `265` | `2.3524` | `+330.0710` / `+305.2989` | `0.0000` (`|Y|=0`) | `False` (20s cap) |
| **`best_sz1_ax0_S[3]`** | `3` | `56` | `0.4971` | `+64.6605` / `+59.4257` | **`0.0000`** (`|Y|=0`) | **`True` (EXACT)** |
| **`best_sz2_ax3_S[2,3]`** | `4` | **`107`** | **`0.9498`** | **`+129.5355`** / `+119.5332` | **`0.0000`** (`|Y|=0`) | **`True` (EXACT)** |
| **`best_sz3_ax0_S[3,4,5]`** | `5` | `163` | `1.4470` | `+200.8210` / `+185.5839` | **`0.0000`** (`|Y|=0`) | **`True` (EXACT)** |
| **`best_sz4_ax0_S[3,4,5,6]`** | `6` | `214` | `1.8997` | `+265.3835` / `+245.3789` | **`0.0000`** (`|Y|=0`) | **`True` (EXACT)** |

- **Sharp Structural Diagnosis & Escape:** This proves a dramatic LP-to-MIP integrality collapse extending Move 153 `Probe IIb` from delay 0 to delay 1: even though `|S|=2` comes within `0.0502` of positivity for a single exon and fractional LPs claim `+129.5` surplus, **no nonempty box-disjoint cluster $Y \subseteq \mathbb{Z}_7^4$ yields positive surplus on single-frame $I_{367}$**. The quantitative bottleneck is razor-thin: `max c_S = 107 < 112.65 = 367^{4/5}` (`5.3%` short of `w_y > 1`, where a single `min_del = 1` exon would immediately break the barrier!).
- **Recursive Splicing Note (Human Long Genes, Sibley et al. *Nature* 2015):** Human mega-introns use **recursive splicing** (removing a sub-intron while regenerating a new 5' donor `RS-site` at the junction), mathematically a growing-depth context-free substitution grammar. Ocean (`depth = 1250`) is already a phase-0 recursive tree grammar capped by `Thm 5.1` at `3.262327`. Only **phase-shifting recursive splicing** (regenerating junctions shifted modulo 5 across `S_2` or `S_5`!) escapes *both* `Thm 5.1` (aligned $U_{1352}$) and `seat_psiC Thm C` (fixed finite-state complexity).

---

## 3. Domain 3 — B-DNA `10.5 bp/turn` (`10.5 = 3 × 3.5`) Helical Geometry & 3D Chromatin Packing

### 3.1 Honest Separation of Numerology vs. Exact Mathematics
- **Prior-Art Check:** `supercoiling`, `writhe`, `nucleosome`, `chromatin`, and `helix` have **`0` hits** in `archive_search.py`. However, their exact mathematical translations land squarely on **four proved repo obstructions**: `B188` (Universal Snapping), `B186` (Bianchi vortices), Move 151 `Thm H6.2` (`\Theta_{\mathrm{lift}}(C_7) \equiv \Theta(C_7)` via `T_MDS`), and Move 153 `Lemma 4.1` (killing all local curved-space / disclination defect taxes).
- **1. The `10.5 = 3 × 3.5` Coincidence (Trivial Homothety + Universal Snapping — `proved` + `computer-assisted (exact)`):**
  - B-DNA's `10.5 bp/turn = 3 × 3.5` (and nucleosome `147 bp = 14 × 10.5 = 3 × 7^2`) echoes $(\mathbb{R}/3.5\mathbb{Z})^n$ on the surface, but packing $[0, 3)^n$ cubes in $(\mathbb{R}/10.5\mathbb{Z})^n$ is homothetically identical to $[0, 1)^n$ in $(\mathbb{R}/3.5\mathbb{Z})^n$ (whereas unit cubes in $(\mathbb{R}/10.5\mathbb{Z})^n$ govern $C_{21}$, not $C_7$).
  - More fundamentally, continuous fractional phase beating in $(\mathbb{R}/3.5\mathbb{Z})^n$ **cannot** beat discrete $\alpha(C_7^{\boxtimes n})$ at any finite $n$: if $a, b \in [0, 7)$ have cyclic distance $\ge 2$, then $b - a \ge 2$ and $a + 7 - b \ge 2$ force $\lfloor b \rfloor - \lfloor a \rfloor > 1 \implies \ge 2$ and $\lfloor a \rfloor + 7 - \lfloor b \rfloor > 1 \implies \ge 2$, so $x \mapsto \lfloor 2x \rfloor \bmod 7$ is a **lossless graph homomorphism** from continuous packing in $(\mathbb{R}/3.5\mathbb{Z})^n$ to $C_7^{\boxtimes n}$ (`B188` Universal Snapping: $M_{\max}((\mathbb{R}/3.5\mathbb{Z})^n) \equiv \alpha(C_7^{\boxtimes n})$ for all $n \ge 1$). Verified in **Prototype 3B** ([`scripts/dna_proto3_proofreading_calib.py`](../scripts/dna_proto3_proofreading_calib.py), [`data/dna_proto3_proofreading_and_snapping.json`](../data/dna_proto3_proofreading_and_snapping.json)): **`22,065` separated random + half-integer-boundary pairs tested, `0` violations**.
- **2. White–Fuller–Călugăreanu Supercoiling ($Lk = Tw + Wr$) & CTCF Loop Extrusion:**
  - **Upper Bound Route — PROVED DEAD (`proved`):** Attempting to penalize local twist strain $\Delta Tw$ (half-integer frustration in $(\mathbb{R}/3.5\mathbb{Z})^n$) or global 3D writhe/vortex density $Wr$ via any nonnegative functional $\Psi$ on finite axis-boxes is **unconditionally killed** by Move 151 `Thm H6.2` and Move 153 `Lemma 4.1`: applying the sparse sub-torus dilution `T_MDS(I_n^*, L)` yields $\Psi \equiv 0$ (zero local twist collision, zero Bianchi vortices `w \equiv 0`, globally flat liftable!) while preserving full asymptotic rate $\to \Theta(C_7)$.
  - **Primal Route (Genuine Non-Mirage Residue):** Just as nucleosome DNA overcomes constant-twist frustration (`10.5` vs `10.2 bp/turn`) via localized AA/TT roll-kinks trading twist for global writhe, optimal discrete $C_7^{\boxtimes n}$ packings overcome the constant-twist linear-lattice ceiling ($\Theta_{\mathrm{lin}} \approx 3.21$) via **nonlinear phase-modulated / divergence-free shears** (`Asset #9`: 4D Euler shear `105 -> 108`, Move 150 coprime 2D Beatty `7x192 -> 1,103`, untouched all-$n$ permutohedron $A_{n-1}^*$). This is a geometric intuition for `Asset #9`, not a standalone new upper or lower proof engine.

---

## 4. Domain 4 — Human Genome Project (HGP) Sequence Assembly & DNA Storage Mathematics

### 4.1 Prior-Art Lineage & Non-Viable HGP Sub-Mechanisms (Screened Honestly)
- **Prior-Art Check:** `Eulerian`, `mate-pair`, `nanopore`, and `Burrows` have **`0` hits** in `archive_search.py`; `de Bruijn` hit only the Fisher-information identity (`M113.T2.4`). **Crucial diagnostic discovery:** Move 100's [`OCEAN_PHASES.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OCEAN_PHASES.md) and `data/ocean_flow.txt` *already implicitly used* a **de Bruijn circulation on $B(\mathbb{Z}_7, 4)$** (`balance[i % 2401] += v; balance[i // 7] -= v`) to prove the `380.549^{1/5}` sliding-bar upper bound!
- **Screened & Eliminated Sub-Mechanisms (Zero Fluff):**
  - **Burrows–Wheeler Transform (BWT) / FM-Index:** Bijection on cyclic-shift (Lyndon) orbits for lossless string indexing; does not alter $C_7^{\boxtimes n}$ confusability (cyclic-orbit reduction is already standard in `ocean_phases.py`).
  - **DNA Fountain (Erlich–Zielinski 2017 LT Codes) & Reed–Solomon Codes:** LT codes solve *random erasure* channels, not zero-error confusable channels; linear MDS/RS codes over $\mathbb{F}_7$ avoiding $\{0, \pm 1\}^n \setminus \{0\}$ reduce directly to the plus-minus weighted Davenport problem `Conj L` (`Asset #10`, capped at $\Theta_{\mathrm{lin}} \approx 3.21 < \text{Ocean}$).
  - **Unrestricted Full-Alphabet De Bruijn Flow Dual:** On all of $\mathbb{Z}_7^k$, shift-invariance forces vertex potential $\phi \equiv \text{const}$ by symmetry averaging, collapsing the box-covering circulation back to `B1` (`(7/2)^k = 3.5^k`).

### 4.2 Theorem D4.1 — Exact Ceiling on Raw Pevzner De Bruijn Subgraphs & The HGP Mate-Pair Escape (`proved`)
In nanopore $k$-mer confusion graphs and constrained DNA storage coding, a code is generated as walks on a subgraph $E \subseteq B(\mathbb{Z}_7, m)$ (vertices $\mathbb{Z}_7^m$, edges $\mathbb{Z}_7^{m+1}$). Compare this against Move 100 [`FLOW_PRICE.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FLOW_PRICE.md), which proves $\Theta(G) = \sup_H \max_{M \in \mathrm{conv}\mathcal{M}_H} \rho(M)$ over legal transition tables $E$ independent in $H \boxtimes G \boxtimes \overline{H}$.

**Theorem D4.1 (Raw De Bruijn Subgraph Ceiling $\le 3$ — `proved`).**
*For every memory $m \ge 1$, let $E \subseteq B(\mathbb{Z}_7, m)$ be any de Bruijn subgraph forming a 1-step legal transition table under the canonical confusability state graph $H_{\mathrm{state}} = C_7^{\boxtimes m}$ (i.e., $E$ is independent in $C_7^{\boxtimes m} \boxtimes C_7 \boxtimes \overline{C_7^{\boxtimes m}}$). Then every vertex $w \in \mathbb{Z}_7^m$ has $\deg_{\mathrm{in}}(w) \le \alpha(C_7) = 3$, and hence the asymptotic code rate satisfies $\rho(A_E) \le 3$ for all $m \ge 1$.*

*Proof:* Fix any destination state $w = (w_1, \dots, w_m) \in \mathbb{Z}_7^m$. Any two distinct incoming edges into $w$ have the form $(a, w_1, \dots, w_{m-1}) \xrightarrow{w_m} w$ and $(b, w_1, \dots, w_{m-1}) \xrightarrow{w_m} w$ ($a \neq b \in \mathbb{Z}_7$). Both emit the identical letter $w_m$ and land in the identical state $w$. If $d_{C_7}(a, b) = 1$, their source states are adjacent in $C_7^{\boxtimes m}$, violating independence in $C_7^{\boxtimes m} \boxtimes C_7 \boxtimes \overline{C_7^{\boxtimes m}}$. Thus $\{a \in \mathbb{Z}_7 : (a, w_1, \dots, w_m) \in E\}$ must be an independent set in $C_7$, forcing $\deg_{\mathrm{in}}(w) \le \alpha(C_7) = 3$ for every $w$, so $\rho(A_E) \le \max_w \deg_{\mathrm{in}}(w) \le 3$. $\square$

- **Exact HGP Escape — Medvedev–Pevzner Paired-End / Mate-Pair De Bruijn Graphs:** In HGP genome assembly, raw de Bruijn graphs stall at repeats until **paired-end / mate-pair reads** `(k-mer_t, k-mer_{t+D})` link flanking contexts across the repeat. In `FLOW_PRICE.md`, breaking $\rho \le 3$ requires the exact mathematical analog: **deleting unreachable confusable edges from $H_{\mathrm{state}} \subsetneq C_7^{\boxtimes m}$** because earlier mate-pair context at lag $D > m$ already guaranteed separation!

### 4.3 Prototype 1C — Exact De Bruijn Vertex-Potential Duality & 3-Alphabet Census (`X_0`, `U_1352`, `S_2`)
Taking the **exact LP dual** of Move 100's de Bruijn circulation cover on $B(\mathbb{Z}_7, 4)$ (`16,807` edges $e$, `2,401` 4-mer vertices $y \in \mathbb{Z}_7^4$) yields the **De Bruijn Potential-Shifted Packing Dual (`proved`):**
$$\min_{\substack{w \ge 0,\; w(Q(x)) \ge 1\;\forall x \in W \\ \text{in-flow}(y) = \text{out-flow}(y)}} \sum_{e \in \mathbb{Z}_7^5} w_e \;=\; \max_{\substack{\alpha \ge 0,\; \phi \in \mathbb{R}^{\mathbb{Z}_7^4} \\ \sum_{x:\, e \in Q(x)} \alpha_x \;\le\; 1 + \phi(\mathrm{suf}_4(e)) - \phi(\mathrm{pre}_4(e))}} \sum_{x \in W} \alpha_x.$$
Unlike aligned box packing ($\text{load}(e) \le 1$), the de Bruijn vertex potential $\phi: \mathbb{Z}_7^4 \to \mathbb{R}$ permits **overloaded 5-mer cells (`load(e) > 1`)** whose excess is repaid along closed cycles of $B(\mathbb{Z}_7, 4)$ (where $\sum_{e \in C} (\phi(\mathrm{suf}) - \phi(\mathrm{pre})) = 0$). Solving this exact LP with HiGHS ([`scripts/dna_proto1_splicing_circular_debruijn.py`](../scripts/dna_proto1_splicing_circular_debruijn.py), [`data/dna_proto1_splicing_circular_debruijn.json`](../data/dna_proto1_splicing_circular_debruijn.json), `computer-assisted (exact)` primal-dual matched to `< 1e-8`, Kirchhoff `bal_err <= 6.5e-12`, `dual_max_viol <= 1.2e-11`):

| Alphabet $W \subset \mathbb{Z}_7^5$ | $|W|$ | Aligned Cover $\rho^*(W)$ | **De Bruijn Flow `[Dual LB, Primal UB]`** | Rate $\rho_{\text{flow}}^{1/5}$ | Jump $\Delta$ | Overloaded Cells (`>1`) | `max(load)` | Excess `>1` | Potential Span $\Delta\phi^*$ | Active Flow Edges / Active $\alpha$ |
| :--- | ---: | ---: | :---: | :---: | :---: | ---: | :---: | ---: | :---: | :---: |
| **`X_0` (`I_367`)** | `367` | `367.000000` | **`[367.000000, 367.000000]`** | `3.257866` | **`+0.000000`** | **`0`** (`0.0%`) | `1.0000` | `0.00` | **`0.0000`** | `1,676` / `367` |
| **`U_{1352}` (Ocean)** | `1,352` | `372.000000` | **`[380.548099, 380.548099]`** | `3.281572` | **`+8.548099`** | **`2,853`** (`17.0%`) | `1.6385` | `327.02` | **`1.1156`** | `3,224` / `1,344` |
| **`S_2 = U \cup \sigma(U)`** | `2,566` | `396.015977` | **`[420.035486, 420.035486]`** | **`3.347011 > \vartheta_7`** | **`+24.019509`** | **`3,716`** (`22.1%`) | `1.9238` | `550.97` | **`1.1613`** | `4,593` / `2,370` |

- **Two Sharp Consequences for Move 154 Door 1B:**
  1. **Exact Explanation of Move 153 `7-bar` Collapse (`X_0` Zero-Jump Theorem):** A single independent set `X_0` (`I_367`) admits an exact `1,676`-edge Eulerian circulation supported strictly inside its `367` disjoint boxes (`\rho_{\text{flow}}(X_0) = 367.000000`, `0` overloaded cells, `\phi^* \equiv 0`). Consequently, **sliding `X_0` alone across ANY bar length $k \to \infty$ has ZERO de Bruijn headroom** — directly explaining why Move 153 Track 5 §3.4's `7-bar (k=3)` MILP on `X_0` collapsed to `367`!
  2. **Massive `S_2` De Bruijn Super-$\vartheta$ Cover Surge (`420.035 = 3.3470^5`):** Combining two cyclic shifts (`S_2 = U_{1352} \cup \sigma(U_{1352})`) with de Bruijn sliding-window flow conservation pushes the box-cover ceiling past $\vartheta_7^5 = 401.944$ to **`420.035486`** (`+24.02` over aligned `S_2`), fueled by `3,716` overloaded 5-mer cells (`max_load = 1.9238`) balanced by a nontrivial 4-mer vertex potential ($\Delta\phi^* = 1.1613$). **Actionable Design Rule:** Any multi-bar / paired-end de Bruijn code seeking to harvest this jump **must** mix overlapping frames of $U_{1352}$ (or $S_2$) across consecutive overlapping 5-windows, using the 4-mer boundary potential $\phi^*(y)$ as a phase-debt ledger across $\ge 2$ bars!

---

## 5. Domain 5 — Watson–Crick Complementarity, Kinetic Proofreading, Diploid Masking & CRISPR

### 5.1 Door 1A (`H2` Dual-Face Breakout $\dim(W_H^{\mathrm{Aut}(H)}) > 0$) — Exact Polarity, Diploid & Watson–Crick Cross-Link Audit

Recall Move 153 Track 3's sharpened gate for `H2` (Fritz `BD-Fin` equality proof): Audit A's Reynolds-averaging theorem proved that $\dim(W_H^{\mathrm{Aut}(H)}) = 0$ unconditionally locks $J'(H)$ to exact Leibniz, killing every vertex-deleted core (`K_42, G_43, G_43B, G_43C, MELODY_48, Q_H, MELODY_49, G_43^2`). We tested three biological graph constructions inspired by Domain 5:

1. **Diploid Recessive-Allele Masking (`Prop D5.1`, `proved`):**
   *Proposition D5.1 (`proved`):* Adding a vertex $v^*$ to $G$ that carries zero weight on the entire optimal primal face ($x_{v^*} \equiv 0$ on $F_H$, e.g., a strictly dominated "recessive/pseudogene" vertex $N_H[v^*] \supsetneq N_H[u]$) trivially creates $\dim(W_H^{\mathrm{Aut}(H)}) \ge 1$ (since $\mathrm{TH}(\overline{H})$ is downward-closed, setting $w_{v^*} = 0$ stays in $W_H$). **However**, the new affine equation forces $z_{v^*} = 0$ identically under $\sigma_2$, leaving $J'(H) \equiv J'(G)$ unchanged! Furthermore, even on the active support $\mathrm{supp}(F_H)$, any rational ratio $w_u / w_v \in \mathbb{Q}$ is fixed by $\sigma_2$, keeping $J'(H) = J'_{\mathrm{prop}}(H)$. **Necessary Condition for `H2` Breakout (`proved`):** $W_H^{\mathrm{Aut}(H)}|_{\mathrm{supp}(F_H)}$ must contain a **non-Galois-proportional (irrational)** direction ($w_u / w_v \in \mathbb{Q}(u_1) \setminus \mathbb{Q}$).
   *Verified numerically* on `C_7 + recessive v*` (`N(v*) = {0,1,6,2}`): `vt = 3.3176672094`, `x[7] = 3.77e-9`, `supp = 7/8`, **`lin_W = (all: 1, supp: 0)`** ([`data/dna_proto2b_h2_sparse_crosslink_and_polarity.json`](../data/dna_proto2b_h2_sparse_crosslink_and_polarity.json)).

2. **Watson–Crick Cross-Linking (Edge-Added Supergraphs $H = G + E_+ \le_{\mathrm{co}} C_7^{\boxtimes 2}$) & Complement Polarity (`Prototypes 2 & 2B`):**
   Unlike Move 152–153's vertex-deleted subgraphs, **adding edges** $E_+ \subset E(\overline{G})$ preserves $H \le_{\mathrm{co}} G$ via the identity map while **removing** dual zero-constraints $W_e = 0$ from $\mathrm{TH}(\overline{H})$, directly trying to open $W_H$. Using exact complementary-slackness facial reduction ($M^* \tilde N = 0 \implies \tilde N = U Z U^\top$, $U = \mathrm{basis}(\ker M^*)$, $Z \in \mathbb{S}_+^k$, zero Slater degeneracy) plus Candès–Wakin–Boyd **iterative reweighted $\ell_1$ (IRL1) sparsity pursuit** on $F_G$ ([`scripts/dna_proto2_watson_crick_h2_dual_face.py`](../scripts/dna_proto2_watson_crick_h2_dual_face.py), [`scripts/dna_proto2b_h2_lowrank_and_complement.py`](../scripts/dna_proto2b_h2_lowrank_and_complement.py), receipts [`data/dna_proto2_h2_watson_crick.json`](../data/dna_proto2_h2_watson_crick.json), [`data/dna_proto2b_h2_sparse_crosslink_and_polarity.json`](../data/dna_proto2b_h2_sparse_crosslink_and_polarity.json), `numerical` `CLARABEL`):

| Tested $\vartheta$-Tight / Polarity Graph $H$ | $|V|$ | Added Edges $|E_+|$ (Rem Non-Edges) | $\vartheta(H)$ (diff vs $\vartheta_7^2$) | Active `supp` | $\dim\ker(M^*)$ (`d_sym`) | `lin_dim_W` (`all / supp`) | **`psd_dim_W` (`all / supp`)** |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Baseline `C_7^2` & `G_43` | `49 / 43` | `0` (`980 / 750`) | `11.00691570` (`<1e-9`) | `49 / 43` | `25` (`325`) | `0 / 0` | **`0 / 0`** |
| Single cross-link `C_7^2 + e` (ALL 5 dist orbits) | `49` | `+1` (`979`) | **5/5 TIGHT** (`<1e-9`) | `49/49` | `25` (`325`) | `0 / 0` | **`0 / 0`** |
| Single cross-link `G_43 + e` (35 orbit reps) | `43` | `+1` (`749`) | **19/35 TIGHT** (`<1e-9`) | `43/43` | `25` (`325`) | `0 / 0` | **`0 / 0`** |
| Antiparallel matching `C_7^2 + 20 (u,-u)` | `49` | `+20` (`960`) | `11.00691160` (`-4.1e-6`, non-tight) | — | — | — | — |
| **IRL1 `C_7^2` + `114` cross-links (`seed 11`)** | `49` | **`+114`** (`866`) | **`11.0069157035` (`+4.4e-9`, TIGHT!)** | `49/49` | **`25`** (`325`) | **`0 / 0`** | **`0 / 0`** |
| **IRL1 `C_7^2` + `113` cross-links (`seed 99`)** | `49` | **`+113`** (`867`) | **`11.0069157054` (`+6.3e-9`, TIGHT!)** | `49/49` | **`25`** (`325`) | **`0 / 0`** | **`0 / 0`** |
| **IRL1 `G_43` + `50` cross-links** | `43` | **`+50`** (`700`) | **`11.0069156962` (`-2.8e-9`, TIGHT!)** | `43/43` | **`25`** (`325`) | **`0 / 0`** | **`0 / 0`** |
| **IRL1 `K_42` + `35` cross-links** | `42` | **`+35`** (`679`) | **`11.0069156989` (`-9.3e-11`, TIGHT!)** | `42/42` | **`25`** (`325`) | **`0 / 0`** | **`0 / 0`** |
| **Complement Polarity `G_43_bar` / `K_42_bar`** | `43 / 42` | comp (`142 / 147` non-e) | `4.131467 / 4.081440` (`< \bar\vartheta_7^2`) | `43 / 42` | `17 / 18` (`153/171`) | **`7 / 7` & `3 / 3`** | **`0 / 0`** |

- **Exact Dimensional Overdetermination Diagnosis for `@equality-architect`:** Across **every** $\vartheta$-tight subgraph and cross-linked supergraph of $C_7^{\boxtimes 2}$, $\dim\ker(M^*)$ stays rigidly pinned at **`25`** ($5^2$ from $K_1^{\otimes 2}$), leaving only $d_{\text{sym}} = \binom{26}{2} = \mathbf{325}$ symmetric variables in $Z \in \mathbb{S}_+^{25}$ against `700..980` non-edge equations — even after IRL1 saturates at `+114` simultaneous cross-link edges! Conversely, complements `G_43_bar` and `K_42_bar` break linear overdetermination (`lin_W_supp = 7, 3`), yet the PSD boundary $Z \succeq 0$ still pins `psd_W_supp = 0`. **Sharp H2 Consequence:** Breaking `dim(W_H^{Aut}) = 0` inside $C_7^{\boxtimes d}$ requires either (i) **dense / small-non-edge $\vartheta$-tight graphs** where `|non-edges(H)| < d_sym(ker M*)` (impossible via simple subgraphs/supergraphs of $C_7^{\boxtimes 2}$ at `ker_M = 25`), or (ii) **non-vertex-transitive $\vartheta$-tight quotients / blow-ups** with strictly higher `ker_M` (e.g., at $d \ge 3$ where $C_7^{\boxtimes 3}$ has $5^3 = 125$ vs $7^3 = 343$).

### 5.2 Door 3 — Hopfield–Ninio Kinetic Proofreading & CRISPR Calibration Kill-Test (`Prototype 3`)
Script: [`scripts/dna_proto3_proofreading_calib.py`](../scripts/dna_proto3_proofreading_calib.py) · Receipt: [`data/dna_proto3_proofreading_and_snapping.json`](../data/dna_proto3_proofreading_and_snapping.json).

1. **Proposition D5.2 (Exact $n = 2$ Collapse of Linear Non-Reversible Kinetic Proofreading — `proved`):**
   *Let $M(\gamma) := I + (u_1 + \gamma) S + (u_1 - \gamma) S^{-1}$ ($\gamma \in \mathbb{R}$) be any clockwise/counterclockwise driven non-reversible kinetic proofreading kernel on $C_7$ breaking detailed balance ($S$ = cyclic shift). For **every** $\gamma \neq 0$, its $k = \pm 3$ eigenvalue is purely imaginary:*
   $$\lambda_{\pm 3}(\gamma) = \big(1 + 2 u_1 \cos\tfrac{6\pi}{7}\big) \pm 2 i \gamma \sin\tfrac{6\pi}{7} = \pm 2 i \gamma \sin\tfrac{\pi}{7}, \qquad \Longrightarrow \qquad \lambda_{\pm 3}(\gamma)^2 = -4\gamma^2 \sin^2\tfrac{\pi}{7} < 0.$$
   *Thus $M(\gamma)^{\otimes n}$ breaks PSD/copositivity **immediately at $n = 2$** (a 1-line specialization of `ConicSubmultCollapse.lean`)! Likewise, Hermitian chiral flux $M_H(\theta) = I + u(\theta)(e^{i\theta}S + e^{-i\theta}S^{-1}) \succeq 0$ strictly worsens the Lovász bound for all $\theta \not\equiv 0 \pmod{2\pi/7}$ (`3.317667` at $0^\circ$ $\to$ `3.3323` at $1^\circ$ $\to$ `3.6823` at $\pi/7$).*
2. **Nonlinear 2-Stage Hopfield–Ninio Excision Proofreading on Calibration Quartet (`computer-assisted (exact)`):**
   Pairing Stage-1 Lovász binding ($\Phi_I = K^{\otimes d}\mathbf{1}_I$) with Stage-2 irreversible $3' \to 5'$ exonuclease excision ($E(f) = f \cdot \mathbf{1}_{A f = 0}$, escaping `HA-2` linearity and `G0` weighted-conflict blindness):

| Calibration Benchmark | $M$ ($\vartheta^d$) | Internal Edges | $u_1$-Weighted Conflict | Stage-2 Excision Reject % | Normalized Shadow Variance $V_{\text{norm}}$ |
| :--- | :---: | ---: | :---: | :---: | :---: |
| `C5_2_opt` & `C5_4_KF` (nonlinear keyed-flat) | `5 / 25` (`5 / 25`) | `0 / 0` | `0.0000` | **`0.00%`** | **`0.000000`** (EXACT PASS) |
| `G27_opt6` (Haemers positive control) | `6` (`9.00`) | `0` | `0.0000` | **`0.00%`** | `+0.200000` |
| `C7_1_I3` / `C7_2_I10` / `C7_5_I367` | `3 / 10 / 367` | `0 / 0 / 0` | `0.0000` | **`0.00%`** | `+0.0622` / `+0.0393` / `+0.0115` |
| **`G0_rand401_d5` (random ghost)** | `401` (`401.94`) | `1,166` | `0.9550` | **`100.00%` KILLED** | `+0.251578` |
| **`S401_like_d5` (noisy $I_{367}+34$)** | `401` (`401.94`) | `194` | `0.1617` | **`46.38%` KILLED** | `+0.031723` |

   *Honest Scope:* Stage-2 excision cleanly separates true $\{0,1\}$ codes from `G0`/`S_401` ghosts, while on true $0$-edge codes ($I_{367}$), the 1-stage shadow variance $V_{\text{norm}}$ reduces to existing $V_n$ / $H_2^{\mathrm{fiber}}$ (`M142`, `M115`). Genuine multi-stage Hopfield–Ninio amplification on true $0$-edge codes maps mathematically onto **parallel $k$-clone noisy observation amplification** — which is precisely Door 3's **`D3-M3` ($k$-Clone Broadcast Inflation)**!
3. **CRISPR Spacer Exclusion & Combinatorial Histone Codes:** CRISPR forbidden-subword exclusion defines local cylinder cuts (a subshift of finite type), already proved translation-vulnerable in Move 100 `OCEAN_PHASES.md` (`ocean_major.txt`: uniform random coordinate shifts defeat any fixed-window forbidden-spacer test). Combinatorial histone codes map to product-state labels with no new non-conic / non-rank inequality beyond `B16`/`B38`/`B39`.

---

## 6. Explicit Cross-Pollination Hooks for Doors 1–4

1. **To Door 1B (`@equality-architect`, `@ml-architect`, multi-shift `> 3.262327`):**
   - **Hook 1B-1 (Exploit the `S_2` De Bruijn Potential Surge `420.035 = 3.3470^5`!):** Prototype 1C proved that `X_0` alone has **zero** de Bruijn flow jump (`367.000000`), while `U_{1352}` jumps `+8.55` to `380.548` and **`S_2 = U_{1352} \cup \sigma(U_{1352})` surges `+24.02` to `420.035 > \vartheta_7^5`** via `3,716` overloaded 5-mers driven by a 4-mer potential $\phi^*(y)$ (`\Delta\phi^* = 1.1613`). Do **NOT** test sliding bars on single-IS `X_0`; instead, use the extracted dual potential $\phi^*(y)$ on $B(\mathbb{Z}_7, 4)$ (`data/dna_proto1_splicing_circular_debruijn.json`) to guide **paired-end / 2-bar coupled codes** over `U_{1352}` or `S_2` (deleting unreachable confusable pairs from $H_{\text{state}}$ to beat `Thm D4.1`'s $\deg_{\text{in}} \le 3$ ceiling!).
   - **Hook 1B-2 (Acceptor-Motif Splicing Threshold `cS > r^4` on Axis-Polarized Codes):** On `I_367`, `|S| = 2` acceptor-motif delayed separation (`delay = 1`) slashed `Probe IIb`'s `-2.74` deficit to `-0.0502` because `c_S = 107` fell just `5.3%` short of `367^{4/5} = 112.65`. On **axis-polarized** codes (such as `d6_M1120`, where axis 0 is strongly compressed!) or multi-frame states inside `S_2`, check whether an acceptor motif achieves `c_S > r^4` (making a single `min_del = 1` spliced exon strictly profitable immediately!).
2. **To Door 1A (`@equality-architect`, `H2` $\dim(W_H^{\mathrm{Aut}(H)}) > 0$):**
   - **Hook 1A-1 (Skip Vertex-Deleted & Cross-Linked Supergraphs of $C_7^{\boxtimes 2}$):** Prototypes 2 & 2B show that even `+114` simultaneous $\vartheta$-tight cross-link edges on $C_7^{\boxtimes 2}$ (`+50` on $G_{43}$, `+35` on $K_{42}$) remain locked at `ker_M = 25` (`d_sym = 325 << 700..866` non-edges) with `lin_W = psd_W = 0`, and diploid recessive vertices (`Prop D5.1`) give only trivial zero-support `dim W` with zero $J'$ lift. Target **small-non-edge / high-`ker_M` $\vartheta$-tight quotients or $d \ge 3$ blow-ups** where `|non-edges(H)| < d_sym(ker M*)` AND check explicitly for an **irrational** ratio in $W_H^{\mathrm{Aut}}|_{\mathrm{supp}(F_H)}$.
3. **To Door 2 (`@door2-inventor`, `@algebraic-topological`):**
   - **Hook 2-1:** None of the five genomic mechanisms yields an all-$n$ char-$\neq 2$ non-border minrank rigidity lower bound on $\overline{C_7}^{*n}$ (the genetic code & DNA storage MDS/RS structures are field-blind or reduce to `B16`/`Conj L`). Keep Door 2 focused on non-biological algebraic/tensor-rank engines (`D2-M1'`/`D2-M2'`/`D2-M3'`).
4. **To Door 3 (`@door3-inventor`, `@statphys-quantum-info`, `@additive-harmonic`):**
   - **Hook 3-1 (Hopfield–Ninio Proofreading $\leftrightarrow$ `D3-M3` $k$-Clone Broadcast):** `Prop D5.2` closes all linear non-reversible driven kernels $M(\gamma)$ at $n = 2$, while Prototype 3A confirms that true multi-stage nonlinear kinetic proofreading (binding + irreversible $0$-edge excision) maps directly onto **`D3-M3` ($k$-clone noisy broadcast inflation $Y_1, \dots, Y_k = X + Z_j$)** — where $k$-stage parallel discrimination amplifies the single-step $\pm 3$-exclusion cavity margin without needing any linear cone!

---

## 7. Artifact Manifest & Compute Hygiene Verification

- **Exclusive Scripts (all verified clean under `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error -m py_compile`):**
  - [`scripts/dna_proto1_splicing_circular_debruijn.py`](../scripts/dna_proto1_splicing_circular_debruijn.py)
  - [`scripts/dna_proto2_watson_crick_h2_dual_face.py`](../scripts/dna_proto2_watson_crick_h2_dual_face.py)
  - [`scripts/dna_proto2b_h2_lowrank_and_complement.py`](../scripts/dna_proto2b_h2_lowrank_and_complement.py)
  - [`scripts/dna_proto3_proofreading_calib.py`](../scripts/dna_proto3_proofreading_calib.py)
- **Exclusive Archived JSON Receipts (`data/dna_*.json`, `50 KB` total):**
  - [`data/dna_proto1_splicing_circular_debruijn.json`](../data/dna_proto1_splicing_circular_debruijn.json) (`19 KB`)
  - [`data/dna_proto2_h2_watson_crick.json`](../data/dna_proto2_h2_watson_crick.json) (`21 KB`)
  - [`data/dna_proto2b_h2_sparse_crosslink_and_polarity.json`](../data/dna_proto2b_h2_sparse_crosslink_and_polarity.json) (`4.3 KB`)
  - [`data/dna_proto3_proofreading_and_snapping.json`](../data/dna_proto3_proofreading_and_snapping.json) (`5.4 KB`)
- **Compute & Scratch Hygiene:** 100% single-threaded local runs (`N <= 49` dense SDPs, sparse HiGHS LP/MILP); zero compiled binaries; zero modifications outside exclusive files; `wick:/home/callard/shannon/scratch/move154_dna/` verified completely empty (`0` files, `0` processes).
