# Asymptotic constructor — Round 1

**Lens.** Lower bounds from genuinely asymptotic (all-n, non-fixed-block) constructions: concatenation, method of types, self-similar packings.

Scripts are in `blackboard/asymptotic_constructor/` (`ac1`–`ac9`, with outputs `ac5_out.txt`, `ac7_out.txt`, `ac8_out.txt`, `ac9_out.txt`). All runs were CPU-only, with `-B -W error`. The scratch directory was left empty.

**Correction to the brief.** $x_0^5$ with $x_0 = 3.2588407547461085$ is **367.549380**, not 367.5485. The integer thresholds are unchanged.

---

## 0. Bottom line

1. **[PROVED] Concatenation = port-channel capacity.** Any outer code over any fixed inner vertex set $S \subset \mathbb{Z}_7^m$ has rate at most $\Theta(C_7^m[S])^{1/m}$, and the supremum is attained. This holds for Forney, RS/AG, linear or nonlinear outer codes, and for any outer distance.
   - The outer code is exactly a zero-error code for the channel $G_S$. Hamming distance is irrelevant.
   - So goal 2 becomes: **is $\Theta(\text{port graph}) > \text{threshold}$?**
2. **[PROVED] Types identity.** $\Theta(G_{710}) = 32 + \Theta(G_{678})$.
   - So the question is $\Theta(G_{678}) > 335.549380$. Equivalently, $\alpha(G_{678}^{\boxtimes 2}) \ge 112{,}594$ suffices.
   - That is the same as needing only $G_{710}^2 \ge 135{,}058$, not 135,093.
3. **[PROVED + vertex-level verified] Integer-gap obstruction to Track H.**
   - $\alpha(G_{678}^{\boxtimes 2}) \ge 112{,}289$ (`ac6`, cell check in $C_7^{10}$), so $\Theta(G_{710}) \ge 367.0955$.
   - Hence **every integer-valued bound** — $\mathrm{minrk}_{\mathbb F}$ over any field, clique cover — gives at least **368** on $G_{710}$ and at least **336** on $G_{678}$. Both exceed the thresholds.
   - Haemers on these graphs therefore can never seal them. Track H must use one of:
     - fractional Haemers / $\mathrm{minrk}^*$;
     - $\mathrm{minrk}(G_{678}^{\boxtimes 2}) \le 112{,}593$ (the window is $[112{,}289,\ 112{,}593]$);
     - the stricter $\mathrm{minrk}(G_{710}^{\boxtimes 2}) \le 135{,}092$, which already forces $\mathrm{minrk}(G_{678}^{\boxtimes 2}) \le 112{,}564$.
4. **[NUMERIC] The baseR5 / H₆ port channel is a 6-vertex weighted graph $R$.** $R$ is a pentagon plus a heavy pendant, with $\vartheta_w(R) = 335.817754$.
   - New letter-level verified codes give $\Theta(C_7)^5 \ge 32 + 335.287139 = 367.287139$ at $m = 5$. That is a rate of **3.2583756**, the best value for the baseR5-letter family; the previous best was stage36 at 3.2582525. It is still below C23.
5. **[CONJECTURE, decisive] Pendant peeling.** The pendant-peeling identity is $\Theta_w(R) = 290 + \Theta_w(Q)$, with $Q$ the weighted pentagon $(37, 26, 8, 8, 19)$. The $\le$ direction is the port_capacity lemma. If it holds asymptotically, then
   $$\Theta(C_7) \ge (322 + \sqrt{2089})^{1/5} = \mathbf{3.259120} > \mathrm{C23}.$$
   - It would already win at block length about $m = 15$ ($d = 75$).
   - My constructive probes show that any realization needs **mixed-filler** words. The no-go results are in §5.

---

## 1. Prior-art check (`archive_search.py`) and why this escapes

| Query (phrasing + primitives) | Closest hit | What killed it | Escape here |
|---|---|---|---|
| concatenation outer code; Forney; super-alphabet | c7_new_math cycle30 `Thm S30.1` | Outer codes over an *independent* inner code are useless: domination saturation, rate $\le \lvert I_m\rvert^{1/m}$ | Inner alphabet = a *non-independent* port graph. The outer code must be a zero-error code for $G_S$ (Thm 1). |
| method of types expurgation; nibble template absorption | stage15 A1; stage28 Attack 3 | Random, types or iid expurgation reach only about 2.47 per coordinate; i.i.d. expurgation gives only $\alpha$ (Motzkin–Straus) | Types are used only as the *exact* disjoint-union / pendant mixing on top of structured codes. |
| induced union, disjoint union capacity, isolated vertices | stage26 `primal/cycle3_atlas` (induced union theorem $x^{d+p} \ge A + t x$; pentagon planting cost ≥ 5) | Seed-based completions of the jammed 367 code: $t = 0$, pentagon damage ≥ 5 | (a) Exact split of the 32 isolated vertices. (b) Global exact MSP optimisation (§6). (c) The pendant structure of the *quotient*, not planted gadgets. |
| T36-2.2(5) fixed factor bank | stage36 Beat 1 | The cap is $\Theta_w(G_0)^{1/d_0}$ | For $G_0 = H_6$ the cap is $(32 + \Theta_w(R))^{1/5} \le 3.259317$, which is **above** C23. T36 never forbade H₆ from beating C23. The stage36 "stop on H₆" covers only q = 2 fuel-preserving substitutions. |
| NonPerronBarrier | Lean | No finite integer transfer matrix equals $\vartheta$ | Irrelevant: the target here is a value strictly below $\vartheta$. Pendant-peeling rates are limits of binomial mixtures, not single Perron roots. |

---

## 2. Theorem 1 — concatenation reduces to port-channel capacity [PROVED]

Let $S \subseteq \mathbb{Z}_7^m$ and $G_S = C_7^{\boxtimes m}[S]$. A set $W \subseteq S^t$ is independent in $C_7^{\boxtimes mt}$ if and only if it is independent in $G_S^{\boxtimes t}$, because the induced subgraph of $(C_7^{\boxtimes m})^{\boxtimes t}$ on $S^t$ is exactly $G_S^{\boxtimes t}$. Hence
$$\sup_{\text{outer codes}} \text{rate} = \Theta(G_S)^{1/m}.$$

- The outer code is required to have, for every pair of codewords, **one** block where the inner symbols are distinct and non-confusable.
- Large Hamming distance buys nothing beyond what a zero-error code of $G_S$ already has.
- If the inner dimension grows with $n$, the rate is $\lim \Theta(G_{S_\ell})^{1/m_\ell}$. That is no constraint, but also no computation.

So the only lever any concatenation scheme has is the capacity of a finite port graph.

## 3. Theorem 2 — types identity and new finite thresholds [PROVED]

**Fact.** $G_{710} = \overline{K}_{32} \sqcup G_{678}$.

By Shannon (1956), $\Theta(G \sqcup H) = \Theta(G) + \Theta(H)$ whenever $\alpha(H) = \bar\chi(H)$. More generally,
$$\Theta(G) + \alpha(H) \le \Theta(G \sqcup H) \le \Theta(G) + \bar\chi_f(H).$$
So $\Theta(G_{710}) = 32 + \Theta(G_{678})$, and in general $\alpha(G_{710}^m) = \sum_k \binom{m}{k} 32^{m-k}\, \alpha(G_{678}^k)$.

**Thresholds.**
- Need $\Theta(G_{678}) > 335.549380$.
- **Square:** $\alpha(G_{678}^2) \ge 112{,}594$ suffices, versus 112,629 implied by $G_{710}^2 \ge 135{,}093$.
- **Cube:** $\alpha(G_{678}^3) \ge 37{,}780{,}642$, which is $335^3 + 185{,}267$.

**Advice to Track M.** Split every multi-frame quotient into components first. Perfect components contribute $\alpha$ exactly, by the upper sandwich above.

## 4. Anatomy and the 6-letter port channel [NUMERIC, exact]

**`ac1`, `ac2` — anatomy.**
- $G_{678}$ is connected. $I' \cup X'$ is bipartite with a perfect matching of 335 edges.
- The implication digraph on matching edges (arc $e \to f$ iff $i_e \sim x_f$) has **one strongly connected component of 333 edges plus 2 sink singletons**.
- So $B$ has exactly 5 maximum independent sets: two rigid frames, $I'$ and $X'$, plus the toggles.
- Ports: six of type (1,1) in three adjacent port pairs, and two of type (1,5) hanging on the sink edges.

**`ac5`, `ac7` — the atom quotient.** The atoms (Venn cells of the baseR5 letters) give:
- an isolated atom of 32 vertices, and
- $H'$, an 8-atom weighted graph with weights 327, 290, 26, 19, 5, 5, 3, 3 and $\vartheta_w(H') = 335.817756$. CLARABEL and SCS agree to $10^{-6}$.

Merging two independent port pairs gives the 6-letter graph $R$, with $\Theta_w(R) \le \Theta_w(H') \le \Theta(G_{678})$:
- pentagon $h(327) - b_1(26) - c_1(8) - c_2(8) - b_2(19) - h$;
- pendant $u(290) \sim h$;
- $\vartheta_w(R) = 335.817754$, the same as $H'$.

Exact α-values $\alpha_w(R^m)$ coincide with $\alpha_w(H'^m)$ for $m = 1, 2, 3$.

| m | $\alpha_w(R^m)$ | Status | $\Theta(C_7)^5 \ge 32 + (\cdot)^{1/m}$ | Rate |
|---|---|---|---|---|
| 1 | 335 | OPT | 367 | 3.2578660 |
| 2 | 112,289 | OPT; vertex-verified in $C_7^{10}$ | 367.095509 | 3.2580355 |
| 3 | 37,654,383 | OPT | 367.175175 | 3.2581769 |
| 4 | ≥ 12,630,782,657 | CP-SAT upper bound 12,637,259,987 | 367.241338 | 3.2582943 |
| 5 | ≥ 4,237,253,748,431 | feasible | **367.287139** | **3.2583756** |

The direct merged-H₆ values from stage36 are 367.087, 367.161 and 367.218. The types split alone gains +0.008 to +0.016 at the same $m$.

## 5. Pendant peeling: the decisive question, and constructive no-go results

**The core pentagon.** Write $h = h'(37) + h''(290)$, a split inside one atom. Then $Q = $ pentagon $(37, 26, 8, 8, 19)$.

[NUMERIC]
- $\vartheta_w(Q) = 45.817754$, and $290 + \vartheta_w(Q) = \vartheta_w(R)$ to $10^{-7}$. So $\vartheta$ is pendant-additive here.
- $\alpha_w(Q^2) = 2089$, from Shannon's $(i, 3i)$ code, so $\Theta_w(Q) \ge 45.7056 > 45.5494$.
- $\alpha_w(Q^3) = 94{,}453$ (OPT). $\alpha_w(Q^4) \ge 2089^2$ and $\alpha_w(Q^5) \ge 196{,}989{,}757$.

**The pendant-peeling prediction.** $PP(m) = \sum_j \binom{m}{j}\, \alpha_w(Q^j)\, 290^{m-j}$.
- $PP(m)$ equals $\alpha_w(R^m)$ at $m = 2, 3$.
- At $m = 4$ the CP-SAT lower bound sits 86k below PP; at $m = 5$ it sits 0.7G below. Neither run is proven optimal, so PP is **not refuted**.
- Under PP: $m = 15$ gives 335.5583, which beats C23, and $m \to \infty$ gives $290 + \Theta_w(Q) \ge 335.7056$, i.e. rate ≥ 3.259120.

**Why finite searches stall at about 3.2583 even if PP is true.** The dominant layer is $j \approx 0.136\,m$. Q-codes with $j \ge 2$ dominate only once $m \gtrsim 15$. This is a *genuinely asymptotic* family in the sense of the brief: its rate is a binomial-mixture limit, not a fixed-block optimum.

**Probes toward an explicit construction** (fillers $u$ and $o = h''$ act as the "erasure symbols").

- **(5a) No uniform embedding exists [PROVED].** For no $k$ is there a separation-preserving, weight-preserving map from $(Q \sqcup \overline{K}_{290})^k$ into $R^k$.
  - *Proof.* Weights force the all-filler word to map to a filler word $f$, because 29 does not divide any product of Q-weights.
  - On $Q^k$, ψ is a bijection onto the Q-letter words.
  - The word with bad letters everywhere, $\prod_j \mathrm{Bad}(f_j)$ with $\mathrm{Bad}(o) = \{b_1, b_2\}$ and $\mathrm{Bad}(u) = \{h'\}$, is then not separated from $f$. ∎
  - So PP can only hold through **sparse** codes.
- **(5b) Rigid Shannon-paired family (`ac8`).** One word per $(J, q)$, canonical pairing, filler variables.
  - Feasible at $m = 2$ (= 112,289).
  - **Infeasible for $m \ge 3$.** Best subfamilies: 335.141, 335.148, 335.123 at $m = 3, 4, 5$, decreasing.
- **(5c) Rich family with constant fillers (`ac9`).** All pairings, both Shannon orientations, constant filler per word.
  - Exact MWIS: 335.1723 at $m = 3$, **335.1541** at $m = 4$, decreasing.
  - The true $\alpha_w(R^4)$ is at least 335.2413.
  - Hence the gain needs words whose filler pattern mixes $u$ and $o$ inside one word. A structural rule for those is the open constructive problem.

## 6. Mixed-dimensional slab packing (MSP) — a self-similar all-n family [PROVED framework, NUMERIC]

**Pieces.** A piece is $(D, c)$: an induced $C_7^{|D|}$ slab. Two pieces conflict iff they share a torus cell.

**Inequality.** A conflict-free family gives
$$x^d \ge \sum_j m_j\, x^j, \qquad x = \Theta(C_7).$$
This is the recursion $\alpha(C_7^n) \ge \sum_j m_j\, \alpha(C_7^{n-d+j})$, by types plus the stage26 induced-union theorem. It generalises the atlas to mixed directions.

**Results (`ac4`).**
- $d = 3$: 30 points plus one rod gives $33.2588 > \alpha(C_7^3) = 33$ (independently verified). The root is only 3.2145.
- $d = 4$: CP-SAT is too weak; it did not even recover 108.

**Diagnostic.** A rod costs about 12 code points in a jammed 367 code, but yields only $x = 3.26$. MSP is not competitive at $d = 5$ without slab-aware codes. **[CONJECTURE]** It does not beat C23 for $d \le 5$.

---

## 7. Decisive next computations

1. **Pendant peeling at $m = 4, 5$ (with port_capacity).**
   - Prove $\alpha_w(R^4)$ optimal, or find 12,630,868,801. The current gap is 86k.
   - Then $m = 5$, seeded with the `ac7` 157-word code.
   - A single strict PP failure kills the conjecture. Exact agreement at $m = 4, 5$ makes the all-m construction the top primal target.
2. **Constructive PP with mixed fillers.**
   - Search codes in $R^m$ of the form (Q-code on $J$) × (filler word in $\{u, o\}^{[m] \setminus J}$, *word-dependent and non-constant*).
   - Use CP-SAT with filler variables per position, allowing several filler patterns per $(J, q)$ under an outer constant-weight code on the patterns.
   - Look for a rule that is uniform in $m$, e.g. a $\mathbb{Z}_5$-linear map from $q$ to $f$. Finding one proves $\Theta(C_7) \ge 3.259120$.
3. **Track H redirect.** Run fractional Haemers or $\mathrm{minrk}^*$ on the 6-vertex weighted $R$ (blow-up), or $\mathrm{minrk}(G_{678}^{\boxtimes 2}) \le 112{,}593$.
   - An upper bound $\Theta_w(R) < 335.549380$ would seal the entire baseR5 family. That includes infinite-depth books.
4. **Uncompressed $G_{678}$.** It has $\vartheta \approx 336.4$–336.7, against 335.82 for $R$. Build its finest port-channel quotient (8 ports plus the D-paths of length 1–4) and repeat §4–§5.
