# Pod S / W3 Phase 49 — conditional row-type transition graph, h(R), Karp min cycle mean and non-realizable negative cycles

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-216, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase49/pod_s_spectral/w3_cycle_theory/` only |
| status | phase-49 complete; h(R) formalized; baseline C0 observed graph V18,E51 has negative deterministic nonzero self-loop h=−ln(1/u1)=−.588863 (formal Karp min mean) but it is an unweighted non-realizable abstraction; actual Rphi positive; no physical negative cycle/ P_n counterexample |

## 0. Formal per-level cost h(R)

At prefix u, row type R(u) is conditional distribution over next difference symbol d_i∈{0,+1,−1}:
\[
p_\sigma=P(d_i=\sigma\mid u),\quad C(R)=\sum_\sigma p_\sigma^2,\quad
h(R)=\phi_7(C(R))-P(d_i\neq0\mid R)\ln(1/u_1).
\]
Because target \(=E[a]\ln(1/u_1)=\sum_i E[P(d_i\neq0\mid u)]\ln(1/u_1)\) and \(R_\phi=\sum_iE\phi_7(C_i)-\)target,
\[
\boxed{R_\phi=\sum_i E[h(R_i)]}.
\]
This is exact for every crystal/mixture. For support≤3, C∈[1/3,1], φ∈[0,ln3], Pnonzero∈[0,1], so **h∈[−ln(1/u1), ln3]**, −.588862606≤h≤1.098612289 (baseline observed nodes attain only up to.45923). General7-symbol rows h≤ln7.

**Negative h states:** deterministic nonzero (C=1,pnz=1) gives h=−L=−.588862606; deterministic zero (C=1,pnz=0) gives h=0. Negative h requires φ(C)<pnz L≤L, so C concentrated (C high) and enough probability on nonzero symbols. Examples in baseline graph: p=(0,.82727,.17273) or reflected, C=.714206,h=−.128667; p=(.125616,.874384,0) h=−.136925; p=(0,.115570,.884430) h=−.230859; support3 grid example p=(0,.05,.95),C=.905,h=−.390347; p=(0,.1,.9),C=.82,h=−.263780. For s=2 both symbols nonzero pnz=1,h=H₂(p)−L<0 for concentrated p (H₂<L); one zero and one nonzero h=φ(a²+(1−a)²)−aL<0 near a→1. Rphi positive requires positive-h states to dominate weighted average.

## 1. Observed type graph for baseline C0 n9bestR2

Built from direct D39 trie (K9 rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]). Nodes=unique rounded row types over d_i∈{0,1,−1}; observed edges parent→child types across all prefixes/levels:
* **V=18, E=51, D=39**; observed h range **[−.588862606, +.459231468]**.
* Negative nodes: deterministic ± ids5,6 h=−.588863 (levels2,4,5,6,7,8); deterministic zero id14 h≈0 (levels4,6,7,8); support2-concentrated nodes id2,3 (−.128667), id10,11 (−.136925), id12,13 (−.230859). Positive nodes include root id0 h=.412406, id4 .459231, id15 .360269, id16/17 .095584, etc.
* Edges include deterministic self-loops: **id6→id6 and id5→id5 with weight h(dest)=−.588862606**, and deterministic-zero id14→id14 weight0. They arise as type-level coincidences across finite trie prefixes/levels (ids5/6 appear at multiple levels; edges from different contexts are merged).
* Actual Rphi computed by weighted trie =**.516431574789** positive, despite negative graph nodes; weighted expectation \(\sum_i E h(R_i)\) is not the unweighted graph cycle mean.

## 2. Karp/Howard min cycle mean and the formal negative cycle

Graph edge weight h(dest), node weights h. Karp DP min cycle mean over observed graph:
\[
\boxed{\text{min cycle mean}=-.588862606\ \text{(via self-loop of deterministic nonzero type id6)}}
\]
and Bellman-Ford extracts cycle [6], mean−.588862606. Zero cycles via deterministic-zero self-loop id14 have mean0. This is a **formal negative cycle in the abstract type graph**. Howard/Karp only analyze this finite weighted graph; they do not impose transition probabilities, prefix masses or realizability.

**Why it is not a physical Rphi≤0 certificate:**
1. Cycle mean treats each visited node with unit weight; actual Rphi weights node h by prefix probability mass. Deterministic nonzero nodes occur at specific sparse prefixes; contribution weighted out by positive nodes and by probability of reaching/maintaining them. In baseline actual Rphi=.516>0.
2. A repeated deterministic-nonzero cycle would require an infinite difference tail with d_i=±1 at every repeated step and identical suffix row type after each step. Observed self-loop edges come from finite-length trie contexts (boundary/deep levels) and merged types; repeating them would demand a consistent projective infinite family/hitting P_n whose D trie has that infinite deterministic row-type tail with positive mass—not exhibited. Probability of a length-n forced nonzero difference tail decays like u1^n/Z (Z constant ~2.4), so no positive asymptotic mass from such boundary paths at baseline.
3. Same row type can have different child types in different prefix contexts (type is not a sufficient Markov state); closure of observed type graph is incomplete: states only at last level n−1 have no outgoing edges, and merging contexts can create edges that do not belong to one consistent prefix law. Abstract union graph is not closed under all positive-symbol continuations.

## 3. Realizability conditions for a negative cycle

A cycle \(R_j\xrightarrow{\sigma_j}R_{j+1}\) can yield an actual asymptotic per-level Rphi≤0 only if there exists a consistent invariant Markov measure/flow μ on row types and symbol branches such that:
* every used transition has positive flow \(\mu(R_j)P(\sigma_j\mid R_j)\) with P from R_j;
* flow conservation over all positive outgoing symbols (not only cycle edge) including branches/exits; a cycle using one branch cannot ignore other probability mass;
* child row type R_{j+1} is the actual conditional law of the remaining suffix given prefix+σ_j in one consistent trie/crystal family across unbounded levels;
* closure: all positive-probability symbol children included, and no boundary-truncation artifacts;
* stationary average cost \(\sum_R\mu(R)h(R)\le0\).
Unweighted graph cycle mean ≤0 is necessary-style only for a closed deterministic cycle with no exits; otherwise weighted flow and branch consistency are required. For deterministic nonzero self-loop, R(σ)=1 and out-degree1 within the merged graph, but reaching it and maintaining its suffix type across levels is not demonstrated; root/mass flow into it is not conserved.

## 4. Bounds / search implications

* Pointwise h≥−L and φ(C)≥−lnC≥1−C; averaging gives Rphi≥R2 as before. Rphi≤0 would require average h≤0, hence substantial mass on negative-h/deterministic nonzero or highly concentrated rows. No P_n/hitting crystal with actual Rphi≤0 found; negative-R2 n12 witness has Rphi=.658>0.
* The observed graph demonstrates negative nodes and abstract negative cycles are easy at finite boundaries; they are not proof of impossibility/possibility. A search for realizable cycles should build a **weighted** type automaton with transition probabilities/branch closure, or directly evaluate recursive/crystal families; abstract Karp min mean alone must not be cited as Rphi≤0.
* Candidate realizable negative-h structures: long forced nonzero runs in D (e.g. difference vectors with consecutive±1 coordinates) at high prefix probability; support2/3 concentrated rows where dominant probability sits on ± symbols; tensor/shear crystals with deterministic-nonzero boundary levels. Need verify closure/consistent suffix and actual weighted Rphi; no all-n proof.

## 5. Files

* `scripts/01_cycle_theory.py` → `outputs/01_cycle_theory.json` — baseline C0 type graph nodes/edges/h, Karp min mean, negative cycle, support≤3 grid negative-h classification, formal theory/closure/realizability text.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Formalized:** h(R)=φ(C)−P(nonzero)L; Rphi=ΣE h(R_i); h range; negative-h class. **Computed:** baseline C0 graph V18,E51,D39 h range[−.588863,.459231]; negative nodes deterministic± and concentrated support2; **Karp min cycle mean=−.588863 via deterministic-nonzero self-loop**; actual Rphi=.516432>0. **Assessment:** formal negative cycle is an unweighted non-realizable abstraction (prefix mass/branch closure/suffix consistency absent; finite-depth boundary artifacts); no physical Rphi≤0/P_n cycle. Realizability conditions/weighted flow stated. No all-n proof; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
