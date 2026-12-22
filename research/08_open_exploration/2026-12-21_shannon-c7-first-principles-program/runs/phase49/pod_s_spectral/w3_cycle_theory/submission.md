# W3 Phase-49 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-216, tree-6be26c8968d658d3). **Scope:** only `runs/phase49/pod_s_spectral/w3_cycle_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Formal h(R) and Rphi=ΣE h

At prefix u row type R=probabilities p_σ over d_i∈{0,+1,−1}; C=Σp²; h(R)=φ7(C)−P(d_i≠0|R)ln(1/u1). Since target=Σ_iE[Pnonzero_i]L, **Rphi=Σ_i E[h(R_i)]**.
For support≤3, C∈[1/3,1], φ∈[0,ln3], Pnonzero∈[0,1] ⇒ **−L≤h≤ln3**, L=ln(1/u1)=.588862606. Deterministic nonzero h=−L; deterministic zero h=0. Negative h requires concentrated C and nonzero mass: baseline graph nodes p=(0,.82727,.17273) h=−.128667; (.125616,.874384,0) h=−.136925; (0,.11557,.88443) h=−.230859; grid s3 p=(0,.05,.95) h=−.390347. Support2 both nonzero h=H₂(p)−L<0 when concentrated; one zero-one nonzero h=φ(a²+(1−a)²)−aL<0 near a→1.

## 2. Baseline C0 observed type graph and Karp min mean

Direct D39 trie for C0 K9 rows: nodes=unique rounded row types; observed edges parent→child across prefixes/levels. **V=18,E=51,D=39; h range[−.588862606,+.459231468].** Negative nodes: deterministic± ids5,6 h=−.588863 (levels2,4,5,6,7,8); deterministic zero id14 h0; support2-concentrated ids2,3,10,11,12,13 h −.1287..−.2309. Positive nodes root h.4124,id4 .4592,id15 .3603,id16/17 .0956,etc. Edges include **id6→id6 and id5→id5 self-loops weight−.588862606**, id14→id14 weight0.

Karp DP min cycle mean **=−.588862606** via deterministic-nonzero self-loop id6 (Bellman-Ford cycle[6]); zero cycle via id14 mean0. **Actual weighted trie Rphi=+.516431574789>0**, so graph min cycle mean is not actual Rphi.

## 3. Why formal negative cycle is not physical

1. Cycle mean is **unweighted**; actual Rphi weights h(R) by prefix probability mass. Deterministic-nonzero nodes only at sparse prefixes; positive-h nodes dominate weighted average at baseline.
2. Repeating self-loop requires infinite forced all-nonzero difference tail with identical suffix row type; observed edges come from finite-depth boundary/merged contexts; forced length-n nonzero tail weight u1^n/Z decays, no positive asymptotic mass.
3. Same row type has context-dependent children; observed type union is not closed (last-level states no outgoing; merged edges may not belong to one prefix law).

**Realizability:** negative cycle would need a consistent invariant weighted Markov flow/measure μ on types/branches with every used transition positive, flow conservation across **all** positive outgoing symbols/exits, child row type equal actual suffix conditional law in one consistent projective crystal family, closure, and stationary cost Σμh≤0. Abstract union cycle/self-loop meets none of the mass/closure/suffix conditions; no P_n/hitting crystal Rphi≤0 found. Negative-R2 n12 witness still Rphi=.658>0.

## 4. Bounds/search guidance

Pointwise h≥−L; Rphi≥R2. Rphi≤0 requires average h≤0 (large mass on deterministic-nonzero/concentrated rows) with consistent weighted flow. Abstract Karp min mean alone must not be cited as Rphi≤0. Search realizable negative-h structures: long forced nonzero runs in D at high prefix probability, support2/3 concentrated rows with dominant mass on ± symbols, shears/tensor crystals; verify branch closure/suffix consistency and actual weighted Rphi. No all-n proof; no physical negative cycle; no Rphi≤0 candidate.

## Files

- `scripts/01_cycle_theory.py` → `outputs/01_cycle_theory.json`
- `README.md`, `submission.md`, `submission.json`

## Verdict / gaps

**Formalized:** h(R), Rphi=ΣEh, range/negative-h classes. **Computed:** baseline graph V18,E51 h range[−.588863,.459231]; Karp min mean−.588863 via deterministic-nonzero self-loop; actual Rphi.516432>0. **Assessment:** formal negative cycle is unweighted/non-realizable abstraction lacking prefix mass/closure/consistent suffix; no physical Rphi≤0/P_n counterexample. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
