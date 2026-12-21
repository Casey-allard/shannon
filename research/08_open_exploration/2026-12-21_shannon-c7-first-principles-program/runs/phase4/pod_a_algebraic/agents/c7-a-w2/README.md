# c7-a-w2 — Phase 4: `G_p` / Schatten-p upper bounds for `Q_H`

| Field | Value |
| :--- | :--- |
| Agent | `c7-a-w2` (Pod A, lead `c7-pod-a`), Phase 4 / task-67 |
| Timeline | tree `tree-6be26c8968d658d3` |
| Write dir | `runs/phase4/pod_a_algebraic/agents/c7-a-w2/` |
| Target | any block representation with `G_p(Q_H) <= ||M||_p^p/d < theta(Q_H)=5.216754752740535` refutes theta-tightness of Q_H |
| Status | **no certified representation below theta(Q_H) found.** Exact clique partition certificate + Fourier reduction + structured/general searches + lower-bound screens recorded |

All scripts are standalone/deterministic; evidence in `outputs/`. Run with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

---

## 0. Verdict

**No `G_p` block representation of `Q_H` with `||M||_p^p/d < theta(Q_H)` was found.**
The best constructed upper bound is the exact `d=1` **clique partition** representation (7 cliques of
size 7): `G_p(Q_H) <= 7 * 7^p`, which equals `7.7153` at `p=.05`, `8.5037` at `p=.1`, `18.5203` at
`p=.5`, and tends to `7` as `p->0+` — **strictly above `theta(Q_H)=5.216754752740535` at every
tested p**. Translation-symmetric (block-circulant/Fourier) representations are much worse in our
searches (`>=35.7` at `p=.5`), and general non-circulant `d=2` optimisation does not improve on the
`d=1` clique partition at `p=.5`. Rigorous lower bounds (`G_p >= Theta(Q_H) >= sqrt21 = 4.5826`,
`>= alpha=4`, trace `49^p d^{p-1}`) do not reach `theta(Q_H)` either. `Q_H` remains a live
conditional equality target; no theta-tightness refutation was certified.

---

## 1. Q_H and target facts (verified / prior)

- `Q_H = Cay(Z7^2, S0\{0})` with `B=(1,2,3)`; `|S0|=27`, `26`-regular, `637` edges, `alpha=4`.
- `theta(Q_H) = theta(C7)^3 / 7 = 5.216754752740535` (prior exact algebraic certificate),
  `Theta(Q_H) >= sqrt(21) = 4.58257569495584` (Phase-3 lower bound `alpha(Q_H^2)>=21`),
  fractional clique cover `= 6.125`, Delsarte LP `= theta(Q_H)` (prior).
- `G_p(G)=inf_{d>=1,M d-rep} ||M||_p^p/d`, `||M||_p^p=sum sigma_i(M)^p`, `M_vv=I_d`,
  `M_uv=0` for ordered non-edges. Laws: `alpha<=G_p`, `G_p<=G_p^0 (G^0?)` submultiplicative:
  `G_p(G^0 times H)<=G_p(G)G_p(H)`, hence `G_p(Q_H)>=Theta(Q_H)`; `G_p(G)=n` for `p>=1`;
  `G_p -> H_f` as `p->0+`.
- Verified by `scripts/qh_gp_summary.py` (`outputs/summary.json`): degree 26, edges 637, S0 size 27.

---

## 2. (a) Translation symmetry / block-circulant Fourier reduction

A `Z7^2`-translation-invariant `d`-representation has blocks `M_{(u,a),(v,b)} = B_{v-u}[a,b]`,
`B_0 = I_d`, `B_s = 0` for `s notin S0\{0}`, free `d x d` matrices `B_s` for the 26 nonzero
`s in S0`. The dual Fourier transform (49 characters `chi` of `Z7^2`) gives

`M ~= (+)_{chi in Z7^2} S_chi`,  `S_chi = I_d + sum_{s in S0\{0}} chi(s) B_s`,

so `G_p(Q_H) <= (1/d) sum_{chi} ||S_chi||_p^p`. (For `d=1`: `S_chi = 1 + sum_{s in S0\{0}} chi(s) b_s`,
i.e. Fourier transform of a function supported on `S0` with `f(0)=1`.)

**Clique-orbit PSD block-circulant seed.** The 49 translates of a size-8 clique `C` give (weight 1/8)
a translation-invariant PSD `d=1` representation `M1` (`b_s = |C cap (C+s)|/8`, values in
`{0.125,0.25,0.5}`); eigenvalues give objective `36.6244` at `p=.5` (values below). This is a much
better seed than random/identity starts and is used in all block-circulant optimisations.

| p | .02 | .05 | .1 | .2 | .3 | .5 | .7 | .9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| block-circulant d=2 random multistart best | 45.2308 | 46.7946 | 42.9219 | 44.1274 | 42.5891 | 37.6664 | 41.8104 | 46.1935 |
| block-circulant d=2 seeded (clique-orbit) best | 47.4863 | 45.0592 | 42.7349 | 39.0837 | 37.1393 | **35.7007** | 37.2064 | 43.7631 |
| clique-orbit seed value (d=1/d=2 padded) | 47.6065 | 45.7345 | 43.1263 | 39.4618 | 37.3841 | 36.6244 | 39.2992 | 44.9859 |

All values are `(1/d) sum_chi ||S_chi||_p^p`, far above `theta(Q_H)=5.21675`; `d=1` random
multistart optimisations stayed at `~48-49` and never beat the orbit seed. Block-circulant
optimisation is analytic-gradient L-BFGS-B over `26*d^2` complex block variables
(`scripts/gp_qh_blockcirculant.py`, `scripts/gp_qh_seeded.py`).

---

## 3. (b) General (non-block-circulant) and clique-partition representations

**Exact clique partition (best upper bound found).** All 1,379 maximal cliques of `Q_H` were
enumerated (49 of size 8, 1,330 of size 7) and an exact set-cover MILP found a partition of the 49
vertices into **7 cliques of size 7** (`outputs/clique_partition.json`, verified by
`scripts/qh_gp_summary.py`). The block matrix `M = block-diag J_7` (permuted to the partition) is an
exact `d=1` representation: diagonal entries 1, entries between distinct cliques correspond to
non-edges hence 0 (partition is into cliques), entries inside a clique are edges. It has rank 7 and
singular values `7` (multiplicity 7), `0` (multiplicity 42), hence

`G_p(Q_H) <= ||M||_p^p = 7 * 7^p`  (all `p>0`).

Values: p=.05 `7.715302`, p=.1 `8.503698`, p=.2 `10.330412`, p=.5 `18.520259` (and
`7*7^.02 = 7.2774`); all **above** `theta(Q_H)=5.216755`.

**General non-circulant searches.** `scripts/gp_qh_general.py`: full `49d x 49d` matrices, all
`1274` directed edge blocks free (`d=1`: 2548 real variables; `d=2`: 10192), analytic-gradient
L-BFGS-B from clique-partition, clique-orbit, identity and perturbed seeds.
- `d=1`, all tested p (.05,.1,.2,.5): best equals the clique-partition value `7*7^p` exactly
  (`7.715302, 8.503698, 10.330412, 18.520259`); no run improved it.
- `d=2` at `p=.5`: best `18.520259` = padded clique partition exactly; no improvement.
- Similarity orbit of the orbit-clique PSD `d=2` representation (`scripts/gp_qh_similarity.py`):
  best values equal the seed values at every tested p (e.g. `36.6244` at p=.5); diagonal
  block similarity gave no decrease.
- Random/perturbed starts at d=2 were not exhaustively run at every p (time); the exact best
  overall upper bound remains `7*7^p`.

---

## 4. (c) PSD / Hermitian block representations and frames

- Clique partition and clique-orbit PSD representations are PSD (eigenvalues = singular values);
  their values are the ones in §2–3. The clique-orbit matrix `M1` is translation-invariant with
  positive eigenvalues (mostly small), giving a poor p-sum (36.62 at p=.5) because concave
  `x^p` penalises spread eigenvalues. Block-diagonal similarity transformations of `M1`/`M1⊗I2`
  did not reduce the objective below the seed (PSD-aligned point is stationary; random starts
  returned the seed value or higher).
- No frame / weighted fractional clique cover beat `7*7^p`; the fractional clique cover optimum
  `6.125` only gives a lower-bound/rank-scale reference (a `d=8` incidence construction would give
  `(49/8)*8^p = 6.125*8^p`, still `> theta` at all p>0 since `6.125>theta` and `8^p>=1`).
- No PSD/Hermitian block representation with value below theta was found.

---

## 5. (d) Rigorous lower-bound screens

For every `d`-representation `M` of any graph on `n=49` vertices:
- `G_p(Q_H) >= alpha(Q_H)=4`;
- `G_p(Q_H) >= Theta(Q_H) >= sqrt(21) = 4.58257569495584` (Phase 3 lower bound, and `G_p` is a
  submultiplicative capacity upper bound);
- fixed-d trace/nuclear bound: `(1/d) sum sigma_i^p >= n^p d^{p-1} = 49^p d^{p-1}` for every fixed
  `d` (from `sum sigma_i >= |Tr M| = 49 d`; sharp for `d=1` identity gives `49` at p=1);
- for `p>=1`, `G_p(Q_H)=49` exactly (identity attains; nuclear/power-mean).
- Prior: fractional clique cover `=49/8=6.125`, Delsarte LP `= theta(Q_H)`, `H_f` probes no rank<=5.

At p=.5: trace lower `49^.5 d^{-.5}` gives `d=1:7`, `d=2:4.9497`, `d=3:4.041`, `d=4:3.5`; all below
theta (for d>=2) and far below the best upper 18.52. At p=.05: trace lower at d=1 is `49^.05=1.2148`,
at d=2 `1.048`, tiny. Thus trace/alpha/Theta lower screens **do not** reach theta(Q_H); no upper
representation below theta was found, so theta-tightness of Q_H is not refuted by our searches.

**Rigorous window recorded here:** `max(4, sqrt21, 49^p d^{p-1}) <= G_p(Q_H) <= 7*7^p` for all p in
(0,1) (upper from clique partition; lower for every fixed d); `theta(Q_H)=5.216754752740535` lies in
this window. This is a finite-level G_p upper bound, not a Theta claim.

---

## 6. Missing lemma / falsifier

- **Falsifier (would refute theta-tightness):** an explicit certified `d`-representation of `Q_H`
  (blocks `M_vv=I_d`, nonedges zero) with `||M||_p^p/d < 5.216754752740535` for some `p in (0,1)`.
  None found; all constructed/searched values are `>= 7*7^p` path or worse.
- **Proof obligation:** show `G_p(Q_H) >= theta(Q_H)` for all `p in (0,1)` (or `G_p(Q_H) >= H_f(Q_H)`
  with `H_f(Q_H) >= theta(Q_H)`), e.g. via a block-identity / Schatten lower bound or a
  rank/Schatten inequality exploiting the 49-vertex two-dimensional Cayley structure. Note the
  `G_p >= n^p` block-identity lemma is open (Phase 1/2), and for Q_H the trace lower bound alone is
  far too weak (`4.95` at d=2,p=.5 vs theta 5.217).

---

## 7. Reproduce / artifacts

From this directory:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gp_qh_blockcirculant.py 2 outputs/bc_d2.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gp_qh_seeded.py 2 outputs/seeded_d2.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gp_qh_general.py 1 outputs/general_d1.json 0.05,0.1,0.2,0.5
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gp_qh_general.py 2 outputs/general_d2.json 0.5
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gp_qh_similarity.py outputs/similarity_d2.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/qh_gp_summary.py
```

- `scripts/qh_common_min.py`: standalone Q_H construction (`B=(1,2,3)`, `S0`, adjacency).
- `scripts/gp_qh_blockcirculant.py`, `outputs/bc_d2.json/log`: Fourier/block-circulant d=2
  random multistart; gradient check.
- `scripts/gp_qh_seeded.py`, `outputs/seeded_d2.json/log`: d=2 seeded by clique-orbit PSD.
- `scripts/gp_qh_general.py`, `outputs/general_d1.json/log`, `outputs/general_d2.json/log` (+ best
  `.npy`): general non-circulant d=1, d=2 searches.
- `scripts/gp_qh_similarity.py`, `outputs/similarity_d2.json/log`: block-diagonal similarity orbit.
- `scripts/qh_gp_summary.py`, `outputs/summary.json`, `outputs/clique_partition.json`: exact
  Q_H facts, 7-clique partition certificate, table of bounds.
- `submission.json`: machine-readable ledger.
