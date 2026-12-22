# p98r-w2 — independent outer-A / new-basis / multi-coset / multi-column search

**Member:** c7-e-w2 (Pod E, Phase 98 resumed). **Status:** FINALIZED.
Writes only under `runs/phase98/pod_e_entropy/members/c7-e-w2/`.
Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Bottom line: NO improvement over the Phase97 recursion rate
`gamma21 = 0.045075458809145327895...` was found in any searched outer-A /
new-basis / multi-coset / multi-column class. The closest new outer factor is
`n42new`, whose candidate rate is `0.0450758726252135` — still **above**
`gamma21` by `4.138e-7`. Everything below is recurrence-only; no Θ(C7) claim.**

## 1. Old atoms as outer A (`scripts/01_atoms_newA.py`, `resume_outputs/01_atoms_newA.json`)

Full/summarized coset spectra of the old atoms n3,n6,n9,n12,n15,n18,n21
(n3,n6 freshly by `spectrum_generic`; n9..n21 from the audited Phase95 full
spectra).  Only n12 and n21 have any coset below `R_A(0)`; n3,n6,n9,n15,n18
have `delta = 0`.  Fixed point from conditional q-vectors
`p*_A = max_k q0[k]/(1-(qt[k]-q0[k]))`; `gamma_A = (R_A(0)-delta_A p*_A)/n_A`.

| A | R_A(0) | min coset(s) below | delta_A | p*_A | gamma_A | gap to gamma21 |
|---:|---:|---|---:|---:|---:|---:|
| n3 | 0.152490662953650 | none | 0 | — | 0.050830220984550 | +5.755e-3 |
| n6 | 0.296847404341358 | none | 0 | — | 0.049474567390226 | +4.399e-3 |
| n9 | 0.418965287216709 | none | 0 | — | 0.046551698579634 | +1.476e-3 |
| n12 | 0.559088280289614 | ±t12 | 0.003551895255437 | 0.526047541800844 | 0.046434984543480 | +1.360e-3 |
| n15 | 0.687484956050986 | none | 0 | — | 0.045832330403399 | +7.569e-4 |
| n18 | 0.820148703660025 | none | 0 | — | 0.045563816870001 | +4.884e-4 |
| n21 | 0.946897810168114 | ±t* | 0.000595336259906 | 0.526047541800844 | 0.045075458809145 | 0 |

The n21 q-vectors reproduce `p*=0.5260475418008436` and the Phase97 exact
`gamma21` to float64 precision (`q0[13]=0.4664292012952374`,
`qt[13]=0.5797618105524005`, slope `0.1133326092571632`).

## 2. New nested bases as outer A (`scripts/01_atoms_newA.py`)

For `K_new = [[U,K_A],[K_B,0]]` with a single-column rank-1 map (column j),
the exact coset recursion is

`R_new(t1,t2) = R_B(t2) + sum_v P_{t2}(y_j=v) R_A(t1 + v t_A)`.

Value-weighted coordinate distributions `W_v(t2)` are computed exactly in the
group algebra of F7^rB (validated against direct ternary enumeration for
n3/n9/n12: max abs diff 2.7e-15).  Since all `R_A` cosets outside `{0,±t_A}`
are `>= R_A(0)+0.0558`, the minimum over the full 7^{rA+rB} coset space is
attained with `t1 = a t_A`; we enumerate all `a in F7` and all `t2`, so the
reported `delta` is exact over the whole coset space (not a sample).

| new A | A/B/j | R_new(0) | match Phase95/96 record | delta | p* | candidate gamma | gap to gamma21 |
|---|---|---:|---|---:|---:|---:|---:|
| n24new | 21/3/0 | 1.099236811613765 | diff -5.6e-15 | 0 | — | 0.045801533817240 | +7.261e-4 |
| n30new | 21/9/5 | 1.365633219567442 | official build 8e-15 | 0 | — | 0.045521107318915 | +4.456e-4 |
| n33new | 12/21/10 | 1.504221318887643 | diff -6.4e-15 | 0.000595336259906 | 0.526047541800844 | 0.045572974051866 | +4.975e-4 |
| n36new | 21/15/8 | 1.634095866649239 | diff -6.3e-15 | 0 | — | 0.045391551851368 | +3.161e-4 |
| n39new | 21/18/16 | 1.766750718926948 | diff -9.8e-15 | 0 | — | 0.045301300485306 | +2.258e-4 |
| n42new | 21/21/10 | 1.893499825435037 | diff -1.1e-14 | 0.000595336259906 | 0.526047541800844 | **0.045075872625214** | **+4.138e-7** |

So n24new,n30new,n36new,n39new have **no** coset below baseline (`delta=0`);
n33new and n42new inherit exactly the old `delta21` and the same fixed point
`p*=p*21`, and their rates remain above `gamma21`.  The near-miss n42new is
short precisely because `delta21 p* = 0.000313175176...` is slightly smaller
than the residue-0 finite excess `L0 ~ 0.000332777`.

## 3. Pure F2[n21] chains to depth 9 (`scripts/03_chain_depth.py`, `resume_outputs/03_chain_depth.json`)

Exact restricted recursion for `C_m = F2[n21]^m(atom n21)`, n=21(m+1),
m=0..8.  Because any block syndrome outside `{0,±t*}` costs `>0.055 >> delta`,
the min is attained with every block syndrome in `{0,±t*}`; we enumerate the
full `3^{m+1}` restricted set exactly and track conditional q-vectors.

* `R_Cm(0)` reproduces the Phase97 DP best records for n=21,42,63,84,105,126,
  147,168,189 to `<1.8e-14`.
* For **every m=0..8**: `delta_m = delta21 = 0.0005953362599...` (min coset is
  `(0,...,0,6)`, i.e. only the seed n21 block's syndrome is `-t*`),
  `p*_m = p*21 = 0.526047541800844`, and
  `gamma_m = (R_Cm(0)-delta21 p*)/n > gamma21` strictly:
  m=1 0.045075872625214, m=2 0.045075765952427, m=3 0.045075691824191,
  m=4 0.045075645462135, m=5 0.045075614376060, m=6 0.045075592154425,
  m=7 0.045075575486485, m=8 0.045075562522358.
* The gaps shrink as `(L0 - delta21 p*)/n` with
  `L0 = 0.0003327769733...` and `delta21 p* = 0.0003131751761...`, positive
  numerator `1.960e-5`; hence along the whole residue-0 tower the candidate
  rate approaches `gamma21` from above and **never** beats it.  No deeper A
  is needed to exclude this family; the pattern is already stable at m=1..8.

## 4. Rank-1 / multi-coset / multi-column (`scripts/02_rank1_multicol.py`, `resume_outputs/02_rank1_multicol.json`)

* **Exhaustive rank-1** over all functionals on the effective span for atom
  sources n3(d=1), n6(d=3), n9(d=6), n12(d=7) via the exact group FFT
  (`fourier_objective_all`), outer A=n21 and n12: the exhaustive optimum
  **equals** the best coordinate functional in every case (differences
  `<1e-15`; no non-coordinate beats coordinate):
  n3 .0001516615/.0009048429, n6 .0002298778/.0013714971,
  n9 .0002298778/.0013714971, n12 .0002702163/.0016121644 (A=21/A=12).
* **Sparse pairs** (all nonzero 2-coordinate combinations) on n15,n18,n21:
  best pair never beats best single coordinate (e.g. n21 A=21 single
  .0002957949 vs best pair .0001516615; A=12 single .0017647716 vs pair
  .0009048429).  Dense coordinate-ascent ILS on n15,n18,n21 starts never
  exceeds the best coordinate either (n21: .0002957949 / .0017647716).
* **Multi-column / rank>=2**: `Hmax = max_{b!=0} P(b.y=0)` exact by FFT for
  d<=7 (n3 .74525, n6 .90908, n9 .88306, n12 .90908); hill-climb 120 starts
  for n15,n18,n21 reaches .90908 (lower bound; not exhaustive).
  Rigorous necessary threshold to beat coordinate is `Hmax > ~0.995`
  (A=n21) or `~0.968` (A=n12) since `gain <= delta H - loss_min (1-H)` with
  `loss_min=0.055886` (n21), `0.048547` (n12); at H=.90908 the bound is
  negative (-0.00454 n21, -0.00118 n12).  Direct random/targeted rank-2 U
  trials against the full n21/n12 spectra give best gains negative
  (`-0.374` n21/A21, `-0.0487` n21/A12, `-0.178` n12/A21, `-0.0511` n12/A12),
  far below the positive coordinate gains.

## 5. Rigor / caveats

* Exact identities used are float64-validated against audited Phase95/96:
  structured `R_new(0)` matches all compared records to `<1.2e-14`; chain
  `R_Cm(0)` matches Phase97 DP to `<1.8e-14`; engine n21 coset `R_phi` matches
  spectrum table to `<2.4e-14`.
* No improved candidate exists in these classes, so no new D/rank/hit/Decimal
  receipt is claimed.  Existing exact Phase97 Decimal receipts therefore
  remain the frontier; our negatives are recurrence-only statements.
* `delta=0` conclusions for n24,n30,n36,n39 and new-base minima are exact over
  the full coset space given the atom coset spectra.  The min-coset restriction
  to `{0,±t*}` for chains uses the established loss gap (`>=0.055`), exact.
* Rank>=2 exclusion for n15,n18,n21 uses an empirical Hmax lower bound
  (hill-climb); for d<=7 Hmax is exhaustive.  No global Θ, EOH out of scope.

## Files
- `resume_scripts/01_atoms_newA.py`, `02_rank1_multicol.py`, `03_chain_depth.py`, `quick_probe.py`
- `resume_outputs/01_atoms_newA.json`, `02_rank1_multicol.json`, `03_chain_depth.json`
- `submission.json`, `submission.md`
