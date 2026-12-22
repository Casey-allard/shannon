# c7-e-w2 — Phase 79 independent additive-lattice verification

**Member:** `c7-pod-e/p79-w2` (independent verifier, Pod E entropy).
**Tree:** `tree-6be26c8968d658d3` (phase79 goal round78; brief `PHASE79_BRIEF.md`).
**Write scope:** only `runs/phase79/pod_e_entropy/members/c7-e-w2/`.
**Status:** COMPLETE. Independent construction/verification of the contiguous
additive lattice products at n24, n27, n33, n36, n39, n42 from the current
n21 D7721 factor. Five genuine R_phi improvements (n27, n33, n36, n39, n42);
n24 confirms the current record (same product; no improvement).

**Bottom line:**

- **New additive lattice records:** n27 `1.24374521450947723254…`,
  n33 `1.50598609045773441415…`, n36 `1.63438276621910552788…`,
  n39 `1.76704651382814737434…`, n42 `1.89379562033623841697…` (R_phi, Decimal130).
- **n24** `n21 D7721 (+) line(1,2,3)` = `1.09938847312176953252…` (Decimal130);
  this is the current Phase77/78 n24 record product itself (own float .1214152–.121775),
  so it is a confirmation, not a new improvement.
- All products are positive-R_phi codes (`R_phi > 0`, `R2 > 0`); no R_phi<=0 witness,
  no global/all-n lower-bound proof and no Theta(C7) claim. The certified
  corridor is unchanged: `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`
  (upper bound vartheta(C7) = 3.3176672073940954).
- **n30 avoided** as instructed (`n21+n9` would be worse than current n15^2).

## 1. Factor audit (independent reconstruction)

All factor K rows were read from the Phase-79 brief, checked to be canonical RREF,
and their kernels `D = {x in {-1,0,1}^n : Kx=0 mod 7}` were computed exactly by
three independent solvers: RREF free-variable enumeration, meet-in-the-middle,
and an F7 syndrome DP histogram. All three counts agree on every factor; the
free-variable and MITM D **sets** are identical. Hitting was checked exhaustively
over all `7^rank - 1` nonzero rowspace words for every factor (bad = 0 everywhere).

| factor | n | rank | pivots | free cols | D (free=MITM=DP) | hitting bad / nonzero | R_phi (Decimal, 18 sig.) |
|---|---:|---:|---|---|---:|---:|---:|
| n21_D7721 | 21 | 7 | [0, 1, 2, 3, 4, 7, 11] | [5, 6, 8, 9, 10, 12, 13, 14, 15, 16, 17, 18, 19, 20] | 7721 | 0 / 823542 | 0.946897810168119208 |
| n6_K6best | 6 | 2 | [0, 1] | [2, 3, 4, 5] | 11 | 0 / 48 | 0.296847404341358024 |
| n12_D153 | 12 | 4 | [0, 1, 2, 3] | [4, 5, 6, 7, 8, 9, 10, 11] | 153 | 0 / 2400 | 0.559088280289615206 |
| n15_D563 | 15 | 5 | [0, 1, 2, 5, 9] | [3, 4, 6, 7, 8, 10, 11, 12, 13, 14] | 563 | 0 / 16806 | 0.687484956050986319 |
| n18_D2069 | 18 | 6 | [0, 1, 2, 3, 5, 9] | [4, 6, 7, 8, 10, 11, 12, 13, 14, 15, 16, 17] | 2069 | 0 / 117648 | 0.820148703660028166 |
| line_123 | 3 | 1 | [0] | [1, 2] | 3 | 0 / 6 | 0.152490662953650324 |

Full per-factor Decimal metrics are in `outputs/factor_verification.json` and
`outputs/summary.json`. The n21 baseline Decimal130 R_phi reproduces the brief
Decimal100 reference to `7.1e-98` (R2 to `1.5e-98`); the float64 scalar/trie
value differs by ~`2e-14` from the brief float upper `.9468978101681209` due to
float64 summation order. **Decimal130 is used as the authoritative metric**; the
brief expected product R_phi floats are additive float sums and are matched to
`<= 6e-15` for n27..n42 (`n24` `3.5e-13`, within its documented float range).

## 2. Product verification (rank, D, full-kernel, hitting)

`K = block_diag(K_factor1, K_factor2)` with contiguous column blocks.
`rank`, `n` and `D` are additive/product; `R_phi`, `R2`, `RJ`, `Rfull`, `H-L=ln Z`,
`Ea`, `target` are additive in Decimal; `Cfull` and `Z` are multiplicative. The
EC/EL/EP per-level arrays concatenate across the two factor blocks, which is the
reason the metrics add. Exactness of the product kernel uses the block-diagonal
identity `ker(K1 (+) K2) = ker K1 x ker K2` over F7, intersected with the box
`{-1,0,1}^n`: thus `D(K) = D(K1) x D(K2)` exactly; each factor D is exact from
the three solvers.

| product | factors | n | rank | pivots | D | full-kernel certificate | hitting |
|---|---|---:|---:|---|---:|---|---|
| n24 | n21_D7721 + line_123 | 24 | 8 | [0, 1, 2, 3, 4, 7, 11, 21] | 23163 | MITM set 23163 = Cartesian; DP count 23163 = D; Cartesian D array 23163 membership=0; exact ker=ker1 x ker2 theorem | structural all-hit; brute bad=0/5764800 |
| n27 | n21_D7721 + n6_K6best | 27 | 9 | [0, 1, 2, 3, 4, 7, 11, 21, 22] | 84931 | MITM set 84931 = Cartesian; Cartesian D array 84931 membership=0; exact ker=ker1 x ker2 theorem | structural all-hit; brute bad=0/40353606 |
| n33 | n21_D7721 + n12_D153 | 33 | 11 | [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24] | 1181313 | Cartesian D array 1181313 membership=0; exact ker=ker1 x ker2 theorem | structural all-hit; factors brute bad=0 |
| n36 | n21_D7721 + n15_D563 | 36 | 12 | [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 26, 30] | 4346923 | Cartesian D array 4346923 membership=0; exact ker=ker1 x ker2 theorem | structural all-hit; factors brute bad=0 |
| n39 | n21_D7721 + n18_D2069 | 39 | 13 | [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24, 26, 30] | 15974749 | exact ker=ker1 x ker2 theorem | structural all-hit; factors brute bad=0 |
| n42 | n21_D7721 + n21_D7721 | 42 | 14 | [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24, 25, 28, 32] | 59613841 | exact ker=ker1 x ker2 theorem | structural all-hit; factors brute bad=0 |

Direct checks done where feasible:

- **n24**: full-product MITM exact set (23,163) equals the Cartesian set; independent
  F7 DP count over all 7^8 syndromes gives 23,163; full Cartesian D membership Kd=0.
  Direct float64 full-D trie and direct Decimal130 full-D trie both agree with the
  additive prediction (Decimal max abs diff `7.1e-91`; float max diff `1.6e-13`).
- **n27**: full-product MITM exact set (84,931) equals the Cartesian set; full
  Cartesian D membership Kd=0; direct Decimal130 full-D trie max diff `1.5e-89`;
  direct float64 full-D trie max diff `5.4e-13`; exhaustive product hitting bad=0
  over all 40,353,606 nonzero words.
- **n33/n36**: full Cartesian D arrays built (1,181,313 and 4,346,923 rows resp.),
  every row in `{-1,0,1}^n` with `Kd=0`; exact count = product of factor D counts;
  direct float64 full-D trie agrees with additive prediction to `5.8e-12` (n33) and
  `3.3e-11` (n36) (float64 summation/rounding; EC concat diffs `1.7e-12` / `7.3e-13`).
- **n39/n42**: no materialization of the 15,974,749 / 59,613,841-row D arrays;
  exactness is from the block-diagonal kernel theorem and the three-solver exact
  factor D sets. Hitting is the structural product argument with factor brute
  bad=0. All additive/multiplicative metric identities hold in Decimal130.

## 3. Exact product metrics (Decimal130, 18 significant digits shown)

Full 110-digit Decimal strings are in `outputs/summary.json` and
`outputs/lattice_verification.json`.

| product | Rphi | R2 | RJ | Rfull | HminusL | Ea | target | Cfull | Z |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| n24 | 1.09938847312176953 | 0.684830218285344485 | 0.497420078380532261 | -0.386924108050014969 | 2.35227708296361753 | 8.25949846996231371 | 4.86370979130661489 | 0.0113699009445718492 | 10.5094734419566002 |
| n27 | 1.24374521450947723 | 0.775533797146254566 | 0.562059886741943421 | -0.420004208060121297 | 2.64631171833406972 | 9.26564206445699153 | 5.45619013013117371 | 0.00649848684621476593 | 14.1019307175690800 |
| n33 | 1.50598609045773441 | 0.937645374175656587 | 0.667963434744526849 | -0.612579999428871833 | 3.23438098907497410 | 11.5242873903020009 | 6.78622190219970409 | 0.00208363377401789007 | 25.3906498236849966 |
| n36 | 1.63438276621910553 | 1.02861445526010584 | 0.724132708866671762 | -0.743150294196419309 | 3.52841562444542629 | 12.7238918731871942 | 7.49262412387487140 | 0.00117149586500823137 | 34.0699452418048203 |
| n39 | 1.76704651382814737 | 1.12458736370166339 | 0.787719093363455537 | -0.834309866373612722 | 3.82245025981587848 | 13.8550939310456279 | 8.15874671530836303 | 0.000659230805422035180 | 45.7160874904742902 |
| n42 | 1.89379562033623842 | 1.20715801439338301 | 0.832337734583758557 | -0.936350638277335902 | 4.11648489518633067 | 14.9905010137022264 | 8.82734548860179455 | 0.000374097219057822359 | 61.3432349422228296 |

Float64 values (from the same Decimal values) and additive prediction errors:

| product | R_phi float64 | R2 float64 | RJ float64 | Rfull float64 | H-L float64 | Ea float64 | target float64 | Cfull float64 | Z float64 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| n24 | 1.09938847312177 | 0.6848302182853445 | 0.4974200783805323 | -0.386924108050015 | 2.352277082963618 | 8.259498469962313 | 4.863709791306615 | 0.01136990094457185 | 10.5094734419566 |
| n27 | 1.243745214509477 | 0.7755337971462546 | 0.5620598867419434 | -0.4200042080601213 | 2.64631171833407 | 9.265642064456992 | 5.456190130131174 | 0.006498486846214766 | 14.10193071756908 |
| n33 | 1.505986090457734 | 0.9376453741756566 | 0.6679634347445268 | -0.6125799994288719 | 3.234380989074974 | 11.524287390302 | 6.786221902199704 | 0.00208363377401789 | 25.390649823685 |
| n36 | 1.634382766219105 | 1.028614455260106 | 0.7241327088666718 | -0.7431502941964193 | 3.528415624445426 | 12.72389187318719 | 7.492624123874871 | 0.001171495865008231 | 34.06994524180482 |
| n39 | 1.767046513828147 | 1.124587363701663 | 0.7877190933634556 | -0.8343098663736127 | 3.822450259815878 | 13.85509393104563 | 8.158746715308363 | 0.0006592308054220352 | 45.71608749047429 |
| n42 | 1.893795620336238 | 1.207158014393383 | 0.8323377345837586 | -0.9363506382773359 | 4.116484895186331 | 14.99050101370223 | 8.827345488601795 | 0.0003740972190578224 | 61.34323494222283 |

## 4. Record comparison / improvements

Old lattice records are the prior verified additive minima (sources recorded in
`outputs/lattice_verification.json`): n27 `n15 D563 + n12 D153`; n33
`n18 D2069 + n15 D563`; n36 `n18 D2069^2`; n39 `old n21 D7633 + n18 D2069`;
n42 `old n21 D7633^2`; n24 is the current Phase77/78 `n21 D7721 + line` record.

| product | new R_phi (Decimal) | old R_phi | delta new-old | R_phi improves? | R2 status |
|---|---:|---:|---:|---|---|
| n24 | 1.09938847312176953251820 | 1.0993884731214152 | +0.000000000000 | confirms current record (no change) | positive |
| n27 | 1.24374521450947723254340 | 1.2465732363406063 | -0.002828021831 | IMPROVES | positive |
| n33 | 1.50598609045773441414715 | 1.5076336597110167 | -0.001647569253 | IMPROVES | positive |
| n36 | 1.63438276621910552787545 | 1.6402974073200598 | -0.005914641101 | IMPROVES | positive |
| n39 | 1.76704651382814737434185 | 1.7808284354018356 | -0.013781921574 | IMPROVES | positive |
| n42 | 1.89379562033623841696816 | 1.9213594634836113 | -0.027563843147 | IMPROVES | positive |

All new products retain R_phi > 0 and R2 > 0; none approaches R_phi<=0 or the
n9 absolute 0.42968279. The improvements are finite-n additive-lattice record
improvements only (not an all-n proof of optimality and not a Theta(C7) proof).

### n24 confirmation detail

Our Decimal130 n24 R_phi is `1.099388473121769532518200084849…` which lies in the
documented current n24 float range `1.0993884731214152–1.099388473121775`;
the same product's own float64 full-trie value is `1.0993884731218388` (slightly
above the brief's upper float by `6.4e-14` due to summation order). The exact
additive Decimal value is authoritative; the brief spread is float64 summation-
order variation. No new n24 improvement is claimed.

## 5. Caveats / non-claims

- Purely finite-n additive lattice construction/verification from current n21
  D7721 and brief factors; no search for a better factor, no nonproduct/shear
  candidates, no all-n minimum or asymptotic claim.
- No R_phi<=0 code, no negative R2 at any verified record, no unconditional
  Theta(C7) determination. Corridor unchanged.
- R_phi/R2 are order-sensitive at ~1e-13 in float64; all reported exact numbers
  are Decimal130 computed with the same definition as prior phases, and the
  factor/additive identities were checked both algebraically (EC/EL/EP
  concatenation) and numerically (direct full-D tries where feasible).

## 6. Files and reproduction

- `scripts/p79_lib.py` — independent RREF/F7, free-variable D, MITM D, DP D,
  exhaustive hitting, float64 and Decimal130 trie metrics, Cartesian product D.
- `scripts/01_verify_p79_lattice.py` — full verification driver (all assertions).
- `scripts/02_build_deliverables.py` — builds this README and submission.json.
- `outputs/factor_verification.json` — factor K rows, D solver counts/timings,
  Dec/float stats, EC/EL/EP arrays, hitting, brief diffs.
- `outputs/lattice_verification.json` — full product records, additive predictions,
  direct trie checks, Cartesian/MITM/DP certificates, hitting, old-record deltas.
- `outputs/summary.json` — concise summary of everything.
- `outputs/run.log` — run log (`ALL ASSERTIONS PASSED`, ~74 s).

Pinned run command (from member root):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/01_verify_p79_lattice.py > outputs/run.log 2>&1
```

