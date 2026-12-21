# lq-p3-w07 — Gao gadget extraction and Gao binary product from the d=5 seed

Agent `lq-p3-w07`, Pod 3 (`pod3_blowup`), tree `tree-cf3b9aaf4be9b9c1`, shared task `task-24`.
Write scope: this directory only.

## Exact commands (pinned Python, CUDA hidden)

```text
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w07
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error census.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gadget_gao.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gao_product.py
```

`census.py` ran in ~130 s (dominated by the independent direct verification of the
d=8 pairs); `gadget_gao.py` and `gao_product.py` each finish in a few seconds.
Stdout/stderr are captured in `census_stdout.txt`, `census_stderr.txt`,
`gadget_stdout.txt`, `gadget_stderr.txt`, `gao_product_stdout.txt`,
`gao_product_stderr.txt`.

## 1. Paper definitions used

Public paper only for definitions: Tandon, "Strengthening Recursive Constructions
for Zero-Error Shannon Capacity", arXiv:2608.30273 (fetched to `/tmp/tandon.html`
and text-extracted to `/tmp/tandon.txt`; never used as evidence). Definition 1
(private pair): `r in I`, `q not in I`, `N(q) cap I = {r}` where `N(q)` is the
closed confusability neighborhood `q + {-1,0,1}^d` in `C7^boxtimes d`.
Definition 2 (Gao gadget): selected `t` endpoint-disjoint private pairs
`(r_i,q_i)`; independent complementary transversals `P^H`, `P^V` (one endpoint of
each pair in each); independent `X` with `X cap N(P^H) cap N(P^V) = empty`;
`R={r_i}`, `Q={q_i}`, `B=I\R`; `X = X0 dotcup XH dotcup XV` by
`X0 = X \ (N(P^H) cup N(P^V))`, `XH = X cap N(P^H)`, `XV = X cap N(P^V)`;
profile `(a,t,s,o,h,v) = (|I|,t,|X|,|X0|,|XH|,|XV|)`.
Lemma 1 (Gao binary product): `I12=(B1 x B2) cup A_H cup A_V` with routed
families `A_H={(p,x): x in X2, p in L1(x)}`, `A_V={(y,q): y in X1, q in K2(y)}`,
and profile product
`a12=(a1-t1)(a2-t2)+t1 s2+s1 t2`, `t12=t1 o2+o1 t2`, `s12=s1 s2`,
`o12=o1 o2+(h1+v1)(h2+v2)`, `h12=h1 o2+o1 v2`, `v12=v1 o2+o1 h2`.
We rederived the independence of each block and every block pair and checked
these conditions exactly on our concrete gadget (Theorem 1 heterogeneous
refinement is noted but not needed for this deliverable).

## 2. Exact private-pair census (`census.py`, `census_results.json`)

Method A: separable `int32` cyclic box sums of `1_I` over `Z7^d` give exact
`f(q)=|N(q) cap I|`; private neighbors are `q not in I` with `f(q)=1`; the
unique centre is recovered by `d` further exact integer box sums of weighted
indicators. Method B: for every private pair, direct enumeration of
`q+{-1,0,1}^d` against the Python set of `I` (base-7 keys) confirms intersection
`{r}`. All arithmetic is integer; no floating point is used for the census.

| d | M | `f(q)=1`, q outside I (private pairs) | distinct centres | centre multiplicity |
|---:|---:|---:|---:|---|
| 4 | 108 | 6 | 6 | 1:6 |
| 5 | 367 | **7** | 7 | 1:7 |
| 6 | 1118 | 219 | 214 | 1:209, 2:5 |
| 7 | 3686 | 1261 | 1257 | 1:1253, 2:4 |
| 8 | 12143 | 2194 | 1866 | 1:1540, 2:324, 3:2 |

Additional histogram data (`k -> #{q: f(q)=k}`) and all pairs are in
`census_results.json`.

**Key finding / discrepancy.** The literature statement quoted in the task is
that the Polak–Schrijver 367-code has exactly 8 single-neighbour vertices
(`t=8`). Our campaign seed `seeds/d5_M367.txt` has exactly **7** private
neighbors outside `I`, with 7 distinct centres (`t=7`). The private-pair count is
a graph invariant, so this seed is not isomorphic to the t=8 PS/Gao base code.
Consequently the paper's `(367,8,367,322,26,19)` / `(367,8,367,321,26,20)`
base gadget cannot be extracted from this seed. The seven d=5 pairs are:

```text
r0=(4,3,3,4,4) q0=(4,3,2,5,4)
r1=(5,2,0,5,4) q1=(5,2,1,5,4)
r2=(5,3,1,0,5) q2=(5,3,0,0,5)
r3=(5,4,2,2,6) q3=(5,4,2,3,0)
r4=(5,6,3,6,3) q4=(5,6,2,0,3)
r5=(6,5,0,1,4) q5=(6,5,1,0,4)
r6=(6,6,1,2,0) q6=(6,6,1,3,0)
```

## 3. Extracted Gao gadget (`gadget_gao.py`, `gadget.json`)

We enumerated all `3^7` partial choices/orientations of the 7 pairs. 1322 give
independent complementary transversals `P^H,P^V`. For each we searched
translations of `I` as candidate auxiliary sets `X=(I+c)\Z` where
`Z=N(P^H) cap N(P^V)`. The selected gadget:

- selected pair indices `{0,3,4,6}`, orientation state `(1,0,0,1,1,0,1)`;
  `t=4`, `R` = the four corresponding centres, `Q` the four private neighbors;
- `P^H` = the four first endpoints, `P^V` = the other four endpoints;
  both independent by exact check;
- shift `c=(0,0,0,6,0)`, `X = I + c` (all 367 translated words; disjoint from
  `Z`, no removal needed);
- exact profile **`(a,t,s,o,h,v) = (367,4,367,349,9,9)`**
  (`X0=349`, `XH=9`, `XV=9`).

All gadget conditions were verified by exact enumeration (`gadget.json`
`"checks"` all true): I independent; 7 private pairs endpoint-disjoint;
`P^H,P^V` independent and complementary; `X` independent;
`X cap N(P^H) cap N(P^V) = empty`; profile sizes sum correctly.
The gadget file lists `I`, all 7 private pairs, `R,Q,P_H,P_V`, `X,X0,XH,XV`,
the 1322 valid partial orientations, and the profile.

Search summary (for context, not needed to re-run): across partial gadgets the
best `s=367` at `t=4` gives profile `(367,4,367,349,9,9)`; other t values give
smaller immediate sizes (`t=3`: `(367,3,367,356,6,5)`, `t=2`: `(367,2,367,360,3,4)`,
`t=1`: `(367,1,367,364,1,2)`). The full-7-pair orientations can only reach
overlap >=6 with translations of `I`, so `s<=361`; hence we deliberately use a
t=4 partial gadget.

## 4. Gao binary product (`gao_product.py`, `results.json`)

Concrete two-copy product, blocks
`B1 x B2` (363x363=131769), `R1 x X2^0`, `P_H1 x X2^H`, `P_V1 x X2^V`,
`X1^0 x R2`, `X1^H x P2^V`, `X1^V x P2^H`. Every block is a Cartesian
product of independent sets; for every pair of blocks either the first-coordinate
sets or the second-coordinate sets are cross-independent (all 21 block pairs
recorded in `results.json`/compact JSON). This is an exact block-lemma
certificate for all `134705` product words.

Result profile: `(134705, 2792, 134689, 122125, 6282, 6282)`.

- **d=10, M=134705**: exact discrete `Z7^10` witness, materialized in
  `lq-p3-w07-discrete-d10-M134705-v1.json` (sha256
  `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`), plus a
  compact generator in `lq-p3-w07-compact-gao-d10-M134705-v1.json` (sha256
  `36b263c5ced38e7920af2a4f5ffae217116e276f43304adc7e9f550f7436eb80`).
  Exact comparison: `134705 > 367^2 = 134689` (**+16 words over pure Cartesian
  product**). It is **below** the certified baseline: minimal integer needed at
  d=10 is `135093`; exact `134705*10^160 > 32588407547461085^10` is **False**
  (shortfall 388... in the normalized integer). Root `3.257904665615056271977961116196`.
- Doubling sequence from the gadget (all exact big-integer profiles):
  d=20 `M=18153142945`; d=40 `M=329985260296735465025`; d=160, 320, 640, 1280
  all recorded in `results.json`. Every entry has `beats_baseline=False` and
  `beats_pure_cartesian_product=True` (up to d=1280; rate peaks around
  3.2584178 at d=320 then declines).
- Paper-style tree `5,10,15,25,50,100,200` gives d=200
  `M=398558603216361390642468573068...` (full integer in `results.json`), also
  `beats_baseline=False`, `beats_pure=True`.

## 5. Honest blocker / limitations

1. The campaign d=5 seed has only 7 private pairs, so the paper's t=8 Gao base
   gadget cannot be reproduced from it. Our best extracted profile is
   `(367,4,367,349,9,9)`, weaker than the paper's base profiles.
2. The Gao binary lift at d=10 is a genuine improvement over pure Cartesian
   product `367^2`, but **does not beat the certified baseline**
   `3.2588407547461085`: threshold at d=10 is 135093 and our M=134705. All
   recursive iterates computed (d=20..1280, d=200 tree) also remain below the
   baseline. This is consistent with the paper's own numbers: even its strongest
   reported Gadget/Gao constructions are `3.2588xxxx < 3.2588407547461085`.
3. No full pair-list files for d>=20 (sizes are astronomically large); only the
   exact profile arithmetic and block-lemma proof are provided. d=10 is fully
   materialized (134705 points).
4. `verify_witness.py` was not written before the hard sync; exact verification
   is embedded in `gadget_gao.py` and `gao_product.py` (both assert all block
   conditions and the materialized set equality/count). Re-running those scripts
   reproduces all assertions.

## 6. Files and hashes

- `census.py`, `gadget_gao.py`, `gao_product.py` — scripts.
- `census_results.json` sha256 `474de1ec899ba5f01835593d6f33fd56e1833ac2b1acf3d42f52843dfcfdef41`.
- `gadget.json` sha256 `d400153de297f61d535ff5fbcd5cabd3ec65cf6d63a647ab375a750c1c98a3c1`.
- `results.json` sha256 `09d6c546a99375505f87a28874f66a11a927f4041df0c0b11f475732015306ce`.
- `lq-p3-w07-discrete-d10-M134705-v1.json` sha256 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`.
- `lq-p3-w07-compact-gao-d10-M134705-v1.json` sha256 `36b263c5ced38e7920af2a4f5ffae217116e276f43304adc7e9f550f7436eb80`.
- `submission.json`, stdout/stderr logs, `hashes.txt`.

Status: `computer-assisted (exact arithmetic)`; finite candidate witness verified
by exact block lemma; no baseline-beating corridor move claimed.
