# Wave 6 independent verification report

**Verifier:** w6-verifier (independent Wave-6 Verification Lead)  
**Timeline:** tree-bba8c42c2ad1a828 / task w6-verify  
**Shared task:** task-64 (claimed; completion follows this report)  
**Date:** 2026-12-17  
**Scope:** independently verify W6_G2 (`.555` tree and T20 all-s DNN proof), W6_B3 (support-87 exact point), W6_B4 (new rational lower endpoint / interval), W6_C1 (new `C1<0` point and the `Theta<0` erratum witness), and W6_SOSTAIL (ten SOS tail leaves + three stacked-class certificates).  
**Hygiene:** only `WAVE6_VERIFY.md` was written in the repository; no commit. All computation was CPU-only on `ssh wick` in `/tmp/w6verify/`; author data were read as data only and the checks below use independent scripts (no author verifier module imported).  
**No corridor claim and no admission.**

## 0. Verdict summary

| item | verdict | independent result |
|---|---|---|
| W6_G2 T20 all-s outer-face DNN certificate | **PASS (exact)** | all 3 interval certificates replay exactly: `N_a>=0`, `P_a-t_req I` exact-LDL positive, transfer slacks positive; monotonicity Sturm counts 0 and positive endpoint values reproduced; direct rational `m` endpoint values match the stored branch values |
| W6_G2 `.555` tree arithmetic | **PASS (arithmetic)** | 684 unique faces, all children present, all reachable from root, exact rationalised `q>=0`, `q|_G>0`, all `(A_s q)_r>=0`; min margin = `0.00014338607803545853 > 0` |
| W6_G2 implication `peeling tree + T20 => COP_49 at s=.555` | **FAIL (invalid Lemma 1)** | the proof of Lemma 1 has a false step (`y>=0`); explicit 2x2 counterexample and an actual failure at tree node 0. **The `.555` global proof is not established as written.** |
| W6_B3 support-87 exact point | **PASS (exact)** | exact integer KKT/feasible certificate replayed: strict lower point, `m_*=2218112/77998197 < m_B`; B comparison re-verified from the W5 B data |
| W6_B4 new rational lower endpoint / interval | **PASS (exact); minor display erratum** | 505 equality rows residual 0, 0 of 54,437 inequalities violated, 19/19 exact PSD blocks, objective exact; interval/width arithmetic exact. Printed upper fourth root `3.3065517907820695` is 8.99e-19 **below** `U^(1/4)` (use `3.3065517907820696`); exact rational interval unaffected |
| W6_C1 new `C1<0` point | **PASS (exact)** | exact rational KKT solve on support 62: all weights >0, on-support residual 0, all 281 off-support slacks >0, exact `Theta<0`, exact `C1=Theta+2Gamma=2Vh+E-Var_r<0`, tangent form positive definite; exact quoted C1 fraction reproduced |
| W6_C1 `C1>0, Theta<0` erratum witness (support 65) | **PASS (exact)** | exact KKT solve and exact statistics reproduce `C1>0, Theta<0`; tangent PD; confirms the `C1>=0 => Theta>=0` wording error |
| W6_SOSTAIL ten tail SOS-3 leaves | **PASS (exact)** | 10/10 face rebuilds, exact identities over all 4,960 monomials (0 mismatches), all Gram blocks exact-LDL positive, hashes match; 33 k=5 + 23 sample = 56 current SOS-3 leaves present |
| W6_SOSTAIL three stacked-class leaves | **PASS (exact)** | 3/3: cuts rebuilt from definition (6800/5854/5415), exact identity 0 mismatches, all X blocks exact-LDL positive, all `d>=0`, `nu>0`, hashes and rosters match |

One material problem is found: **W6_G2's Lemma 1 is false**, so the claimed exact global G2 proof at `s=555/1000` does not follow from the otherwise-correct tree data. The all-s T20 outer-face result, however, is independent of that lemma and is verified exactly.

---

## 1. W6_G2 — T20 all-s DNN PASS; `.555` global proof FAIL (invalid peeling lemma)

### 1.1 T20 all-s DNN transfer certificate: PASS (exact)

I rebuilt `W_s = I_7+s A(C_7)`, `M_s=W_s^{\otimes 2}`, and the 29-state T20 block independently (Fraction arithmetic) and recomputed `m_S(s)=1/(1^T W_SS^{-1}1)` directly at all endpoint fractions. I then replayed each of the three entries of `dnn_cert.json`:

| seg | `[a,b]` | `m0` matches direct | `m_up` matches direct | `N_a>=0` / symmetric | exact LDL `P_a-t_req I>0` | min exact pivot | transfer slack `t_req/49-(m_up-m0)` |
|---|---|---|---|---|---:|---:|---:|
| 0 | `[5549/10000,57219/100000]` | True | True | True/True | True | 0.01155986916297502 | 3.930557273107509e-7 |
| 1 | `[57219/100000,2963/5000]` | True | True | True/True | True | 0.012347330896854386 | 7.75845123356465e-8 |
| 2 | `[2963/5000,3/5]` | True | True | True/True | True | 0.013262866214625219 | 0.0007010177786906322 |

All three exact min pivots equal the `min_pivot` strings in the JSON. The intervals are contiguous and cover `[5549/10000,3/5]`, which contains `u_1=0.554958132...`. Exact Sturm counts on the W5 polynomials: `n20` (degree 62) has 0 roots on `[5549/10000,3/5]` and is positive at `3/5` (`1.2605436441991875e-8`); `n21` (degree 69) has 0 roots on `[5549/10000,5636/10000]` and is positive at `5636/10000` (`3.0433430199307547e-7`); all evaluated branch polynomials equal the directly computed rational `m` at the endpoints. Using the W5-verified switch and branch positivity (WAVE5_VERIFY §6), `m_cand` is nondecreasing. Since `M_s` is entrywise nondecreasing for `s>=0` (its entries are 0/1/s/s^2), the transfer argument `M_s-m0J = P_a + (N_a+M_s-M_a)` with `N_a+M_s-M_a>=0` is sound. **`A_s|_{T20,T20}` is copositive for every `s in [u1,3/5]`.**

### 1.2 `.555` tree arithmetic: PASS

At `s=111/200`, direct exact solve gave `m21(111/200)=0.09085463157501665`, equal to the W5 polynomial value. Tree replay:

- 684 nodes, 684 unique faces, all `F subset S20`, nonempty `G subset F`, no missing nonempty child, root `S20` present, all 684 nodes reachable from root through child edges `F\{g}`; empty child = terminal T20.
- Using the reported rationalisation `Fraction(str(v)).limit_denominator(10**6)` for `q` on indices `G+T20`: every `q>=0`, every `q_i>0` on `G`, and `(M_s q)_r - m_cand(s) sum(q) >= 0` for every `r in F union T20`, for all 684 nodes.
- Minimum exact `A_s q` margin = `0.00014338607803545853 > 0` (matches the report); bad nodes = 0.

### 1.3 The global implication fails: Lemma 1 is false

W6_G2 Lemma 1 asserts: for `q>=0` supported in `F union T` with `q|_G>0`, put `tau=min_{i in G} x_i/q_i`, `y=x-tau q`, and claims `y>=0` and hence `x^T A x >= y^T A y`. The claim `y>=0` is false whenever `q` has positive coordinates in `T20`: `tau` only bounds the coordinates in `G`, not the `T` coordinates. The report's own tree witnesses have `q_T>0` (e.g. node 0: `G=[16,24]`, all 29 `T20` entries of `q` are positive).

**Concrete 2x2 counterexample to Lemma 1.** Let `F={1}`, `T={2}`, `G={1}`, `A=[[-1,1],[1,1/10]]`. Then `A|_{T,T}=[1/10]` is copositive, `q=(1,2)>=0`, `q_1>0`, and `Aq=(1,6/5)>=0` on `F union T`. But `A` is not copositive: `x=(10,1)` gives `x^T A x=-79.9<0`; with `tau=10`, `y=(0,-19)` is not nonnegative. The missing hypothesis is not just technical.

**Failure on the actual W6_G2 witness (node 0).** Take `x` = the `G`-part of node 0's rationalised `q` and 0 on `T20`. Then `tau=1`, `y=x-q`, and `y` is negative in all 29 `T20` coordinates (most negative coordinate `-13.943134739110738`). The claimed inequality is reversed numerically: `x^T A_s x = 327.67622885526595 < 327.75971295437773 = y^T A_s y`. Thus the proof step fails on the actual data, not only on an abstract matrix.

**Consequence.** The `.555` tree does satisfy the finite inequalities recorded in §1.2, and the T20 all-s DNN certificate is valid. But Lemma 1 as written cannot turn that tree into copositivity on all of `R_+^49`. Therefore the claimed **exact global proof of G2 at `s=555/1000` is not established** by W6_G2. A corrected route would need witnesses supported on `F` only (in particular `q_T=0`, and ideally supported in `G`), or a genuinely different valid copositivity argument; no such corrected certificate is in the report. This does not affect the separately verified T20 statement or the report's own conclusion that G2 is OPEN as an all-s statement. No KILL point is claimed.

---

## 2. W6_B3 — support-87 exact point: PASS (exact)

I rebuilt `B=125 W_{3/5}^{\otimes 3}=(5I+3A(C_7))^{\otimes 3}` and used the report's support `S87` and integer numerator list (87 entries; sorted, distinct, all in 0..342):

- `sum n = 623985576 = D`; `min n = 433225 > 0`; `max n = 17744896`.
- `(B n)_i = 2218112000 = M` for every one of the 87 support indices; for all 256 off-support indices `(B n)_i - M >= 73344760 > 0` (minimum exactly `73344760`).
- `n^T B n = 1384069893952512000 = M D`, so `p^T W p = n^T B n/(125 D^2) = 2218112/77998197 = 0.028437990688425785...`; this equals the claimed `m_*`.
- Exact comparison: `m_B - m_* = 30574060984064/48516581800361432841 = 6.301775568170022e-7 > 0`, and the cross-multiplication also confirms `m_*<m_B`.
- I re-verified the old W5 B point from `inputs.json` + `exact_B60.json`: 85 positive weights sum to 1, zero exact on-support residual, positive off-support minimum slack (`7075777280/622021837253` in `125W` scaling), and `m_B=17689443200/622021837253`. The supports have 83 common indices; B-only `[286,335]`, new-only `[264,279,313,328]`, matching the report.

**Verdict: PASS.** The support-87 point is a genuine exact rational feasible point strictly below `m_B`; the refutation of `m_3(3/5)>=m_B` and the upper record `m_*` stand. This is finite-`n`, global-value open. No global `m_3(3/5)` claim is made or implied.

---

## 3. W6_B4 — new rational lower endpoint / interval: PASS (with display erratum)

Using the W4-compressed data (`A_comp`, `b_comp`, `O4`, `slices.pkl`, `cvec`) and the W3b4 FLINT environment, in a fresh process:

- `nzmix` length 3665 int64, min 0, max `1490944000000000000 = Den`, sha256 `b46e8da142a1157f56677ee7936f4f17358cf52a25b7c83478761de963059d2d` exactly as reported. It equals `(36400-1)*4096*nz + 10^10 * I` with the `nz` file (sha `145cf787...`), `I` built with the 2321 diagonal and 31 origin entries; max reconstruction difference 0.
- Pure-Python integer row loop over all 54,942 linear rows: 505 equalities residual max **0**; 54,437 inequalities max residual **0**, 0 violations, **723** tight rows (matches). `M=nzmix[compmat]` is symmetric.
- All 19 exact FLINT `fflu` blocks: 19/19 PD, `P=I`, all pivots positive; minimum pivot `29366404603466481664` at block 5 (matches). An independent Fraction LDL over the same 19 blocks also has all pivots positive (min `1.52160634299487e12`, block 18).
- Exact objective: `1+cvec^T nzmix/Den = 2175509135464963/18200000000000 = 119.533468981591373626...`; equals the claimed `L_new`.
- Exact interval arithmetic: `U-L_new=151253304254335037/46592000000000000000`, old width `4029380653215047/512000000000000000`, gain `10518571054113/2275000000000000`, ratio `2.4242355646393103` (all match). The upper endpoint `U` is the W4 exact dual already PASSed in WAVE4_VERIFY §2; I did not re-derive that dual.

**Display erratum (non-material).** High-precision fourth roots:

```text
L_new^(1/4) = 3.306529341008716655955577767045198...
U^(1/4)     = 3.306551790782069500898681503709224...
```

The report's lower display `3.3065293410087166` is a valid outward lower bound. Its upper display `3.3065517907820695` is **not** an outward upper bound: it is `8.98681503709224e-19` below `U^(1/4)`. Use `3.3065517907820696` (or the exact rational endpoint). The exact rational lower/upper bounds and all arithmetic are unaffected. **Verdict: PASS (exact).**

---

## 4. W6_C1 — new exact `C1<0` KKT point: PASS (exact)

I rebuilt `M=(5I+3A(C_7))^{\otimes 3}` and solved the exact rational KKT system on the report's 62-index support `S62` with my own rational linear solve (SymPy `DomainMatrix` over `QQ`), then evaluated all definitions exactly via integer common-denominator arithmetic.

**Exact certificate facts (S62):**

- `m=0.028736215629589969`, `125m=3.5920269536987464`; weights positive (min `1.90866032211557e-4`), sum 1, on-support residual 0 exactly, all 281 off-support slacks strictly positive (min `4.43017845643157e-3` in `125W` scaling, i.e. `3.54414276514525e-5` in `W` scaling).
- Exact statistics (agreement to all quoted digits): `E=0.50470942676577424`, `Vh=0.10232860682582265`, `Var=0.80137819822059653`, `Var_r=0.71141568022995161`, `Kuu=0.05734734783050022`; `Theta=2Vh-Var+E=-0.092011557803177005 < 0`.
- `C1=Theta+2(Vh-Kuu)=2Vh+E-Var_r=-0.0020490398125321482 < 0`; both exact formulas agree. The exact reduced fraction has 432 numerator digits (433 chars with sign) and 434 denominator digits; its string hash is `602df890b8250e740e0a3f46a6e9c055edee0e6dd01c5e2f7635a1b5dec4410a`, equal to the hash of the reduced fraction printed in W6_C1. `x+y=2.0100120576058456`.
- Exact tangent matrix on the sum-zero basis has all 61 exact LDL pivots positive (min `32.3512017129293`); the reported Bareiss pivots reproduce `min 250` and 400 bits. Thus this is an exact strict local KKT minimiser with `C1<0`, not a global minimiser (B has lower `m`).

**Support-65 erratum witness:** exact solve reproduces `m=0.028765472533236691`, all weights >0, zero on-support residual, positive off-support slack, `E=0.525595322496655`, `Vh=0.109766634100416`, `Var=0.821937105750462`, `Var_r=0.725194713688932`, `Theta=-0.076808515052974882 < 0`, `C1=+0.019933877008554726 > 0`, tangent form exact-PD (64 pivots, min LDL pivot `22.2183367232482`). Hence the stated contradiction to `C1>=0 => Theta>=0` is verified; the correct chain direction is `Theta>=0 => C1>=0 => Phi>=0`.

**Verdict: PASS (exact).** W6_C1's local KKT counterexample and erratum stand; `C1_alln` over global minimisers remains OPEN as stated. No global C1 conclusion is implied.

---

## 5. W6_SOSTAIL — tail SOS-3 leaves and three stacked-class certificates: PASS (exact)

My independent verifier rebuilt `W_1`, `W_2=W_1^{\otimes 2}`, `m=143104/1534511`, `A=W_2-m J_49`, and, for every face `I`, recomputed the exact Schur complement `Q_I` and `C_I` by Fraction Gaussian elimination (no author module imported). It rebuilt all 4,960 degree<=3 monomials and the polynomial identity from the certificate fractions, and ran exact rational LDL on every Gram block.

### 5.1 Ten tail SOS-3 leaves (W5 tail certificates)

All ten tags / face rosters / D=10^9 / `nu_int` / hash prefixes match W6_SOSTAIL §2. For every leaf: `identity bad = 0`, all blocks symmetric, `nu>0`, `X0` and all localizer `Xa` exact-LDL positive, and the canonical-JSON sha256 self-check true.

| tag | min X0 pivot | min Xa pivot | nu_int | sha256[:16] |
|---|---:|---:|---:|---|
| sample_50_k12 | 1.6601478e-5 | 2.1559300e-4 | 462942 | ac748736cfd13a46 |
| sample_64_k14 | 5.6770669e-6 | 6.1843174e-5 | 200549 | 83596e3f6e6a7332 |
| sample_65_k14 | 1.9466670e-6 | 2.5682195e-5 | 32225 | 2aa680dfd1357125 |
| sample_69_k14 | 4.4781005e-6 | 6.5710034e-5 | 416634 | 79037826ba05dc89 |
| sample_70_k14 | 5.6328225e-6 | 7.5713242e-5 | 91750 | d5deea823b4f5d47 |
| sample_72_k15 | 2.1971558e-6 | 1.1236597e-5 | 155618 | 2c291f88586eead8 |
| sample_76_k15 | 3.8062809e-6 | 5.3887461e-5 | 167393 | c2756a2301760b9f |
| sample_78_k15 | 3.3133551e-6 | 2.9021546e-5 | 285244 | 8d21148725b806bc |
| sample_80_k16 | 5.8868856e-7 | 5.2416168e-6 | 224890 | 1373a01945de0c50 |
| sample_103_k18 | 8.3641705e-7 | 6.5281974e-6 | 302838 | 2efe15e08408b857 |

All ten reproductions agree (rounding to the printed digits). The W5 cert directory now has 33 k=5 + 23 sample = 56 SOS-3 leaf files, consistent with the report's count. I did not re-enumerate exhaustive coverage; the count statement is bookkeeping.

### 5.2 Three stacked-class certificates (SOS-3 + DNN-2 + DNN-3 + cubic generator + dense-dense CP cuts)

For each face I rebuilt the exact cut set from its definition, in the report's order, and checked its length matches `d_int`:

| tag | cuts | D | nu | min d_int | min X0 pivot | min Xa pivot | sha256[:16] |
|---|---:|---:|---:|---:|---:|---:|---|
| sample_39_k10 | 6800 | 10^10 | 6504843/10^10 | 11 | 3.2239384e-9 | 1.8395762e-8 | 57c94c447150f9d1 |
| sample_56_k13 | 5854 | 3e9 | 2025991/3e9 | 7 | 1.0033309e-8 | 2.5190456e-8 | e318cf71ec0f810e |
| sample_77_k15 | 5415 | 1e9 | 780674/1e9 | 3 | 1.4200031e-8 | 2.0033494e-8 | 1f3185c83a7240d0 |

For all three: identity mismatches 0 over 4,960 monomials; all blocks symmetric; `nu>0`; all `d_int>=0` (indeed strictly positive); `X0` and all localizer `Xa` blocks exact-LDL positive; canonical-JSON sha256 equals the stored hash; face roster matches. The cut construction counts reproduce `435 + 4495 + cubicgen + cpdd` exactly (1815/55, 896/28, 470/15). Thus all three sampled faces are exact leaves in the stated stacked class, and the ten tail positive leaves are exact SOS-3 leaves. Sampled leaves remain samples; exhaustive merged coverage is unchanged and is taken from WAVE5_VERIFY/WAVE5_INTEGRATION (not re-enumerated here).

---

## 6. What was relied on from earlier verification

- W5 branch/switch/positivity cover (WAVE5_VERIFY §6) supplies the switch location and sign structure used in the W6_G2 `m_cand` monotonicity argument; I independently rechecked the derivative root counts, endpoint values, and DNN certificates.
- W4 exact dual upper bound `U` (WAVE4_VERIFY §2) is used unchanged for the W6_B4 interval; I rechecked all arithmetic of the new lower endpoint and interval.
- The exact W5 B point used for the `m_B` comparison was rechecked directly from `/tmp/w5c1/inputs.json` and `exact_B60.json`.

All new independent scripts/data are under `/tmp/w6verify/` on wick (`g2_verify.py`, `b3_verify.py`, `b4_verify.py`, `b4_construct.py`, `c1_verify.py`, `c1_exactcheck.py`, `sos_verify.py`, logs `b4.log`, `sos_all.log`). Only this report was written in the repository. No commit.

*End of WAVE6_VERIFY.md — task-64, tree-bba8c42c2ad1a828, seat w6-verifier. No commit. No corridor claim.*