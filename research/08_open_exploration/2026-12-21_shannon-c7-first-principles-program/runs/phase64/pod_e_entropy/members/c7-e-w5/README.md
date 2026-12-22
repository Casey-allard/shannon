# c7-e-w5 (p64-w5) — Phase 64 PTC audit: I_q / HminusL / R2 / Rphi, crystal values, ratios, boundedness & TRMI

**Member:** `c7-e-w5` (runner `p64-w5`, replacing unavailable c7-e-w5), Phase 64, `task-251`, tree `tree-6be26c8968d658d3`.
**Write scope:** only `runs/phase64/pod_e_entropy/members/c7-e-w5/`.
**Harness:** `scripts/ptc_phase64_audit.py`, **14/14 checks PASS**, wall ~12 s.
**Outputs:** `outputs/ptc_phase64_audit.json`, `outputs/ptc_phase64_audit.txt`, `outputs/run.log`.

## Verdict

**PASS (formulas, exact identities and sample crystal values) with caveats.**
**NOT SUPPORTED as theorems:** dimension-free boundedness of `I_q/Rphi`, uniform `Rphi>0`, or a weak-TRMI bridge. Finite audited ratios are bounded in `[17.705752, 21.618259]`; `TRMI(1/8)` is **numerically false** at the exact uniform-coset minimisers already at n3 (binding `nDelta/Iq=.09341109<.125`). Any proved `Iq<=C Rphi` with `C≈21.62` would yield only `TRMI(beta≈.04626)`, not `1/8`, and only conditionally on `Rphi>0`.

All logs natural; `u1=1/(2cos(pi/7))=.5549581320873712`, `theta=7/(1+2u1)=3.3176672073940954`, `ln7=1.9459101490553132`, `ln theta=1.1992618875800581`, `ln(1/u1)=.5888626057616797`.

## 1. Exact formulas located in prior scripts

- **`I_q` (phase60 pod_v c7-v-w1 `shannon_calib/entropy.py`, lines 247–285 incl. `I_q` at 254–258; sha256 `0255054d8521fa8b…`):**
  `Hp=entropy(p); q(x,y)=p_x p_y W_s(x,y)/m_n(s); Hq=entropy(q); Iq = 2*Hp - Hq`.
  `TRMI_margin = Delta - Iq/(8n)` (lines 265–266).
  `2Hp-Hq` equals mutual information `E_q[ln(W/m)]` only when q's marginals equal p (true at KKT/stationary minimisers such as our uniform-on-coset crystals; not arbitrary p).
- **Equivalent prior crystal formulas (all checked to <1e-12 on every audited entry):**
  `I_q = (n-k)ln7 - lnZ - target = (n-k)ln7 - sum_i E[H_i] = n ln theta - target = -target - ln m = n Lambda ln u1 - ln m`,
  with `H(p)=(n-k)ln7`, `m=Z/7^(n-k)=theta^{-n}`. Other code forms: phase63 `entropy_lib.py` line 148 `Iq=(q*log(W/m)).sum()`; phase64 pod_v w2 `60_entropy_indep.py` `Iq=n Lambda log s - log m`; phase63 `trie21.py` lines 78–82.
- **`HminusL` (`trie21.py` line 82):** `HminusL = sum_i E[H_i] - target`, `target=Ea*ln(1/u1)`, `Ea=E_p[wt]`. Since `p_d=u1^wt/Z`, **`HminusL = ln Z` identically** (max deviation over audited objects `4.4e-13`). Also `sum_i E[H_i]=H(Y|X)=lnZ+target`.
- **`R2` (`trie21.py`):** `R2 = sum_i E[-ln C_i] - target`, `C_i` collision probability of the next difference coordinate given prefix.
- **`Rphi` (`trie21.py`, `phi_collision.py`):** `Rphi = sum_i E[phi(C_i)] - target`, `phi(C)=min Shannon entropy on 7 symbols with collision C` (own two-level extremiser implementation; `phi(C)<=H(row)` verified at every node).
- Other invariants: `R_J=sum_i -ln E[C_i]-target`, `R_full=-ln(sum p_w^2)-target` (can be negative: n12 new `-.144404680290`, n9 `-.047144442521`).

### Formula caveats (flags for the brief)

1. **`sum_i E[H_i]` is not `H(X)` for uniform X on the coset.** It is `H(difference)=H(Y|X)=lnZ+target`. For these rank `k=n/3` hitting codes, `H(X)=(n-k)ln7=(2/3)n ln7`; `n ln7` is only the entropy of uniform on all `7^n`.
2. The brief's numeric `HminusL ~ n*.098011` is correct, but the displayed `ln(7/theta)` is `0.74665`, not `.098011`. Correct: `HminusL=ln Z=n ln(7^{2/3}/theta)=n((2/3)ln7-ln theta)=n*0.0980115451234841`.
3. `PHASE56_SYNTHESIS.md`'s `I(X;Y)=n(ln7-h_row)=.889492 n` is **a different channel estimate, not crystal `I_q`**: n9 `8.005428` vs audited `9.084897`; n24 `21.347808` vs `24.037187`. Do not conflate.
4. Everything below is at `s=u1`; no ratio/TRMI statement across `s in [u1,3/5]` is established by these computations.
5. The brief's parenthetical `HminusL` values for n15/n18/n21/n24 are consistent with our exact `lnZ`: 1.470173176852, 1.764207812223, 2.058242447593, 2.352277082963.

## 2. Exact-minimiser status used for the audit

For every audited linear hitting `K` (`hitting_bad=0` brute over all nonzero codewords), all `7^k` cosets of `C=K^perp` have the **same** `W_{u1}` weight sum `Z` (`max|sum-Z|<1e-11`). Hence `W_{u1} p = theta^{-n} 1` globally for `p` uniform on a coset. `W_{u1}=M^{otimes n}` with `M=I+u1 A(C7)` PSD (`eigenvalues 1+2u1 cos(2pi j/7)>=0`, zeros at j=3,4), so `p^T W p` is convex and `p` is an **exact global minimiser** with `m=theta^{-n}` and `Z=(1+2u1)^n/7^k=7^{n-k} theta^{-n}`. This reproduces the known exact identities for linear hitting codes (also in phase60 `audit_weak_trmi_linear_K.py`, sha256 `6311beb3046cd310…`). All 14 checks: `sample.expected_values`, `products.additive_values`, `products.additivity`, `identities.HminusL_lnZ`, `identities.Iq_equivalent_forms`, `identities.equitable_minimizer`, `identities.phi_le_H`, `hitting.main_and_products`, `inequalities`, `identity.G_entropy_phi_gap`, `crosscheck.pod_s_w1_factor_table`, `ratios.audited`, `trmi.claim_assessment`, `formulae.audited`.

## 3. Audited sample crystals (own evaluator; matches saved prior outputs <1e-10)

`K` matrices: n3 `[[1,2,3]]`; n6 `[[1,0,3,4,6,2],[0,1,0,3,2,0]]`; n9 C1 `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`; n12 newest D153 `[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]`.

| crystal | n,k,D | Z | Ea | target | H−L | R2 | Rφ | RJ | Rfull | **I_q** | **I_q/Rφ** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| n3 line L=(1,2,3) | 3,1,3 | 1.341830377654 | .764247963111 | .450037047006 | .294034635370 | .081251211089 | .152490662954 | .081251211089 | .081251211089 | 3.147748615734 | **20.642238382** |
| n6 K6min Rφ-min | 6,2,11 | 1.800508762396 | 1.770391557606 | 1.042517385830 | .588069270741 | .171954789950 | .296847404341 | .145891019450 | .048171111079 | 6.153053939650 | **20.728003175** |
| n9 C1 best Rφ | 9,3,41 | 2.415977352616 | 2.901287858254 | 1.708459928276 | .882103906111 | .261451487651 | .429682791149 | .202629573137 | −.047144442521 | 9.084897059945 | **21.143264862** |
| **n12 newest D153** | 12,4,153 | 3.241831803465 | 4.029036883451 | 2.372549157899 | 1.176138541482 | .334066366979 | **.559088280290** | .251794567453 | −.144404680290 | **12.018593493062** | **21.496772365** |
| n12 D133 archive adversarial | 12,4,133 | 3.241831803465 | 3.729874468589 | 2.196383598737 | 1.176138541482 | .345864341647 | .564095342254 | .283681756490 | −.005649412450 | 12.194759052224 | **21.618258721** |
| n12 D143 archive second | 12,4,143 | 3.241831803465 | 3.915972502857 | 2.305969772123 | 1.176138541482 | .346128225555 | .561071388005 | .278501176628 | −.086139700375 | 12.085172878837 | 21.539456720 |

- All factors: `hitting_bad=0` (brute n3 6, n6 48, n9 342, n12 2400 nonzero codewords).
- n3 `R2=RJ=Rfull=.081251211089`; brief n9/n12 values reproduced: n9 `Rφ .429682791149, R2 .261451487651, RJ .2026295731377, Rfull −.0471444425205574, H−L .882103906111`; n12 newest `Rφ .559088280290, R2 .334066366978, RJ .251794567452, Rfull −.144404680290`.
- D133/D143 are the archive adversarial outliers claimed by pod_s w1 / pod_v w1; both re-evaluated from their K matrices.

## 4. Audited n24 additive products (and n15/n18/n21 chain)

Products are contiguous direct sums; `D=D1×D2` Cartesian; weights add; `Z`, `Ea`, `target`, `R2`, `Rφ`, `RJ`, `Rfull`, `HminusL`, `I_q`, `Hp` all additive/multiplicative exactly as listed (`max |product−sum factors| = 3.2e-13`).

| product | n,rank,D | H−L | R2 | Rφ | RJ | Rfull | I_q | **I_q/Rφ** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| n15 D153×line | 15,5,459 | 1.470173176852 | .415317578068 | .711578943243 | .333045778541 | −.063153469202 | 15.166342108796 | 21.313646578 |
| n18 D153×K6min | 18,6,1683 | 1.764207812223 | .506021156929 | .855935684631 | .397685586903 | −.096233569212 | 18.171647432712 | 21.230155208 |
| n21 D153×C1 | 21,7,6273 | 2.058242447593 | .595517854631 | .988771071439 | .454424140590 | −.191549122811 | 21.103490553006 | 21.343151274 |
| **n24 D153²** | 24,8,23409 | 2.352277082963 | .668132733958 | **1.118176560579** | .503589134906 | −.288809360580 | **24.037186986124** | **21.496772365** |
| n24 n15×C1 | 24,8,18819 | 2.352277082964 | .676769065719 | 1.141261734392 | .535675351679 | −.110297911722 | 24.251239168741 | 21.249498198 |
| n24 D153×K6min² | 24,8,18513 | 2.352277082964 | .677975946878 | 1.152783088972 | .543576606353 | −.048062458133 | 24.324701372362 | 21.100848551 |
| n24 K6min⁴ | 24,8,14641 | 2.352277082964 | .687819159798 | 1.187389617365 | .583564077800 | +.192684444314 | 24.612215758600 | 20.728003175 |

- Brute hitting `bad=0` for n15 (16,806), n18 (117,648), n21 (823,542), n24 D153² (5,764,800 nonzero codewords). Alternative n24 products: rank8, D product exact; direct-sum hitting follows from brute-verified factors (phase63 w5 also brute-checked all three bad0).
- `n24 D153²` I_q/Rφ equals `n12 D153` exactly (`(2Iq)/(2Rφ)`); the tiny last-digit tie is numerical. All product values match brief/phase63 report/pod_s w1 within <5e-10 (deviations ≤3.1e-13).

## 5. Ratios I_q/Rφ and boundedness

- **Independently evaluated range over 29 entries** (6 factors incl. 2 adversarial, 7 products, plus all 16 pod_s w1 factor K matrices re-evaluated): **`[17.705751583682, 21.618258721113]`**.
  - **min** n9 C0 `17.705751584` (`Rφ=.516431575, Iq=9.143809173`);
  - **max** n12 D133 adversarial `21.618258721` (`Iq=12.194759052224, Rφ=.564095342254, D=133, rank4, bad0/2400`); second D143 `21.539456720`;
  - main newest record n12 D153 `21.496772365`; n24 D153² same; n15/n18/n21 in `21.23–21.34`; n9 C1 `21.143264862`; n3 `20.642238382`.
- **All 16 pod_s w1 factor K matrices** reproduce their published `Iq,Rφ,R2,RJ,Rfull,target,Ea,Z` to `<5e-9` (actual max diff `4.4e-15/3.6e-15`).
- **Finite-data claim `Iq<=22 Rφ` is true for all 29 audited entries; `C≈21.62` is the empirical max, `C=22` conservative for this finite set only.**
- **No dimension-free proof / no uniform counterexample.** For linear hitting K we have `Iq/n = Lambda ln u1 + ln theta`, `0<Lambda<=1`, so `Iq/n >= ln(theta u1)=0.6103992818183783>0` and `Iq/n <= ln theta=1.199261887580`. Therefore `sup Iq/Rφ <= C` over such a family is **equivalent to a uniform linear lower bound `Rφ >= (ln(theta u1)/C) n`** (i.e. `Rφ/n >= c >0`). Bare positivity `Rφ>0` (even if proved all n) does not imply a dimension-free C: `Rφ` could decay to 0 while `Iq` grows linearly. Observed `Rφ/n`: n3 .0508302, n6 .0494746, n9 .0477425, n12 D153 .0465907, n24 D153² .0465907; ratio increases slowly n3→n12 on base crystals. No `Rφ<=0` observed; uniform positivity remains open.
- Mixture/q adversaries (pod_s w2/w4, pod_v w4): reported lower ratios than vertices at n9 C1 (`≤20.9256`) and no `Rφ→0`; **not independently re-run here** (pure-crystal vertices audited); results not contradicted.

## 6. Weak-TRMI / bridge assessment

- Accounting identity independently checked: `G := sum_i E[H(row_i)-phi(C_i)] = HminusL - Rφ >=0`, and `I_q + Rφ + G = Hp - target` (max residual `1.4e-13`; `G` n3 `.141544`, n6 `.291222`, n9 `.452421`, n12 D153 `.617050`, D133 `.612043`, D143 `.615067`). This confirms pod_s w3's exact identity on pure crystals.
- At the exact minimisers, `n Delta = HminusL = lnZ`; `n Delta/Iq`: n3 `.093411091947`, n6 `.095573560139`, n9 `.097095641292`, n12 D153 `.097859915319`, D133 `.096446230421`, D143 `.097320787487`.
- **Weak `TRMI(1/8)` (`Delta >= Iq/(8n)`, i.e. `8 n Delta >= Iq`) FAILS:** margins `8HminusL−Iq` are n3 `−.7954715`, n6 `−1.4484998`, n9 `−2.0280658`, n12 `−2.6094852` (all negative). n3's binding `nDelta/Iq=.0934110919470123` matches phase60 `audit_weak_trmi_linear_K.py` receipt `max_beta_from_phase6_boundary=.09341109194701235`. (Phase60 also proved for every linear hitting K: `k<=n/3` so `nDelta/Iq >= ((2/3)ln7−ln theta)/ln theta =0.08172>0`.)
- **Bridge:** If one had (i) `Rφ>0` uniformly and (ii) `Iq<=C Rφ` with dimension-free C, then since `Rφ<=HminusL=nDelta`, one gets `Delta >= Iq/(C n)`, i.e. **TRMI(beta) with `beta=1/C`**. With observed `C≈21.62`, `beta≈0.046257` (C=22 → `0.045455`), **far below 1/8**. Moreover this is conditional on two unproved all-n statements and holds here only at `s=u1` for coset minimisers; it does not establish the s-window TRMI needed for the conditional Theta bound. **No boundedness/TRMI claim beyond finite-data plausibility is supported; TRMI(1/8) is refuted at these exact minimisers.**

## 7. Prior claims audited (read-only cross-check)

- **pod_s w1 factor table:** all 16 factor K matrices re-evaluated; values match `<5e-9`; D153new `21.496772364529` and D133 `21.618258721113` reproduced → **PASS**.
- **pod_v w1 `iq_phase64_audit`:** same definitions (`Iq=logM-logZ-target`, `HminusL=logZ`, Phase56 `.889492n` different channel, D133 max `21.618258721113`, D143 `21.539456720127`, no universal proof) → **PASS / consistent**.
- **pod_s w3 accounting identity & empirical C:** identity verified; observed max including D133 is `21.6183>21.5` but `<22`; universal boundedness still open → **PASS identity; finite C=22 only**.
- **pod_s w2/w4 coset/mixture searches:** not independently re-run in this w5 audit; baselines agree; verdict not contradicted; full certification would need re-run.
- **FLAG — pod_e root report is stale/incomplete on the finite max:** `PHASE64_RESULTS.md` / `POD_REPORT.md` / `BLOCKER.md` headline `I_q/Rφ in [17.7058,21.4968]`, `C_data=21.496772`, "NO outlier". The listed w1/w2/w3 rows reproduce, but the pod_e catalog omits the archive adversarial outliers **D133** (independently re-evaluated here: D=133, rank4, bad0/2400, `Rφ=.564095342254`, `Iq=12.194759052224`, ratio **21.618258721**; in phase62 `w1_deep_anneal/01_deep_state_b.json` archive and pod_s w1/pod_v w1) and **D143** (`21.539456720`). The audited finite range is therefore `[17.705751584, 21.618258721]`, the conservative finite constant is `C=22` (not `21.496772`), and `beta=1/C=.046257`. The root's no-unbounded-trend/no-proof caveats remain valid; only the max/C_data needs updating before final synthesis.
- **No new counterexample to finite `Iq<=22 Rφ`**; D133/D143 are high-ratio outliers below 22, not blow-ups. No `Rφ≤0`, no negative `R2` among main audited; negative-`R2` D149/D171 orders re-evaluated in cross-check (`Rφ` still positive, ratios `18.35–19.50`, lower not higher).

## 8. Reproduce

```bash
cd runs/phase64/pod_e_entropy/members/c7-e-w5
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/ptc_phase64_audit.py
```

Files: `README.md`, `submission.json`, `scripts/ptc_phase64_audit.py` (main independent evaluator/harness), `scripts/probe_kkt.py` (early KKT/coset probe), `outputs/ptc_phase64_audit.json/.txt`, `outputs/run.log`.
