# Phase 79 / Pod E / `c7-e-w3` (`p79-w3`) — factor audit, additive tensor verification, predicted products and old-lattice comparison

**Write scope:** only `runs/phase79/pod_e_entropy/members/c7-e-w3/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** complete. **277/277 checks pass** (155 factor audit + 80 additive theory + 42 predictions/DP).
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.

> **Headline.** All six factors (`n21 D7721`, `n6best`, `n12 D153`, `n15 D563`, `n18 D2069`, `line(1,2,3)`) independently audited: canonical RREF rows match prior records, ranks/pivots/hitting/DP weight histograms/MITM D sets all exact, and recorded metrics agree at quoted precision. The block-diagonal additive theorem was verified directly on 9 factor pairs up to `n=27` (D=86,139): `R_phi/R2/R_J/R_full/HminusL/Ea/target` additive, `C_full/Z` multiplicative, `D` exactly Cartesian, for contiguous, reversed-block and interleaved orders (Decimal-80 max additive diff `1.08e-76`). Predicted R_phi:
> **n27 1.2437452145094772**, **n33 1.5059860904577345**, **n36 1.6343827662191055**, **n39 1.7670465138281475**, **n42 1.8937956203362385** — all improve the old reported lattice records; **n24 = n21⊕line = 1.0993884731217696** is the same product as the current Phase77/78 n24 record (confirms it, no further improvement).

## 1. Factor audit (`outputs/01_factor_audit.json`, 155 checks)

Independent from-scratch GF(7)/RREF/nullspace/MITM/DP/full-scan/trie/Decimal library: `scripts/own_lib.py` (carried from my own prior w3 work, no w1/w2/w5 evaluator imported). Rows are exactly those in `PHASE79_BRIEF.md`; provenance compared against prior files:

| factor | prior-record provenance | K-row match |
|---|---|---|
| n21 D7721 | `runs/phase78/pod_e_entropy/PHASE78_BRIEF.md` (same K as Phase77 root) | exact |
| n6best | `runs/phase70/pod_e_entropy/members/c7-e-w3/scripts/factors.py` `K6MIN` | exact |
| n12 D153 | `runs/phase61/pod_s_spectral/w1_anneal_D153/README.md` | exact |
| n15 D563 | `runs/phase70/pod_e_entropy/members/c7-e-w3/scripts/factors.py` `K15_D563` (non-RREF basis) | canonical RREF equals brief rows |
| n18 D2069 | `runs/phase70/pod_e_entropy/members/c7-e-w3/scripts/factors.py` `K18_D2069` | exact |
| line(1,2,3) | `runs/phase70/pod_e_entropy/members/c7-e-w3/scripts/factors.py` `KLINE` | exact |

| factor | n | rank / pivots | D | hitting bad / nonzero | R_phi (Decimal-80) | R2 | R_J | R_full |
|---|---:|---|---:|---|---:|---:|---:|---:|
| line | 3 | 1 / [0] | 3 | 0 / 6 | 0.15249066295365032403 | 0.081251211088652982 | 0.081251211088652982 | 0.081251211088652982 |
| n6best | 6 | 2 / [0,1] | 11 | 0 / 48 | 0.29684740434135802406 | 0.171954789949563063 | 0.145891019450064143 | 0.048171111078546654 |
| n12 D153 | 12 | 4 / [0,1,2,3] | 153 | 0 / 2,400 | 0.55908828028961520566 | 0.334066366978965085 | 0.251794567452647570 | -0.144404680290203882 |
| n15 D563 | 15 | 5 / [0,1,2,5,9] | 563 | 0 / 16,806 | 0.68748495605098631939 | 0.425035448063414337 | 0.307963841574792483 | -0.274974975057751358 |
| n18 D2069 | 18 | 6 / [0,1,2,3,5,9] | 2,069 | 0 / 117,648 | 0.82014870366002816586 | 0.521008356504971891 | 0.371550226071576259 | -0.366134547234944771 |
| n21 D7721 | 21 | 7 / [0,1,2,3,4,7,11] | 7,721 | 0 / 823,542 | 0.94689781016811920848 | 0.603579007196691503 | 0.416168867291879279 | -0.468175319138667951 |

- **D verification:** full-kernel MITM for every factor; full `3^n` scan as well for n3/n6/n12 (MITM == full scan); independent syndrome-DP weight histograms equal MITM for line/n6/n12/n15/n18; for n21 four MITM splits `(10,11),(11,10),(9,12),(12,9)` agree (same D=7721 and weight histogram; DP skipped at rank 7 for memory/time). Every D row satisfies `K d=0 mod 7`, zero present, no duplicates, negation-closed.
- **Hitting:** full brute over all nonzero coefficient vectors (`7^rank-1`) plus projective-line value-class check; 0 bad for all six.
- **Metrics:** float sequential trie and Decimal-80 trie agree (max abs diff ≤ 2e-13; Decimal is authoritative for additivity). Recorded comparison: high-precision n21 Decimal tokens agree to all 80 digits (≤1e-60 checks pass); 16-digit float tokens agree ≤ ~2e-14, three 12-digit rounded n15 tokens ≤ 4.2e-13.
- **Z, C_full (Decimal-80):** line `1.341830377654358904 / 0.587847182779136149`; n6 `1.800508762396039440 / 0.335985089359850690`; n12 `3.241831803464917608 / 0.107728136768389390`; n15 `4.349988393135241807 / 0.060568737339024245`; n18 `5.836946568352739365 / 0.034083583811130306`; n21 `7.832192218161070492 / 0.019341592981391744`. Full table incl. `Ea,target,HminusL,D weight hist` in `outputs/01_factor_audit.json`.

## 2. Additive tensor theory (`outputs/02_additive_theory.json`, 80 checks)

**Theorem (exact structural identities).** For contiguous block-diagonal `K = blockdiag(K_A, K_B)` (rowspace `C_A x C_B`):
- `C_A, C_B` hitting ⇒ product hitting (bad count multiplies: only `(0,0)` is bad);
- `D(K) = D(K_A) x D(K_B)` exactly ⇒ `|D|` multiplicative, weight enumerator is the convolution;
- `Z` and `C_full` multiplicative (`p = p_A p_B`);
- `rank`/`n` additive; pivots of canonical RREF factors concatenate (shifted);
- `R_phi, R2, R_J, R_full, HminusL, Ea, target` additive **for any coordinate ordering of the product** (contiguous, reversed block, or interleaved): at each trie step only one factor's conditional collision enters, and averaging over the other factor's prefixes gives 1. The interleaving cancels. A single factor's own metrics can still depend on its internal coordinate order (e.g. n21 reversed: `R_phi` +0.6398171420, `R2` +0.4912739367, `R_J` +0.3814599213, `R_full` unchanged).

Direct verification on actual factor D sets (`n12 x n15` reproduces the old n27 record factor pair):

| pair | n | D | direct R_phi | max additive diff (float) | D MITM == Cartesian |
|---|---:|---:|---:|---:|---|
| line x n6 | 9 | 33 | 0.44933806729500847 | 3.05e-15 | True |
| n6 x n6 | 12 | 121 | 0.5936948086827165 | 1.33e-15 | True |
| line x n12 | 15 | 459 | 0.7115789432432669 | 2.39e-15 | True |
| n6 x n12 | 18 | 1,683 | 0.855935684630972 | 1.42e-14 | True |
| line x n15 | 18 | 1,689 | 0.8399756190046359 | 1.09e-14 | True |
| line x n18 | 21 | 6,207 | 0.9726393666137003 | 6.20e-14 | True |
| n6 x n18 | 24 | 22,759 | 1.1169961080014543 | 1.55e-13 | True |
| n12 x n12 | 24 | 23,409 | 1.1181765605792906 | 1.40e-13 | True |
| n12 x n15 | 27 | 86,139 | 1.246573236340618 | 6.45e-13 | (D Cartesian by construction) |

- Decimal-80 direct checks for pairs up to `line x n18`: max abs additive diff `1.08e-76`, max abs multiplicative diff `3.94e-77`.
- Ordering checks: `n6 x n6` interleaved `[0,6,1,7,...,5,11]` and `n6 x n12` interleaved are additive within ≤1.7e-14 (all seven additive metrics); reversed contiguous block order additive. Product with an internally reversed n6 factor is still additive.
- Hitting product brute-verified for rank ≤7 pairs; higher-rank pairs use the exact bad-count product argument (all factor bad counts 1 incl. zero ⇒ product bad count 1 incl. zero).
- `n12 x n15` direct R_phi `1.246573236340618` reproduces the old reported n27 record `1.2465732363406032` within 1.5e-14.

## 3. Predicted products (`outputs/03_predictions.json`, 42 checks)

All values are Decimal-80 sums/products of the audited factor metrics; float shown. **These are additive predictions; w1/w2 own full-product construction/evaluation.**

| n | product | rank | pivots | D | predicted R_phi | brief expected | diff vs brief | R2 | R_J | R_full |
|---:|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 24 | n21+line | 8 | [0,1,2,3,4,7,11,21] | 23,163 | 1.0993884731217696 | 1.0993884731214152 | +3.54e-13 | 0.6848302182853445 | 0.4974200783805323 | -0.3869241080500150 |
| 27 | n21+n6 | 9 | [0,1,2,3,4,7,11,21,22] | 84,931 | 1.2437452145094772 | 1.2437452145094792 | -2.00e-15 | 0.7755337971462546 | 0.5620598867419434 | -0.4200042080601213 |
| 33 | n21+n12 | 11 | [0,1,2,3,4,7,11,21,22,23,24] | 1,181,313 | 1.5059860904577345 | 1.5059860904577404 | -6.00e-15 | 0.9376453741756566 | 0.6679634347445268 | -0.6125799994288719 |
| 36 | n21+n15 | 12 | [0,1,2,3,4,7,11,21,22,23,26,30] | 4,346,923 | 1.6343827662191055 | 1.6343827662191077 | -2.22e-15 | 1.0286144552601058 | 0.7241327088666718 | -0.7431502941964193 |
| 39 | n21+n18 | 13 | [0,1,2,3,4,7,11,21,22,23,24,26,30] | 15,974,749 | 1.7670465138281475 | 1.7670465138281508 | -3.33e-15 | 1.1245873637016635 | 0.7877190933634556 | -0.8343098663736127 |
| 42 | n21+n21 | 14 | [0,1,2,3,4,7,11,21,22,23,24,25,28,32] | 59,613,841 | 1.8937956203362385 | 1.8937956203362418 | -3.33e-15 | 1.2071580143933830 | 0.8323377345837586 | -0.9363506382773359 |

| n | HminusL | Ea | target | Z | C_full |
|---:|---:|---:|---:|---:|---:|
| 24 | 2.3522770829636177 | 8.259498469962313 | 4.863709791306615 | 10.509473441956601 | 0.01136990094457185 |
| 27 | 2.6463117183340697 | 9.265642064456992 | 5.456190130131174 | 14.101930717569080 | 0.006498486846214766 |
| 33 | 3.234380989074974 | 11.524287390302002 | 6.786221902199704 | 25.390649823684996 | 0.002083633774017890 |
| 36 | 3.5284156244454263 | 12.723891873187194 | 7.492624123874871 | 34.06994524180482 | 0.0011714958650082313 |
| 39 | 3.8224502598158785 | 13.855093931045628 | 8.158746715308363 | 45.71608749047429 | 0.0006592308054220352 |
| 42 | 4.116484895186331 | 14.990501013702227 | 8.827345488601795 | 61.34323494222283 | 0.0003740972190578224 |

Brief expected R_phi tokens agree with our Decimal sums within `3.54e-13` (n24 float-direct lower end) and ≤6e-15 for n27–n42. Full 80-digit Decimal values in `outputs/03_predictions.json`.

## 4. Old reported lattice records and which products improve

Searched prior outputs (phase70/75/76/77/78 tables and READMEs); old reported values and provenance:

| n | old reported R_phi | old D | old factors | provenance | new predicted | delta | improves? |
|---:|---:|---:|---|---|---:|---:|---|
| 24 | 1.0993884731214152 | 23,163 | n21 D7721 + line | Phase77/78 CURRENT record = **this same product** | 1.0993884731217696 | +3.54e-13 (inside its range) | **no new improvement; confirms current record** |
| 27 | 1.2465732363406032 | 86,139 | n15 D563 + n12 D153 | Phase70 w1/w2/w3; Phase75 w2 DP | 1.2437452145094772 | -0.0028280218311 | **YES** |
| 33 | 1.5076336597110167 | 1,164,847 | n18 D2069 + n15 D563 | Phase75 w2 DP (unchanged in 76–78 outputs) | 1.5059860904577345 | -0.0016475692533 | **YES** |
| 36 | 1.6402974073200598 | 4,280,761 | n18 D2069^2 | Phase75 w2 DP | 1.6343827662191055 | -0.0059146411010 | **YES** |
| 39 | 1.7808284354017636 | 15,792,677 | n21 D7633 + n18 D2069 | Phase75 w2 DP | 1.7670465138281475 | -0.0137819215736 | **YES** |
| 42 | 1.9213594634834674 | 58,262,689 | n21 D7633^2 | Phase75 w2 DP | 1.8937956203362385 | -0.0275638431472 | **YES** |

- Older n24 generations: 1.1119021558538 (Phase76 n21 D7633+line, D22,899) and 1.113170394694... (Phase75; plus 1.116996108001... Phase70) — the current n24 product improves those by -0.012513682732, but equals the current Phase77/78 record.
- **Updated old-factor DP caveat:** no phase76–78 output reported new n33/n36/n39/n42 records, so the old reported values above are the last recorded lattice minima. If one instead recomputes an old-factor DP after the Phase76 n21 improvement (n21 `.9594114929005855`, n24 `1.1119021558538`), the old minima would be n39 `1.7795601965606154` and n42 `1.9188229858011710`; the new products still improve those by `-0.0125136827325` and `-0.0250273654649`. n27/n33/n36 old minima are unchanged. All improvements are robust.
- Additive DP over current factors `{line,n6,n9,n12,n15,n18,n21,n24}` confirms the listed decompositions are the additive minima at n27,33,36,39,42 (and n24 is [24]≈[21,3], same product).
- **n30 (avoid):** `n21+n9 = 1.376580601317252` is worse than current `n15^2 = 1.374969912101974` by `+0.001610689215278`; DP min at n30 remains [15,15]. Not a record.
- (Informational only, outside assigned list: DP predicts n45 `2.046286283289536` [24,21] and n48 `2.190643024677600` [21,21,6]; pod_s covers these.)

## 5. Caveats / no overclaim

- Additive predictions are exact consequences of the verified factor metrics and the block-diagonal theorem; they do not replace w1/w2 full-product full-kernel evaluation. Our direct full-product D checks cover all listed pairs up to n=27 (D=86,139).
- Records are finite best-known values, searches finite/stochastic; no global optimum, no all-n positivity, no unconditional `Theta(C7)` claim. All predicted products have `R_phi > 0` and `R2 > 0`; far above n9 `.429682791149`; no `R_phi <= 0`, no negative-R2 witness. Corridor unchanged.
- n21 `Z` recorded float token `.218161073` differs from our Decimal `.21816107049` by 2.5e-15 (float rounding); all recorded values agree at quoted precision.

## 6. Files / reproduce

```bash
cd runs/phase79/pod_e_entropy/members/c7-e-w3
bash scripts/run_all.sh
```
- `scripts/own_lib.py` — independent GF(7)/RREF/MITM/DP/full-scan/float-trie/Decimal-80 library.
- `scripts/factors_data.py` — K rows, prior provenance pointers, recorded metrics, product/old-record specs.
- `scripts/01_factor_audit.py` → `outputs/01_factor_audit.json` (155 checks).
- `scripts/02_additive_theory.py` → `outputs/02_additive_theory.json` (80 checks).
- `scripts/03_predictions.py` → `outputs/03_predictions.json` (42 checks).
- `scripts/04_finalize.py` → `outputs/00_summary.json`, `submission.json`.
- `outputs/*.log` run logs; `submission.json` machine-readable summary.
