# c7-e-w2 — Phase 63: new n15/n18/n21/n24 tensor-product R_phi records from newest n12 D153 `.559088280290`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-248`) |
| Target | independent construction/verification of n15/n18/n21/n24 tensor products: exact rank/hitting/D/Rphi/R2/additivity; report new records/old comparison |
| Status | **NEW PRODUCT RECORDS VERIFIED** — using newest n12 D153 record (`R_phi=.5590882802896164`, D153): n15=D153⊕line `Rphi=.7115789432432664` (D459); n18=D153⊕K6_Rphimin `Rphi=.8559356846309742` (D1683); n21=D153⊕K9_C1 `Rphi=.9887710714387481` (D6273); n24=D153² `Rphi=1.1181765605792284` (D23409). All ranks/hitting/D exact; additivity matches to≤4e−15; all improve old records (n24 new). |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_tensor_products.py`, `outputs/01_tensor_products.json` |

---

## 0. Components (independently verified exact D-trie)

| component | n | D | R2 | R_phi | R_J | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| newest n12 D153 | 12 | 153 | .3340663669789663 | **.5590882802896164** | .2517945674526336 | −.1444046802902026 |
| line `(1,2,3)` | 3 | 3 | .0812512110886529 | .1524906629536504 | .0812512110886529 | .0812512110886526 |
| K6 Rphi-min | 6 | 11 | .1719547899495635 | .2968474043413580 | .1458910194500644 | .0481711110785468 |
| n9 C1 Rphi-min | 9 | 41 | .2614514876514813 | .4296827911491303 | .2026295731376699 | −.0471444425205578 |

n12 D153 rows `[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]`
verified rank4/hitting bad0/D153/R2/Rphi/RJ/Rfull from Phase61/62 record.

## 1. Products (direct sum K, literal tensor p=⊗p_i; D=Cartesian product)

| product | n | rank | D (expected) | R2 | R_phi | improvement vs old Rphi |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| n12new ⊕ line | 15 | 5 | **459** (=153×3) | .4153175780676195 | **.7115789432432664** | **.0101650279195038** (old .7217439711627702) |
| n12new ⊕ K6_Rphimin | 18 | 6 | **1683** (=153×11) | .5060211569285311 | **.8559356846309742** | **.00342989766728996** (old .8593655822982642) |
| n12new ⊕ n9_C1 | 21 | 7 | **6273** (=153×41) | .5955178546304474 | **.9887710714387481** | **.01016502791925189** (old .998936099358) |
| n12new ⊕ n12new | 24 | 8 | **23409** (=153²) | .6681327339579282 | **1.1181765605792284** | **new n24 product record** |

- **D sizes** match Cartesian products of component D exactly
  (459,1683,6273,23409); full D-trie evaluated directly for all four
  products (n24 D23409 depth24, 0.375 s).
- **Rank** verified: 5,6,7,8; direct sums of hitting components.
- **Hitting:** direct-sum structural proof (any nonzero codeword has a
  nonzero component, each component hits {3,4}); additionally brute
  vectorized over all nonzero codewords for n15 (16806, bad0) and n18
  (117648, bad0). n21/n24 structural; D product exact.
- **Additivity verified numerically:**
  R2/Rphi/RJ/Rfull/target product sums match full product D-trie to
  ≤4.44e−15 (Rphi differences n15 −4.4e−16, n18 −2.2e−16, n21
  +1.3e−15, n24 −4.4e−15).
- Old-record note: new records use newest n12 D153 `.5590882802896164`;
  n15 `.7115789432432664` beats prior `.7217439711627702` (which used older
  D141), n18 `.8559356846309742` beats `.8593655822982642` (n9C1²), n21
  `.9887710714387481` beats `.998936099358` (D141⊕n9C1); n24 is a new
  product benchmark.
- All R2/Rphi positive; no Rphi≤0; R_phi values still above n9
  `.429682791149`; R2 n18/n21/n24 positive; R2 at n12new `.334066` is the
  same negative-R2-refuted context (no new negative R2 here).

## 2. Coverage / limits

- Four products constructed explicitly from independent component D-tries;
  full product D-trie exact; additivity to machine precision; rank/hitting
  verified (brute n15/n18 + structural n21/n24).
- Fixed component order (n12new first then line/K6/n9/n12new); no order
  optimization beyond this; no other product partitions scanned (e.g.
  n15 old D141⊕line comparison only); no exhaustive n24 factorization
  search. No exact rational/interval certificate; no all-n proof; no
  unconditional Theta claim; EOH out of scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase63/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_tensor_products.py
```

| file | content |
| :--- | :--- |
| `scripts/01_tensor_products.py` → `outputs/01_tensor_products.json` | components verified; D Cartesian products; product D-trie exact R2/Rphi/RJ/Rfull/target; rank/brute hitting n15/n18/structural; additivity diffs; old comparisons |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- **New verified tensor-product records:** n15 `.7115789432432664` (D459,
  rank5), n18 `.8559356846309742` (D1683, rank6), n21 `.9887710714387481`
  (D6273, rank7), n24 `1.1181765605792284` (D23409, rank8), all from
  newest n12 D153 `.5590882802896164`; R2 `.415317578068`,
  `.506021156929`, `.595517854630`, `.668132733958` respectively.
- Additivity exact to ≤4.4e−15; hitting brute n15/n18 bad0 + structural
  n21/n24; all Rphi positive/above n9; no Rphi≤0; no negative R2 new.
- Fixed component order; no exhaustive n24 partition scan; no exact
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
