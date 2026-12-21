# lq-p3-w09 — Heterogeneous Gao/BPZ refinement (Tandon arXiv:2608.30273): exact ledger and independent certificate re-verification

Timeline tree `tree-cf3b9aaf4be9b9c1`, tasks `lq-pod3`, shared task `task-24`.
All writes are confined to `runs/round1/pod3_blowup/agents/lq-p3-w09/`.
Environment for every Python run:
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline results

1. **Paper fetched and rule library extracted** from `https://arxiv.org/html/2608.30273`
   (PDF sha256 `34a3fea2…`, HTML sha256 `76357872…`; stripped text saved under `source/tandon_text.txt`).
   `extract_paper_rules.py` parses all 10 BPZ combining rules (`S_2a,S_2b,S_3a..S_3h`; word counts
   `20,17,58,45,48,46,53,47,47,45`), all 3 terminal codes (`K_3a,K_4a,K_4b`; `19,49,57`), and the
   8 exchange pairs of Appendix B.1. Output: `paper_rules.json`.

2. **Exact integer ledger verified** (`exact_ledger.py` → `ledger_output.json`).
   - Every extracted combining rule passes Definition 6 conditions (i)+(ii) for all 7 output labels;
     every terminal code is pairwise separated.
   - All 22 printed gadget-profile checks in Sections 3.1 and 4.2 reproduce exactly from the Gao and
     heterogeneous update formulas and the Table 6 / B.5 parameters (base profile
     `(367,8,367,322,26,19)`): `G10, G10A, G10D`, the six 15D gadgets, `G30^(6)`, `G25^(8)`,
     `G40^(8)`, `G30^L`, `Ghat30`, `Ghat25`, `G55`, the four `Phi` vectors `n6,n11,n8,n25`,
     and the `d=200` warm-up main size.
   - `M_star` is the 257-digit integer printed in Theorem 2 / Eq. (164); computed from
     `S_3b(n6,n11,n8)` and `K_4a` exactly.
   - `M_star^(1/500) = 3.2588326203532663091215390518104754376053875943219555...`, matching the
     paper's digits. **It does NOT beat the campaign baseline** `B=3.2588407547461085`:
     exact integer comparison gives
     `M_star * 10^8000 < 32588407547461085^500`
     (equivalently `root - B = -8.134392842190878…×10^-6`).
     The paper improves its own Gao/BPZ references, not the campaign's audited record.

3. **Base gadget decoded from raw public-repo coordinates and re-verified** (`decode_base_and_seed.py`
   → `base_data.json`, `base_decode_report.json`). The read-only public repo files
   `ShannonC7/SmallPowers.lean` (canonical Polak–Schrijver 367 trie, sha256 recorded) and
   `ShannonC7/TandonDataLower.lean` (BPZ base tries) were decoded by a self-written `.node/.leaf`
   trie parser. From the raw 367-point set we **computed the private pairs ourselves**: exactly 8
   endpoint-disjoint pairs `(r,q)` with `N(q)∩I={r}`. The decoded sets satisfy, by raw set checks:
   - `|I5|=367`, `|B5|=359`, `|R5|=8`, `|P^H5|=|P^V5|=8`, `|X^0_5|=322`, `|X^H_5|=26`, `|X^V_5|=19`;
   - all seven sets are independent; transversals are complementary; `X^0/X^H/X^V` are pairwise
     disjoint, `X∩N(P^H)∩N(P^V)=∅`, and the BPZ seven-family representation passes all 11 required
     separations exactly;
   - the strengthened base profile `(a,t,s,o,h,v)=(367,8,367,322,26,19)` is exact.

4. **All four nontrivial finite certificates independently recomputed from raw coordinates**
   (`verify_certificates_from_base.py` → `certificate_recheck.json`), using only exact integer set
   enumeration and 16-bin histogram convolutions (no floats, no Lean trusting, no paper values used
   until the final comparison). All match the paper exactly:
   - `q10 before exchanges = 27480`; the 8 exchanges were checked individually: each inserted word
     has exactly one confusable neighbour in `J`, namely the removed word; inserted words are
     pairwise nonconfusable; removed words are in `N(X10^0)`, inserted words are not.
   - `C1 = q10 = 27488`
   - `C2 = |J15 \ N(X15^{0,X})| = 12839823`
   - `C3 = |X15 \ N(X15^{0,X})| = 14045805`
   - `C4 = q30++ = |J30++ \ N(X30^{0,L})| = 841760069965664`
   - warm-up `q15 = |J15 \ N(X15^0)| = 12872271`
   - Table 5 seven component sizes sum to `2455726444728097` and contributions sum to
     `841760069965664`, with every printed component contribution reproduced.
   Therefore the full 500-dimensional construction is verified at the exact rule/certificate level.

5. **Campaign seed discrepancy (important for the lead).**
   `seeds/d5_M367.txt` is **not** the canonical 8-private-pair Polak–Schrijver code used by
   Itty/Gao/BPZ/Tandon: it overlaps the canonical PS set in only `10/367` points and has only
   **7** private pairs (computed exhaustively); its `T(I)` auxiliary with t=7 fails the gadget
   separation condition. The paper's gadget cannot be reproduced from the campaign seed as-is;
   the canonical PS coordinates are available in the public repo source `SmallPowers.lean` (used here).

6. **Missing data in the paper itself.** The paper prints the base profile and the exchange list but
   not raw coordinates for `I5`, the eight private pairs / transversals, or `X5`; it also prints only
   the `q` counts (not coordinate lists or compressed histograms) for `J+`, `J15`, `J30++`. From the
   paper alone those coordinates are not reconstructible. The public repo Lean data supplies the base
   coordinates, which we decoded and re-verified; all certificate counts then reproduce exactly.
   Also note: the decoded BPZ strengthened `X5` equals `T(I5)` with **two** exchanges
   `(2,4,6,3,5)->(1,5,6,3,5)` and `(5,3,6,4,2)->(4,3,6,4,1)`; the paper's Sec. 2.4.1 mentions only the
   first (Gao's original version). `T(I5)` itself gives classes `(321,26,21)` and violates the
   neutral-condition separation relative to the BPZ transversals; the second exchange repairs it.

7. **Witnesses / compact generators** (`make_witnesses.py`, `witness_manifest.json`):
   - `witness_d5_M367_canonicalPS.json`: materialized valid `d=5, M=367` discrete witness (root
     `3.257866 < B`; base code, not a record).
   - `generator_d10_M134753_I10.json`: compact generator for `G10 = Gao(G5,G5)` main code
     (`d=10, M=134753`; verified block-separation construction).
   - `generator_d15_M49495055_I15het.json`: compact generator for `G15^het` main code
     (`d=15, M=49495055`).
   - `generator_d500_Mstar.json`: compact generator/record for Tandon's `d=500` construction with
     exact `M_star`; not materialized (257 digits; `M_star` points cannot be stored).
   None beats the campaign baseline.

## Exact commands

```bash
cd runs/round1/pod3_blowup/agents/lq-p3-w09
export CUDA_VISIBLE_DEVICES=""
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error extract_paper_rules.py
$PY -B -W error decode_base_and_seed.py
$PY -B -W error exact_ledger.py
$PY -B -W error verify_certificates_from_base.py
$PY -B -W error make_witnesses.py
```

## Files

| file | purpose |
|---|---|
| `extract_paper_rules.py`, `paper_rules.json` | arXiv HTML rule/certificate extraction |
| `source/tandon_text.txt` | stripped paper text (sha256 in `paper_rules.json`) |
| `decode_base_and_seed.py`, `base_data.json`, `base_decode_report.json` | trie decoding, raw-set gadget axiom checks, private-pair computation, seed discrepancy |
| `exact_ledger.py`, `ledger_output.json` | exact rule admissibility, profile ledger, `M_star`, root and baseline comparison |
| `verify_certificates_from_base.py`, `certificate_recheck.json` | independent exact recomputation of `q10,C1,C2,C3,C4,q15` and Table 5 |
| `make_witnesses.py`, `witness_manifest.json` | witness/generator emission and hashes |
| `witness_d5_M367_canonicalPS.json` | materialized d=5 base witness |
| `generator_d10_M134753_I10.json`, `generator_d15_M49495055_I15het.json`, `generator_d500_Mstar.json` | compact generators |
| `submission.json` | campaign submission record |

## Limitations / blockers

- The 500-dimensional independent set is verified structurally and by exact certificate arithmetic,
  not materialized as a point list (the recursion has `M_star` points; the paper also gives no
  coordinate list). The largest materialized witness is the d=5 base (367 points); a compact
  generator is supplied for d=10/d=15/d=500.
- No lower-bound corridor movement: `M_star^(1/500) < B` exactly. This track yields a verified
  heterogeneous propagation engine and exact ledgers, not a new certified record.
