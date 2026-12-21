# lq-p2-w21 — d=14 subgroup-quotient audit (`Z_7^14 / H`)

**Agent:** `lq-p2-w21` (Pod 2 worker). **No record found.**
**Allowed status:** `computer-assisted (exact arithmetic)` for the finite-field
counts, exhaustive local block scan, and compressed certificate; the k=9
existence question remains open (heuristic search only).

## Main findings

1. **Correct random-H expected counts.** For a uniformly random `(14-k)`-row
   parity-check matrix `A`, `H=ker(A)` has dimension `k`, and
   `E[|(H∩B)\{0}|] = (3^14-1)/7^(14-k)` (equivalently `(3^14-1)/7^r`, `r=14-k`).
   The earlier brief's k=8 number was inverted. Exact values:
   - k=7 (r=7): **5.8077938857** nonzero bad vectors; because nonzero bad
     vectors occur in `±` pairs, the expected number of pairs is 2.9039, so
     validity is common (~`e^-2.904 ≈ 5.5%`), not ~0.3%.
   - k=8 (r=6): **40.6545571998** nonzero bad vectors (20.327 pairs).
   - k=9 (r=5): **284.5819003986** nonzero bad vectors (142.291 pairs).
   - Needed quotient independent-set sizes to beat d=14 threshold 15,236,456:
     k=7 -> 19; k=8 -> 3; k=9 -> 1 (a single coset `H` itself).
2. **k=7 random search (exact).** 3,000 full-rank random `7×14` parity-check
   matrices (seed 20261221) gave **170 valid H** (`H∩B={0}`), checked by exact
   exhaustive meet-in-the-middle over all `3^7 × 3^7 = 3^14` cube vectors
   (`mitm_zero_count(A)=1`). All 170 matrices are stored in
   `quotient_analysis.json`. For the first 12 valid H, the quotient was computed
   exactly over all `3^14` cube images: `|F|` in `[820987, 823015]`,
   `|G\F|` in `[528, 2556]`, and exact quotient independence number
   `α ∈ {3,4}` (max 4). Thus these lift to at most
   `4·7^7 = 3,294,172` points, far below 15,236,456.
3. **k=8 compressed exact construction (not a record).** `A = block_diag(A5,A5,A4)`
   with `A5=[[2,6,3,1,0],[1,2,4,0,1]]`, `A4=[[6,6,1,0],[5,3,0,1]]` defines a
   valid dim-8 `H`. Exact MITM over all cube vectors gives 1 zero (only `b=0`).
   The local `A4` quotient has `|F4|=41`, 8 missing cosets, and exact local
   independence number 2. Lifting two cosets gives **M = 2·7^8 = 11,529,602**
   zero-conflict points in `Z_7^14` (root ≈ `3.1945913271`), below the
   threshold; `check_bound` therefore says `beats_certified_baseline=false`.
   Certificate: `certificate_d14_k8_two_cosets.json`,
   sha256 `204254e099921ed5ad12a6a93a953e0d3a9374b73abf3f5366ade128170c6d90`.
   Basis/reps text sha256 `48721c09b7f00f3ffc67e95e16a12e40bdc3afe671e9b87af1be1842ce44fc91`.
   The certificate is compressed (`A`, two coset reps); no ~11.5M-point file was
   materialized. Expansion is `{h : A h=0} ∪ {r+h : A h=0}`.
4. **Exhaustive local r=2, n=4 scan.** All `2,850` two-dimensional subspaces of
   `F_7^4` were enumerated. `1,112` are valid (`H∩B4={0}`). Their quotient
   image sizes are `|F|=41:96, 43:64, 45:96, 47:192, 49:664`; exact local
   quotient `α` is `1` for 664 cases (`|F|=49`) and `2` for 448 cases, never
   larger. This certifies the local upper bound used for the compressed
   construction and shows local r=2/n=4 blocks cannot supply `α≥3` alone.
5. **Sampled r=2, n=5 check.** 12,000 random `2×5` matrices yielded 160 valid
   local H; all 160 had `|F|=49` (full quotient), so only the n=4 block
   contributes missing cosets in the `(5,5,4)` block decomposition.
6. **Crucial k=9 single-coset question.** k=9 requires a 5-dimensional dual
   space, equivalently 14 columns of a `5×14` matrix that are `{-1,0,1}`-
   dissociated, i.e. all `2^14=16,384` subset sums distinct in `F_7^5` (group
   size 16,807; counting does not rule this out). **No construction was found
   and no impossibility proof was obtained.** Simulated annealing on the exact
   count of nonzero `{-1,0,1}` relations reached energy **20** (best exact
   relation count 20; not valid) in 10,000-step restarts. This is a heuristic
   lower bound on search difficulty only, not an obstruction theorem.
7. **k=6 and below need too many cosets** (k=6 needs ≥130 cosets in a quotient
   of size 7^8; not searched exhaustively). No record exists in this
   agent's outputs.

## Scripts and captured outputs

All Python runs used:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`

- `analyze_quotients.py` -> `quotient_analysis.json`, `captured_analyze_quotients.txt`
  (expected counts; exact k=7 random valid-H search; exact quotient `F`/α for 12
  valid H; block k=8 setup). sha256 script
  `f6363ce2731fcbe5c1c6f232ca03cc0a93f469be11cf23da5b0bf589033712f3`.
- `local_block_scan.py` -> `local_block_scan.json`, `captured_local_block_scan.txt`
  (exhaustive 2,850 local r=2 n=4 scan). sha256 script
  `9e92e34e921fbe45365d0420f13b3bc376e250e98331ffc800cae413812ec7c5`.
- `sample_local_blocks.py` -> `local_block_n5_sample.json`,
  `captured_sample_local_blocks.txt` (12,000-trial n=5 sample). sha256 script
  `7c05533c46eb4248379a801a4d93c285035b9af1b0f7107302fa44436159984a`.
- `search_dissociated14.py` -> `dissociated14_search.json`,
  `captured_dissociated14.txt` (heuristic SA for k=9; best relation count 20).
  sha256 script `d0145b5ed6ca3ddc8a91b7ca9a2f1fc1280bb3c29a621eeb7a76873bcd1db6df`.
- `finalize_certificate.py` -> `certificate_d14_k8_two_cosets.json`,
  `certificate_d14_k8_two_cosets.txt`, `captured_certificate.txt`
  (exact MITM checks and compressed certificate; script sha256
  `9e1aa295b0012e0285c6865d07eb53e184ae3aea6c62754bbd837a7cbc3d9e34`).

## Honest bottom line

- **No candidate record** (`M >= 15,236,456`) was found.
- Best exact compressed construction: **M = 11,529,602** (not a record).
- k=7 valid H are abundant, but sampled quotient independence numbers are only
  3–4, so the needed 19 cosets look unavailable in that sample.
- k=8 needs 3 cosets; the explicit block construction gives only 2. A general
  search for non-block valid k=8 H was not completed.
- k=9 would give a huge record (7^9 = 40,353,607) if a dissociated length-14
  sequence in `F_7^5` exists; this remains **unresolved** (best heuristic
  energy 20, no proof of impossibility).
- No upper-bound bucket was revived; work is a lower-bound construction audit.
