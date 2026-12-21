# lq-p3-w15 — Polak–Schrijver circular-graph construction and lift engine

- Campaign tree: `tree-cf3b9aaf4be9b9c1`; shared task `task-24`; pod `pod3_blowup`.
- Agent: `lq-p3-w15` (direct worker; no subagents spawned).
- Write scope: only this directory under `runs/round1/pod3_blowup/agents/lq-p3-w15/`.
- Pinned interpreter used for every run:
  `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
- No git, no installs, no GPU, no OR-Tools, no pycache/binaries. All exact record claims use Python integers (`fractions` not needed here because all witnesses are discrete integer `Z_7^D` sets).

## 1. Definitions and exact homomorphism/co-image proof

`C_{k,n}` (`n >= 2k`): vertex set `Z_n`; distinct `u,v` are adjacent iff their cyclic distance `dist_n(u,v)=min((u-v) mod n, (v-u) mod n)` is `< k`. Hence in `C_{k,n}^{\boxtimes D}`, two distinct words are adjacent iff `dist_n(x_i,y_i) < k` for all coordinates `i`; a set is independent iff every pair of distinct words has some coordinate with cyclic distance `>= k`.

**Forward co-homomorphism (`n/k <= 7/2`).** Define `phi: Z_n -> Z_7` by `phi(i) = floor(2i/k)` (no reduction needed mod 7 when `2n <= 7k`), and apply it coordinatewise. Let `i>j` be representatives in `[0,n-1]` with cyclic distance `>= k`, so `k <= i-j <= n-k`. Put `a=2i/k`, `b=2j/k`. Then:
- `floor(a)-floor(b) >= floor(a-b) >= floor(2(i-j)/k) >= 2`;
- `floor(a)-floor(b) <= a-b <= 2(n-k)/k = 2n/k - 2 <= 5`;
- `floor(a) <= floor(2(n-1)/k) <= 6` because `2n <= 7k`.

So the integer difference `d` lies in `{2,3,4,5}` and its cyclic distance in `Z_7` is `min(d,7-d) in {2,3}`. Therefore independent pairs in `C_{k,n}^D` map to independent pairs in `C_7^D`; in particular `phi` is injective on independent sets and `alpha(C_{k,n}^D) <= alpha(C_7^D)` for every `D`. This was also machine-checked exhaustively for all `2<=n<=60`, `1<=k<=n/2`, `2n<=7k` (411 pairs, all passed; see `ps382_verification.json`).

**Equality case `n/k=7/2`.** Then `2n=7k` forces `k=2m`, `n=7m`. The map `psi(a)=m*a (mod 7m)` maps independent pairs of `C_7` (cyclic distance `>=2`) to cyclic distance `m*min(d,7-d) >= 2m=k`, so `psi` maps independent sets of `C_7^D` into independent sets of `C_{2m,7m}^D`. Combined with `phi`, `alpha(C_{2m,7m}^D)=alpha(C_7^D)` for every `D`. This was checked for `m=1..8` in `ps382_verification.json`.

**When `n/k > 7/2` the proof breaks.** The upper bound `a-b <= 2n/k-2` exceeds `5` and `floor(2i/k)` can equal `7` for high representatives; the image modulo 7 can become `0` or `1` away, and the map is not even well-defined on `Z_n` if one changes representative.

## 2. Polak–Schrijver Proposition 2.1 reproduced exactly

`S = { t*(1,7,49,343,2401) mod 382 : t in Z_382 }` with `D=5`, `n=382`, `k=108`. The vector mod 382 is `(1,7,49,343,109)`.

Script `verify_ps382.py` -> `ps382_verification.json`, `ps382_verify.log`.

- **Method 1 (direct exact pairwise):** all `382*381/2 = 72,771` unordered pairs checked with Python integers; **0 bad pairs**; minimum over pairs of the maximum coordinate cyclic distance is **108**, attained at pair indices `(0,8)`. Hence `S` is independent in `C_{108,382}^5`.
- **Method 2 (subgroup/difference set, independent logic):** `S` is closed under addition and the set of all nonzero differences `x-y` equals `S\{0}` (381 distinct nonzero difference words); exact check of all 381 words gives min max-coordinate distance **108**, 0 bad. A second `numpy.int64` vectorisation of the 381 difference words also gives min 108 (all `>=108`).
- **382 vs 367:** exact integer comparisons `382 > 367`, `382^5 = 8,134,236,862,432 > 6,657,793,506,607 = 367^5`. Important: `382` is the size of `S` in `C_{108,382}^5`, **not** an independent set in `C_7^5`.

### Explicit failure of the direct map `phi(i)=floor(2i/108) mod 7`

`382/108 = 191/54 = 3.537037... > 7/2`. Two exact obstructions are recorded:

1. **Not well-defined on the cyclic group:** `378 == -4 (mod 382)`; using representative 378 gives `floor(2*378/108)=7`, hence `0 mod 7`; using representative `-4` gives `floor(-8/108)=-1`, hence `6 mod 7`. The raw floor equals 7 at `i=378,379,380,381`.
2. **Explicit confusable pair inside `S`:** `t=7` and `t=15`:
   - `S[7] = (7,49,343,109,381)`
   - `S[15] = (15,105,353,179,107)`
   - images `phi` coordinatewise: `(0,0,6,2,0)` and `(0,1,6,3,1)`
   - coordinate cyclic distances mod 7: `[0,1,0,1,1]`, maximum **1**.
   Thus the two distinct elements of `S` become **adjacent (confusable) in `C_7^5`** under the coordinatewise floor map; the direct lift is invalid.

## 3. Arithmetic-progression circular-code search (`D=5..10`)

Script `ap_search.py` -> `ap_search_results.json`, `ap_search.log`. Code family:
`S(n,r,D) = { t*(1,r,...,r^{D-1}) mod n : t in Z_n }`, with exact minimum distance
`delta = min_{t!=0} max_{j=0..D-1} dist_n(t r^j mod n, 0)`.
`S` is independent in `C_{k,n}^D` iff `k<=delta`; it lifts directly to `C_7^D` of size `n` iff `2n<=7 delta` (`n/delta<=7/2`). Every reported candidate/near-miss was recomputed with exact Python integers.

- **D=5 exhaustive** over `n=2..401`, `r=1..n//2` with `gcd(r,n)<=3` (`r` and `n-r` have equal `delta`; `gcd>=4` implies `delta<=n/4`, ratio `>=4`, impossible for `<=3.5`). Why `n<=401` suffices: any direct lift gives an independent set in `C_7^5`, whose size is at most `floor(vartheta_7^5)=401`.
  - 798 candidates with `n/delta <= 7/2`.
  - **max `n = 299`**, witnessed by `(n,r,delta)=(299,10,87)`, ratio `299/87=3.43678...`.
  - **No candidate with `n>=300`**; in particular none with `n>=368` (the minimal baseline-beating size in d=5). Kill record exact.
- **D=5 near-miss scan `n=368..401`, `3.5 < n/delta <= 3.6`:** exactly one, `(n,r)=(382,7)`, exact `delta=108`, ratio `3.537037`. `k_needed = ceil(2*382/7)=110`; shortfall `2`. Explicit violations: `t=1` has max distance `109<110`; worst `t=8` has word `8*(1,7,49,343,109) mod 382 = (8,56,10,70,108)`, coordinate distances `(8,56,10,70,108)`, max `108<110`. So it is not independent in `C_{110,382}^5` either.
- **D=6..10 bounded search** `n=2..200`, all `r<=n/2`, `gcd(r,n)<=3`: no baseline beat possible in this window because thresholds are `1198, 3904, 12721, 41455, 135093`. Max candidate sizes in this bounded window: D6 `(199,3,61)`, D7 `(200,2,64)`, D8 `(200,2,72)`, D9 `(200,2,72)`, D10 `(200,2,80)`. This D6..10 search is **not exhaustive** over the high windows (wrap-up stopped new long searches); it is a bounded deterministic sweep and is labelled as such. D=5 is exhaustive for direct AP lifts.

**Result:** no AP code found that gives a baseline-beating `C_7^D` witness. This is a kill of the simple direct AP-lift route, not of all circular-graph adaptations.

## 4. Polak–Schrijver Section 3 adaptation reproduced; local exchange checks

Script `adapt_ps382.py` -> `adaptation_results.json`, `adapt_ps382.log`, witness `lq-p3-w15-discrete_z7-d5-M367-v1.json`.
Steps: start from `S` (382), add constant word `c=(40,123,40,123,40) mod 382`, map each letter by `floor(2i/109)` (same as `floor(i/54.5)`), remove each word conflicting with another mapped word, then compute the maximum independent set in the compatible-vertex graph via SciPy/HiGHS MILP.

Exact reproduction of the paper counts:
- mapped multiset distinct words: `382`; conflict edges: `35`;
- after deleting conflicted words: `|M|=327`;
- compatible candidate graph: `71` vertices, `85` edges;
- `alpha(G)=40` (HiGHS status optimal), so `|R|=327+40=367`, `R` independent in `C_7^5`.
- `R` verified by **two exact methods**: big-integer bitmask box check and direct pairwise cyclic-Chebyshev loop; both pass, minimum pairwise max-coordinate distance is `2`.
- Set comparison to the read-only seed `seeds/d5_M367.txt`: `equal_as_sets=false`, intersection size `10` (so this is a distinct reproduction of a size-367 independent set, not a copy of the seed).
- Nearby maps with the same offset: `q=109 ->367`, `q=110 ->362`, `q=111 ->359`, `q=112 ->357`; `floor(7i/382)` -> `361`. None reaches 368.

Witness file:
- `lq-p3-w15-discrete_z7-d5-M367-v1.json`
- sha256 `0d6f4b585ca376d9a41d4c3b2cd74673da8c740254d5098bc1655441ce8a6478`
- d=5, M=367, kind `discrete_z7`, materialised.
- **Baseline comparison:** exact baseline `B=32588407547461085/10^16=3.2588407547461085`. For d=5, baseline-beating requires `M>=368`; `367` gives `367^(1/5)=3.25785... < B`. So this witness is **not** a baseline improvement.

Script `d5_exchange_checks.py` -> `d5_exchange_results.json`, `d5_exchange_checks.log`, on the seed size-367 set:
- coverage counts over `Z_7^5`: `0:0, 1:374, 2:231, 3:1504, 4:3122, 5:3681, 6:3887, 7:2787, 8:948, 9:205, 10:68`;
- exactly 7 external single-conflict vertices, each owned by a distinct word (7 plateau 1-for-1 replacements);
- **no 1-for-2 exchange**;
- **no 2-for-3 exchange** (no pair with at least 3 available mutually nonconflicting candidates);
- exploratory deterministic 1-for-1 plateau random walk (fixed seed, 13,000 accepted swaps) found no configuration admitting a 1-for-2 exchange; stopped at Round-1 wrap-up. Not a proof of no 368 in general.

## 5. Best exact result and status

- Best **newly materialised** C_7 witness: `(D,M)=(5,367)`, root `3.25785...`, below baseline; reproduced PS Section 3. No baseline-beating witness found.
- Best **verified circular-graph independent set**: PS size 382 in `C_{108,382}^5` (Prop 2.1) — verified exactly all 72,771 pairs, min distance 108 — but it does **not** lift to `C_7^5` (explicit confusable pair and non-well-defined map recorded).
- All simple AP circular-code routes killed with exact records; D=5 exhaustive to `n=401` by Lovasz bound; D=6..10 bounded only.
- Status: `computer-assisted (exact arithmetic)` + killed-family records; no baseline movement claimed.

## 6. Exact commands and file hashes

Run from this directory:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_ps382.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error adapt_ps382.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error ap_search.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d5_exchange_checks.py
```

sha256 of main deliverables:

- `verify_ps382.py` `3132337ee927a3f3e7ca7935486b8d789b580c6de743d44c05bb83645fba1387`
- `ps382_verification.json` `3f30ee184b0206739d957f384e097fa256d06125c31dcf550dfef7754916f8d3`
- `adapt_ps382.py` `dcfc0bba1645e857e1c0f35097518a7f86f124c66819f093edba38ec0e862726`
- `adaptation_results.json` `cab8b7114904c6c8e18a43eb141774e5b8c87cb77f7e20f4e60652bfafc2b313`
- `ap_search.py` `c389a3a0229efc400d47356bd844db8a5632c72695c1849eeae16481db41f1a0`
- `ap_search_results.json` `2787a4b0426418605abdd9a11e52258194d2236953ac32cc25c32c85668f9367`
- `d5_exchange_checks.py` `d8a131dd86dd7f775104e827176dcab8b9db48b4c5f149ce73b7083de88c6d93`
- `d5_exchange_results.json` `629382dfc734faec584868eb0b8f0b06f2c6085d903942eb9cd44852204cc48b`
- `exact_tools.py` `3c81dbe10369bbcc856f7e528fa1621dcdd4d4ec9183199dd4f33b2f2bdd223e`
- `lq-p3-w15-discrete_z7-d5-M367-v1.json` `0d6f4b585ca376d9a41d4c3b2cd74673da8c740254d5098bc1655441ce8a6478`
