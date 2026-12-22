# c7-e-w3 submission — Phase 81

**Status:** complete. **New R_phi record:** no. **Improvements found:** none.

- n27 K identity verified: rank 9, pivots [0,1,2,3,4,7,11,21,22], hitting bad 0 over all 40,353,606 nonzero words, D = 84,931 = 7721×11, MITM D27 set = D21×D6. 49/49 checks pass.
- Exact n27 R_phi = `1.243745214509477232543404229723707019466946209262027716714898409249060606802516878102006966575917` (float 1.2437452145094772). Other exact metrics in outputs/01_verify_n27.json.
- Order theorem: for any permutation pi of product D_A×D_B, R_phi/R2/RJ/Rfull split additively over the induced relative orders of A and B; interleavings are neutral. Verified on full D27 for 15 orders (max |diff| 6.4e-13).
- Exact subset DP: identity is a global R_phi optimum for n6(D11), n12(D153), n15(D563) (exact alternative-order ties exist). Fresh C++ n21 D7721 search: 41,576 evals, no R_phi improvement (exact ties only).
- n33/n36 candidate orders: all strict R_phi changes are worsenings; neutral candidates are exact ties (interleavings/block swap, n12/n15 DP-alt orders, n21 swap 9↔11). Exact identity values: n33 `1.505986090457734414147152494045588291185117068930102772737903635198563773703331...`, n36 `1.634382766219105527875453885005520847588193785310099771034507216778707139955540...`.
- Brief 79-digit R_phi field: last 3 digits are ~80-digit rounding noise (Δ 8.18e-78); float value is correct.
- Details: README.md, outputs/00_summary.json, submission.json, scripts/, outputs/. No overclaim; finite orders/searches only; corridor unchanged.
