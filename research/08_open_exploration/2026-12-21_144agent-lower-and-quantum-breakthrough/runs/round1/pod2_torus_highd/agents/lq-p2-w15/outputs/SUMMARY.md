# lq-p2-w15 — composition / product / asymptotic lift engine

**Pod:** pod2_torus_highd · **Agent:** lq-p2-w15 · **Tree:** tree-cf3b9aaf4be9b9c1 · **Shared task:** task-23

## Result

- Verified blocks harvested: **25** unique (from 29 valid witness candidates; seeds + same-pod JSON witnesses).
- Seed blocks used: d4=108, d5=367, d6=1118, d7=3686, d8=12143 (all exact `Z_7^d` independent sets, verified here).
- Additional same-pod verified blocks (20 unique beyond the 5 seeds): w05 d1=3,d2=10,d3=31,d4=105,d5=310/315,d6=961/1050,d7=3255,d8=11025,d9=33075; w06 d3=31,d4=105,d4=108,d7=3670; w09 d5=367 (mapped-seed torus); w11 d7=3686 (mapped-seed torus control); w14 d5=325,d6=1050; lead d3=32 (raw Z7 points normalized as a discrete witness and verified). 4 further candidate files were exact duplicates of a harvested block; 2 worker JSON files were malformed/partial and skipped.
- Every harvested block is below the certified baseline threshold at its own dimension, so no Cartesian product or tensor power of the harvested blocks can beat the threshold (exact integer DP confirms this).
- **No product of the harvested verified blocks at analysis time beats the certified baseline threshold in any d=5..14.**

## Best product M per d, exact threshold gap

| d | best product M | factorization | root M^(1/d) | threshold | gap (threshold−M) | beats baseline |
|---:|---:|---|---:|---:|---:|:---|
| 5 | 367 | 367(d5) | 3.257865966784 | 368 | 1 | no |
| 6 | 1,118 | 1118(d6) | 3.221614964573 | 1,198 | 80 | no |
| 7 | 3,686 | 3686(d7) | 3.232272032089 | 3,904 | 218 | no |
| 8 | 12,143 | 12143(d8) | 3.239968212767 | 12,721 | 578 | no |
| 9 | 39,636 | 108(d4) × 367(d5) | 3.242640994280 | 41,455 | 1,819 | no |
| 10 | 134,689 | 367(d5) × 367(d5) | 3.257865966784 | 135,093 | 404 | no |
| 11 | 410,306 | 367(d5) × 1118(d6) | 3.238042416300 | 440,246 | 29,940 | no |
| 12 | 1,352,762 | 367(d5) × 3686(d7) | 3.242911645231 | 1,434,689 | 81,927 | no |
| 13 | 4,456,481 | 367(d5) × 12143(d8) | 3.246840298619 | 4,675,422 | 218,941 | no |
| 14 | 14,546,412 | 108(d4) × 367(d5) × 367(d5) | 3.248070299322 | 15,236,456 | 690,044 | no |

Exact gaps of the prompt examples (from the exact DP):
- d=9: M=39,636, threshold=41,455, exact gap = 1,819, root=3.242640994279940.
- d=10: M=134,689, threshold=135,093, exact gap = 404, root=3.257865966783517.

## Threshold audit (exact Fraction arithmetic)

Minimal integer M with `M > Fraction('3.2588407547461085')**d` computed exactly; compare to `TARGETS.md`:

| d | exact floor(baseline^d)+1 | TARGETS threshold | match |
|---:|---:|---:|:---|
| 10 | 135,093 | 135,093 | yes |
| 11 | 440,246 | 440,246 | yes |
| 12 | 1,434,689 | 1,434,689 | yes |
| 13 | 4,675,422 | 4,675,422 | yes |
| 14 | 15,236,456 | 15,236,456 | yes |
| 15 | 49,653,182 | 49,653,182 | yes |
| 16 | 161,811,813 | 161,811,813 | yes |
| 5 | 368 | 368 | yes |
| 6 | 1,198 | 1,198 | yes |
| 7 | 3,904 | 3,904 | yes |
| 8 | 12,721 | 12,721 | yes |
| 9 | 41,455 | 41,455 | yes |

## Explicit product witnesses emitted and verified

| witness | d | M | kind | file | sha256 | pod2_exact | campaign verifier |
|---|---:|---:|---|---|---|---|---|
| pod2-w15-product-d5-M367-v1 | 5 | 367 | continuous_torus | `runs/round1/pod2_torus_highd/agents/lq-p2-w15/outputs/witnesses/pod2-w15-product-d5-M367-v1.json` | `fd619ea5b95a23872e36ae77aa2add4de6af7be71e26d026ca01ab149387c067` | ok | ok |
| pod2-w15-product-d6-M1118-v1 | 6 | 1,118 | continuous_torus | `runs/round1/pod2_torus_highd/agents/lq-p2-w15/outputs/witnesses/pod2-w15-product-d6-M1118-v1.json` | `eb75fa17eb4c350f0c9afb988d158ac04fadc388c3cb28c7469e74a04ff7f8be` | ok | ok |
| pod2-w15-product-d7-M3686-v1 | 7 | 3,686 | continuous_torus | `runs/round1/pod2_torus_highd/agents/lq-p2-w15/outputs/witnesses/pod2-w15-product-d7-M3686-v1.json` | `268ee6f679f743c5df62867b89a6424b52be98f13306ead89a0d620d15d41950` | ok | ok |
| pod2-w15-product-d8-M12143-v1 | 8 | 12,143 | continuous_torus | `runs/round1/pod2_torus_highd/agents/lq-p2-w15/outputs/witnesses/pod2-w15-product-d8-M12143-v1.json` | `708df855026ee88e1e77b8aa49a71bb9b8dee761ba302c6b8491ebbbbb54d267` | ok | ok |
| pod2-w15-product-d9-M39636-v1 | 9 | 39,636 | continuous_torus | `runs/round1/pod2_torus_highd/agents/lq-p2-w15/outputs/witnesses/pod2-w15-product-d9-M39636-v1.json` | `b83fb515fb7d8be9420533fff04203a4cc07cdaf160ce9450894851d3b1bbb42` | ok | ok |
| pod2-w15-control-d8-M11664-v1 | 8 | 11,664 | continuous_torus | `runs/round1/pod2_torus_highd/agents/lq-p2-w15/outputs/controls/witness_control_d8_M11664.json` | `117498f5f1dc0b7ecd2ebeebff521abc61f5fa8223ab712bc461b6a3539dd0ed` | ok | ok |

## Product engine & exact verification

- `scripts/build_product_witness.py A.json B.json --out out.json [--force-torus]`: exact pair-product builder; verifies both inputs with `tools/pod2_exact.py` primitives, writes WITNESS_FORMAT JSON with exact rational/integer coordinates, and emits an exact product certificate.
- `scripts/verify_product_spec.py spec.json`: verifies a multi-factor generator spec without materializing the product (factor sha256 + exact factor verification + exact separation/distinctness argument + exact `check_bound`).
- `scripts/expand_generator.py spec.json --out witness.json`: materializes a generator spec into an explicit witness (bounded by `--max-points`).
- `scripts/analyze_products.py`: harvests blocks, runs exact integer DP, writes all outputs, emits generator specs and explicit witnesses.

### Exact algebraic product argument

If `P_i` is a verified packing in dimension `d_i` with `M_i` points (discrete `Z_7^d` zero-conflict, or continuous torus with cyclic `L∞ ≥ 1`), map every discrete point `x` to `x/2 ∈ [0,3]^d ⊂ [0,7/2)^d` (this sends cyclic `Z_7` distance `≥2` to torus cyclic distance `≥1`). The Cartesian product is the concatenation `(φ_1(p_1),…,φ_k(p_k))` with `Π M_i` points in dimension `Σ d_i`. Distinct index tuples give distinct concatenations because each `φ_i` is injective and each `P_i` has distinct points. For two distinct tuples choose a factor `j` where the factor points differ; its verified separation gives a coordinate at cyclic distance `≥1`, which survives concatenation. Hence the product is a valid packing and certifies `Θ(C_7) ≥ (Π M_i)^(1/Σ d_i)`. The product rate is the dimension-weighted geometric mean of factor rates, so a product can beat the baseline threshold only if at least one factor block does; the DP is exact over all multisets of verified blocks with total dimension `d`.

## Harvest log

- Valid witness candidates: 29; unique blocks: 25; skipped files: 2; rejected candidates: 0.
- Rejected/skipped entries are listed in `outputs/harvest_log.json` (non-witness result JSONs are skipped by shape, never used as evidence).

## Commands (environment lock)

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
A=runs/round1/pod2_torus_highd/agents/lq-p2-w15
$PY -B -W error $A/scripts/analyze_products.py
$PY -B -W error $A/scripts/verify_product_spec.py $A/outputs/generators/<spec>.json
$PY -B -W error $A/scripts/expand_generator.py $A/outputs/generators/<spec>.json --out /tmp/<witness>.json
$PY -B -W error runs/round1/pod2_torus_highd/tools/pod2_exact.py $A/outputs/witnesses/<witness>.json
$PY -B -W error checks/verify_lower_and_quantum.py --witness $A/outputs/witnesses/<witness>.json
```



## Wrap-up notes (lead hard-sync)

### Half-grid rounding equivalence (w13, independently checked by lead)

The map `R(2x) = floor(2x + 1/2) mod 7` (coordinatewise) sends every valid continuous-torus packing in `(R/(7/2)Z)^d` to a zero-conflict `Z_7^d` code of the same cardinality `M`, while the inverse-direction embedding `x -> x/2` sends every discrete code to a valid torus packing. Hence `M_torus(d) = alpha(C7^{boxtimes d})` exactly for every `d`; continuous-torus product/tensor lifts cannot exceed the corresponding discrete-record products. This is consistent with this engine's exact DP: every harvested torus block rounds to a discrete code and all products remain below the baseline because no block at its own dimension reaches the threshold.

### Rescaling note

A valid packing with minimum cyclic `L_inf` distance `r > 1` may be uniformly shrunk by `1/r` (or dilated) with rational coordinates remaining rational, but this preserves cardinality `M` and the rate `M^(1/d)`; rescaling never increases `M` and produces no additional records.

### Product builder exercised on real worker witnesses

`scripts/build_product_witness.py` was run on two real same-pod WITNESS_FORMAT files:
`lq-p2-w14/witness_d4_M105_cyclic.json` x `lq-p2-w05/witnesses/block_d1_M3.json` -> `outputs/pair_products/pair_w14d4M105_x_w05d1M3_d5M315.json` (d=5, M=315, sha256 `c91170ef5f19e3ba04b36d0d1d394393305eab982272674a057f1261af25e4bf`), passing both `tools/pod2_exact.py` (`min_sep=1`) and `checks/verify_lower_and_quantum.py --witness` (`ok=true`). The JSON point set differs from w05's d5 M315 product because w14's d4 M105 lattice has different coordinates from w05's d4 M105 block, while cardinality and validity agree.

### Explicit-vs-generator policy actually applied

- Generator specs for all best products d=5..14 are in `outputs/generators/` and each has an `ok=true` exact implicit-product certificate in `outputs/verification/generator_d*_M*_cert.json` (all 10 verified).
- Explicit rational witnesses were materialized and fully verified by BOTH `tools/pod2_exact.py` and `checks/verify_lower_and_quantum.py --witness` for every best product with `M <= 50000` (d=5..9: M=367, 1118, 3686, 12143, 39636) plus the small control d4 x d4 -> d=8 M=11664. SHA-256 values and verification logs are in the table above and `outputs/verification/`.
- Best products with M > 50000 (d=10..14: 134689, 410306, 1352762, 4456481, 14546412) are certified by the exact generator-spec verification (factor sha256 + exact factor verification + exact product separation argument), which avoids the O(M^2) pairwise run on millions of points. `scripts/expand_generator.py` can materialize any of them within its explicit-size bound; d=10 (M=134689 < 200000) is directly expandable.
- No product beats any threshold (see table); therefore there is no threshold-beating witness to emit. All emitted witnesses are exact controls/near-miss records and all pass both independent verifiers.

### Status

`computer-assisted (exact arithmetic)` — all product records and gaps are exact integer/Fraction results; no new certified lower-bound improvement was obtained from products of the blocks available on disk at analysis time.
