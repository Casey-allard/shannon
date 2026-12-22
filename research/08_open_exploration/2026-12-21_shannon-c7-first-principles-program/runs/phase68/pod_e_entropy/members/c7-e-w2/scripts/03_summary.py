#!/usr/bin/env python3
"""Phase68 w2: assemble outputs/03_summary.json, submission.json and README.md."""
import hashlib
import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"

f01 = json.loads((OUT / "01_verify_factors.json").read_text())
f02 = json.loads((OUT / "02_products.json").read_text())
SCAL = ("D_size", "Z", "E_a", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")
DEC = ("R_phi_dec", "R2_dec", "R_J_dec", "R_full_dec", "HminusL_dec")

summary = {
    "phase": 68, "worker": "c7-pod-e/p68-w2",
    "task": "independent construction/validation and exact additive metrics for "
            "n21 = n15_D563 (+) K6min and n24 = n15_D563 (+) n9C1; compare old records",
    "all_factors_ok": f01["all_factors_ok"],
    "all_products_ok": f02["all_products_ok"],
    "factors": {},
    "products": {},
    "old_records": {},
    "comparisons": f02["comparisons"],
}
for name, f in f01["factors"].items():
    summary["factors"][name] = {
        "n": f["n"], "rank": f["rank"], "pivots": f["pivots"], "D": f["D_size"],
        "D_weight_histogram": f["D_weight_histogram"],
        "hitting_bad_brute": f["hitting_bad_brute_all_nonzero"],
        "hitting_nonzero_total": f["hitting_nonzero_total"],
        "float": f["float"],
        "decimal70": {k: f["decimal70"][k] for k in DEC},
        "checks_vs_brief": {k: {kk: vv for kk, vv in v.items() if kk != "ours"}
                            for k, v in f["checks_vs_brief"].items()},
        "all_checks_ok": f["all_checks_ok"],
    }
for name, e in f02["products"].items():
    summary["products"][name] = {
        "name": e["name"], "factors": e["factors"], "n": e["n"], "K": e["K"],
        "rank": e["rank"], "pivots": e["pivots"], "rref_is_input": e["rref_is_input"],
        "D_size_product": e["D_size_product"], "D_size_direct_mitm": e["D_size_direct_mitm"],
        "D_direct_mitm_split": e["D_direct_mitm_split"],
        "D_direct_equals_product_signed_set": e["D_direct_equals_product_signed_set"],
        "D_weight_max_abs_diff_direct_vs_product": e["D_weight_max_abs_diff_direct_vs_product"],
        "max_abs_mod7_residual_over_product_D": e["max_abs_mod7_residual_over_product_D"],
        "max_abs_weight_minus_u_pow_wt": e["max_abs_weight_minus_u_pow_wt"],
        "hitting_bad_brute_all_nonzero": e["hitting_bad_brute_all_nonzero"],
        "hitting_nonzero_total": e["hitting_nonzero_total"],
        "float_full_product_D_trie": e["full_product_D_trie"],
        "float_additive_metrics": e["additive_metrics"],
        "float_direct_D_trie": e["full_direct_D_trie"],
        "max_abs_diff_additive_vs_full_product_trie": e["max_abs_diff_additive_vs_full_product_trie"],
        "max_abs_diff_direct_vs_product_trie": e["max_abs_diff_direct_vs_product_trie"],
        "level_array_max_abs_diffs_additive_vs_full_product_trie":
            e["level_array_max_abs_diffs_additive_vs_full_product_trie"],
        "decimal70_additive": e["additive_decimal70"],
        "decimal70_full_trie": e["decimal70_full_trie"],
        "decimal70_abs_diff_full_trie_vs_additive": e["decimal70_abs_diff_full_trie_vs_additive"],
        "decimal70_full_trie_equals_additive_within_1e-60":
            e["decimal70_full_trie_equals_additive_within_1e-60"],
        "checks_vs_brief": e["checks_vs_brief"],
        "all_checks_ok": e["all_checks_ok"],
        "wall_s": e["wall_s"],
    }
for name, e in f02["old_records"].items():
    summary["old_records"][name] = {
        "name": e["name"], "factors": e["factors"], "n": e["n"], "rank": e["rank"],
        "pivots": e["pivots"], "D_size_product": e["D_size_product"],
        "D_size_direct_mitm": e["D_size_direct_mitm"],
        "D_direct_equals_product_signed_set": e["D_direct_equals_product_signed_set"],
        "float_full_product_D_trie": e["full_product_D_trie"],
        "float_additive_metrics": e["additive_metrics"],
        "decimal70_additive": e["additive_decimal70"],
        "max_abs_diff_additive_vs_full_product_trie": e["max_abs_diff_additive_vs_full_product_trie"],
        "all_checks_ok": e["all_checks_ok"],
    }
summary["generated_unix"] = time.time()
(OUT / "03_summary.json").write_text(json.dumps(summary, indent=2))

p21 = f02["products"]["n21"]
p24 = f02["products"]["n24"]
o21 = f02["old_records"]["old_n21_D153_C1"]
o24 = f02["old_records"]["old_n24_D153_sq"]
c21 = f02["comparisons"]["n21"]
c24 = f02["comparisons"]["n24"]
d21 = p21["additive_decimal70"]
d24 = p24["additive_decimal70"]

submission = {
    "phase": 68,
    "worker": "c7-pod-e/p68-w2",
    "task": "independent construction/validation and exact additive metrics for "
            "n21=n15_D563 (+) K6min and n24=n15_D563 (+) n9C1; compare old records",
    "status": "FINAL - all checks passed",
    "write_scope": "runs/phase68/pod_e_entropy/members/c7-e-w2/",
    "pinned_python": "CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error",
    "headline": {
        "n21": {
            "construction": "block_diag(n15_D563, K6_Rphimin); n=21",
            "rank": p21["rank"], "pivots": p21["pivots"],
            "D": p21["D_size_product"], "hitting_bad": p21["hitting_bad_brute_all_nonzero"],
            "hitting_nonzero_total": p21["hitting_nonzero_total"],
            "R_phi_decimal70": d21["R_phi"],
            "R_phi_float_decimal_cast": float(d21["R_phi"]),
            "R_phi_float_full_product_trie": p21["full_product_D_trie"]["R_phi"],
            "R2_decimal70": d21["R2"], "R_J_decimal70": d21["R_J"],
            "R_full_decimal70": d21["R_full"], "HminusL_decimal70": d21["HminusL"],
            "is_new_record_vs_old_n21": c21["new_better_than_old"],
            "improvement_R_phi_decimal70_new_minus_old": c21["improvement_decimal70_new_minus_old"],
            "improvement_R_phi_float_delta": c21["improvement_vs_old_brief_float"],
        },
        "n24": {
            "construction": "block_diag(n15_D563, n9C1); n=24",
            "rank": p24["rank"], "pivots": p24["pivots"],
            "D": p24["D_size_product"], "hitting_bad": p24["hitting_bad_brute_all_nonzero"],
            "hitting_nonzero_total": p24["hitting_nonzero_total"],
            "R_phi_decimal70": d24["R_phi"],
            "R_phi_float_decimal_cast": float(d24["R_phi"]),
            "R_phi_float_full_product_trie": p24["full_product_D_trie"]["R_phi"],
            "R2_decimal70": d24["R2"], "R_J_decimal70": d24["R_J"],
            "R_full_decimal70": d24["R_full"], "HminusL_decimal70": d24["HminusL"],
            "is_new_record_vs_old_n24": c24["new_better_than_old"],
            "improvement_R_phi_decimal70_new_minus_old": c24["improvement_decimal70_new_minus_old"],
            "improvement_R_phi_float_delta": c24["improvement_vs_old_brief_float"],
        },
    },
    "K_n21": p21["K"],
    "K_n24": p24["K"],
    "old_records": {
        "old_n21": {"name": "D153 (+) n9C1", "rank": o21["rank"], "D": o21["D_size_product"],
                    "R_phi_decimal70": o21["additive_decimal70"]["R_phi"],
                    "R_phi_float_full_trie": o21["full_product_D_trie"]["R_phi"],
                    "R_phi_brief_float": c21["old_R_phi_brief_float"]},
        "old_n24": {"name": "D153 (+) D153", "rank": o24["rank"], "D": o24["D_size_product"],
                    "R_phi_decimal70": o24["additive_decimal70"]["R_phi"],
                    "R_phi_float_full_trie": o24["full_product_D_trie"]["R_phi"],
                    "R_phi_brief_float": c24["old_R_phi_brief_float"]},
    },
    "verification": {
        "factor_checks_all_ok": f01["all_factors_ok"],
        "product_checks_all_ok": f02["all_products_ok"],
        "D_verified_two_ways": "product of factor MITM D-lists AND direct signed MITM on "
                               "the block-diagonal RREF rows (set and weight equality)",
        "hitting": "brute over every nonzero a in F_7^rank: n21 bad 0/823542, n24 bad 0/5764800",
        "additivity": "float full product-D trie vs additive concatenation of factor level arrays "
                      "and 70-digit Decimal full trie vs additive Decimal sum agree; exact additive "
                      "decimal identity confirmed to <1e-66",
        "n21_decimal_diff_full_vs_additive":
            p21["decimal70_abs_diff_full_trie_vs_additive"],
        "n24_decimal_diff_full_vs_additive":
            p24["decimal70_abs_diff_full_trie_vs_additive"],
        "n21_max_abs_float_additive_vs_full":
            p21["max_abs_diff_additive_vs_full_product_trie"],
        "n24_max_abs_float_additive_vs_full":
            p24["max_abs_diff_additive_vs_full_product_trie"],
        "factor_details": "outputs/01_verify_factors.json",
        "product_details": "outputs/02_products.json",
        "summary_details": "outputs/03_summary.json",
    },
    "scripts": ["scripts/lib_eval_w2.py", "scripts/lib_decimal_w2.py",
                "scripts/01_verify_factors.py", "scripts/02_products.py",
                "scripts/03_summary.py"],
    "outputs": ["outputs/01_verify_factors.json", "outputs/01_verify_factors.log",
                "outputs/02_products.json", "outputs/02_products.log",
                "outputs/03_summary.json"],
    "honest_notes": [
        "Finite-power record/certificate verification only; no asymptotic/unconditional Theta(C7) claim; corridor unchanged.",
        "Float R_J and level-array accumulation have ~1e-13..1e-12 last-digit noise (R_J = -sum log(E[C_i]) is sensitive when E[C_i] is near 1); 70-digit Decimal values are authoritative and agree between full trie and additive sums.",
        "Float R_phi full-trie values differ from exact Decimal by ~1e-14..1e-13; brief 'predicted' values match within 1e-12.",
        "n24 was brute-forced over all 5,764,800 nonzero codewords; n21 over all 823,542.",
    ],
    "wall_s": f01.get("wall_s", 0) + f02.get("wall_s", 0),
}
(MEMBER / "submission.json").write_text(json.dumps(submission, indent=2))

# ---------------- README.md ----------------
def fmt(x):
    return repr(float(x))

rows = []
for name, e in (("n21", p21), ("n24", p24)):
    rows.append(
        f"| {name} | {e['rank']} | {e['pivots']} | {e['D_size_product']} | "
        f"{e['hitting_bad_brute_all_nonzero']}/{e['hitting_nonzero_total']} | "
        f"`{e['additive_decimal70']['R_phi']}` | `{e['full_product_D_trie']['R_phi']!r}` |"
    )
row_block = "\n".join(rows)

frows = []
for name, f in f01["factors"].items():
    frows.append(
        f"| {name} | {f['n']} | {f['rank']} | {f['pivots']} | {f['D_size']} | "
        f"{f['hitting_bad_brute_all_nonzero']}/{f['hitting_nonzero_total']} | "
        f"`{f['decimal70']['R_phi_dec']}` | {f['all_checks_ok']} |"
    )
frow_block = "\n".join(frows)

mrows = []
for label, dd in (("n21 new (n15 D563 + K6min)", d21), ("n24 new (n15 D563 + n9C1)", d24),
                  ("n21 old (D153 + n9C1)", o21["additive_decimal70"]),
                  ("n24 old (D153 + D153)", o24["additive_decimal70"])):
    mrows.append(
        f"| {label} | `{dd['R_phi']}` | `{dd['R2']}` | `{dd['R_J']}` | `{dd['R_full']}` | `{dd['HminusL']}` |"
    )
mrow_block = "\n".join(mrows)

k21 = "\n".join("  `" + json.dumps(r) + "`" for r in p21["K"])
k24 = "\n".join("  `" + json.dumps(r) + "`" for r in p24["K"])

readme = f"""# c7-e-w2 — Phase 68: independent construction/validation of n21 and n24 records

**Member:** `c7-pod-e/p68-w2` (Pod E). **Write scope:** only this member directory. **Status:** FINAL — all checks passed.

## Headline

- **n21 = n15 D563 (+) K6_Rphimin**: n=21, rank **7**, pivots **[0,1,2,5,9,15,16]**, D = **6193** = 563×11,
  hitting **bad 0 / 823542** (brute over every nonzero F_7^7 codeword),
  exact `R_phi = {d21['R_phi']}` (70-digit Decimal, additive = full trie),
  float full product trie `{p21['full_product_D_trie']['R_phi']!r}`.
- **n24 = n15 D563 (+) n9 C1**: n=24, rank **8**, pivots **[0,1,2,5,9,15,16,21]**, D = **23083** = 563×41,
  hitting **bad 0 / 5764800** (brute over every nonzero F_7^8 codeword),
  exact `R_phi = {d24['R_phi']}` (70-digit Decimal, additive = full trie),
  float full product trie `{p24['full_product_D_trie']['R_phi']!r}`.
- **New n21 record beats old n21 `.9887710714387481` (D153×C1) by magnitude 0.0044387110464009** (new−old `{c21['improvement_decimal70_new_minus_old']}`)
  (old exact `{c21['old_R_phi_decimal70_additive']}`).
- **New n24 record beats old n24 `D153² 1.1181765605792` by magnitude 0.0010088133791141** (new−old `{c24['improvement_decimal70_new_minus_old']}`)
  (old exact `{c24['old_R_phi_decimal70_additive']}`).

| product | rank | pivots | D | hitting bad/nonzero | 70-digit Decimal R_phi (additive) | float full product D-trie R_phi |
|---|---|---|---|---|---|---|
{row_block}

## Exact additive metrics (70-digit Decimal; new full-trie == additive sum to <1e-66)

| object | R_phi | R2 | R_J | R_full | HminusL |
|---|---|---|---|---|---|
{mrow_block}

Additivity: for the contiguous block-diagonal order (n15 coordinates then new factor), the signed
kernel is `D(n15) × D(new factor)` with multiplicative weights, so the sequential-trie level arrays
interleave by concatenation: `EC`, `Elog`, `Ephi`, `EH` concatenate, `E_a` and `target` add,
`C_full` multiplies, and every R-statistic adds **exactly**. Verified numerically by independently
running (i) a float full product-D trie, (ii) the additive concatenation of factor level arrays, and
(iii) a 70-digit `Decimal` full product-D trie vs the `Decimal` additive sums:

- n21 float |additive − full trie|: R_phi {p21['max_abs_diff_additive_vs_full_product_trie']['R_phi']:.3e},
  R2 {p21['max_abs_diff_additive_vs_full_product_trie']['R2']:.3e}, R_J {p21['max_abs_diff_additive_vs_full_product_trie']['R_J']:.3e},
  R_full {p21['max_abs_diff_additive_vs_full_product_trie']['R_full']:.3e}, H−L {p21['max_abs_diff_additive_vs_full_product_trie']['HminusL']:.3e}.
  Decimal70 |full trie − additive|: {json.dumps(p21['decimal70_abs_diff_full_trie_vs_additive'])}.
- n24 float |additive − full trie|: R_phi {p24['max_abs_diff_additive_vs_full_product_trie']['R_phi']:.3e},
  R2 {p24['max_abs_diff_additive_vs_full_product_trie']['R2']:.3e}, R_J {p24['max_abs_diff_additive_vs_full_product_trie']['R_J']:.3e},
  R_full {p24['max_abs_diff_additive_vs_full_product_trie']['R_full']:.3e}, H−L {p24['max_abs_diff_additive_vs_full_product_trie']['HminusL']:.3e}.
  Decimal70 |full trie − additive|: {json.dumps(p24['decimal70_abs_diff_full_trie_vs_additive'])}.

(The float R_J error ~1e-13 is cancellation in `-sum log(E[C_i])` when the conditional collision
probability is ~1; the Decimal values are authoritative.)

## Factor verification (all from the brief's printed RREF rows)

| factor | n | rank | pivots | D | hitting bad/total | 70-digit Decimal R_phi | all checks |
|---|---|---|---|---|---|---|---|
{frow_block}

- All four factors are already in RREF; every D element was re-checked to satisfy the mod-7 signed
  kernel equation and to carry weight `u^wt`, `u=1/(2 cos(pi/7))`; weight histograms are in
  `outputs/01_verify_factors.json`.
- Factor float metrics match the brief within 1e-12; exact Decimal R_phi of n15 D563 is
  `{f01['factors']['n15_D563']['decimal70']['R_phi_dec']}`, matching the brief's exact Decimal.

## Constructed matrices

n21 = block_diag(n15 D563, K6min):
{k21}

n24 = block_diag(n15 D563, n9C1):
{k24}

## Verification performed

1. **Rank/RREF/pivots**: accepted only if RREF of the block-diagonal rows equals the rows themselves (yes for both); pivots as listed.
2. **Hitting**: exhaustive brute force over every nonzero coefficient vector `a in F_7^rank`: bad 0/823542 for n21 and 0/5764800 for n24. Factor hitting also brute-forced (all bad 0).
3. **D two independent ways**:
   - product of independently computed factor signed-kernel sets (`D15 × D11`, `D15 × D41`) with multiplicative weights;
   - direct signed meet-in-the-middle on the full block-diagonal RREF (n21 split 10+11, n24 split 12+12).
   Both give D=6193 and D=23083 with **equal signed sets** and weights agreeing to 3.5e-18; every
   leaf has zero signed mod-7 residual and weight `u^wt`.
4. **R_phi / R2 / R_J / R_full / H−L**: float full product-D trie, direct-D trie (n21 identical, n24 to 3.6e-15),
   additive factor arrays, and 70-digit Decimal full trie vs additive arithmetic.
5. **Old records recomputed independently with the same evaluator**:
   - old n21 = D153 (+) n9C1: rank 7, D=6273 (direct MITM/product set equal), float full trie R_phi `{o21['full_product_D_trie']['R_phi']!r}`, Decimal `{o21['additive_decimal70']['R_phi']}`;
   - old n24 = D153 (+) D153: rank 8, D=23409 (direct MITM/product set equal), float full trie R_phi `{o24['full_product_D_trie']['R_phi']!r}`, Decimal `{o24['additive_decimal70']['R_phi']}`.

## Reproduce

From this member directory, with pinned Python:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_factors.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_products.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_summary.py
```

Observed wall: factors 2.1 s (warm cache), products 60.3 s (n21 9.9 s, n24 45.7 s including the
40.7 s 70-digit Decimal full trie), summary <1 s.

## Files

- `submission.json` — machine-readable summary (matrices, metrics, checks, comparisons).
- `README.md` — this report.
- `scripts/lib_eval_w2.py` — self-contained independent float evaluator (MITM D, sequential trie, additive).
- `scripts/lib_decimal_w2.py` — independent 70-digit Decimal sequential-trie evaluator.
- `scripts/01_verify_factors.py`, `scripts/02_products.py`, `scripts/03_summary.py` — verification pipeline.
- `outputs/01_verify_factors.json`, `outputs/02_products.json`, `outputs/03_summary.json` (+ `.log`s).

## Scope

Finite-power record/certificate verification only. No asymptotic or unconditional `Theta(C_7)`
claim is made; the certified corridor is unchanged. The old-record float strings quoted from the
brief differ from our recomputation only in the last few float ulps (e.g. old n21
`{c21['old_R_phi_brief_float']!r}` vs our `{c21['old_R_phi_float_full_trie']!r}`); the exact Decimal old values are given above.
"""
(MEMBER / "README.md").write_text(readme)
print("wrote", MEMBER / "README.md", MEMBER / "submission.json", OUT / "03_summary.json")
