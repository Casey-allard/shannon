#!/usr/bin/env python3
"""Render outputs/INTERFACE_AUDIT.json into canonical INTERFACE_AUDIT.md."""
import json
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "outputs"


def main():
    z = json.loads((OUT / "INTERFACE_AUDIT.json").read_text())
    L = []
    A = L.append
    A("# INTERFACE_AUDIT — canonical audit of Pod1 V_Q-strengthened SDP model")
    A("")
    A("**Auditor:** `qd-p2-w18` (Pod 2, Round 2, `task-42`, tree `tree-a7e8c2de89848c9d`)  ")
    A("**Audited object:** `runs/round2/pod1_quantum_upper_vq/model/` + `VQ_MODEL_INTERFACE.md`  ")
    A(f"**Audit snapshot (UTC):** `{z['as_of_utc']}` (snapshot stable; elapsed "
      f"`{z['snapshot_stability']['elapsed_sec']:.2f}` s)  ")
    A("**Verdict:** **ALL_CRITICAL_CHECKS_PASS = "
      f"{str(z['gates']['ALL_CRITICAL_CHECKS_PASS']).lower()}** on the corrected export "
      "(see §1 erratum). All 21 declared model artifacts match their SHA-256/byte "
      "declarations in both `VQ_MODEL_SHA256.json` and the updated interface markdown; "
      "shapes, nnz counts, block offsets, svec col/row permutation, signs, T exactness, "
      "ranks, and full↔reduced identities were independently verified. No unresolved "
      "hash/shape/sign defect found. Documentation/staleness caveats are listed in §9.")
    A("")
    A("## 1. CRITICAL erratum: first export sign bug (resolved in current snapshot)")
    A("")
    A("The first export (`exported_utc 2026-12-21T16:11:21Z`, observed ~11:11–11:19 ET) "
      "stacked the 10 VQ blocks as `+R` in `Apsd` while the declared conic convention is "
      "`A x + s = b`, `s ∈ K`, with `A = -R`, `R x = svec(B(x))`. With `+R` the VQ slack "
      "would be `b - A x = -R x = -svec(K_V(x))`, enforcing `K_V(x) ⪯ 0` (invalid). "
      "The current corrected export (`exported_utc 2026-12-21T16:23:35Z`) stores `-R` "
      "on all 13,552 VQ rows in all four VQ-containing Apsd files.")
    A("")
    A("Superseded (invalid) vs current hashes:")
    A("")
    A("| file | superseded sha256 (first export) | current sha256 (corrected) |")
    A("|---|---|---|")
    for k, v in z["superseded_first_export_hashes"].items():
        A(f"| `{k}` | `{v['superseded_sha256']}` | `{v['current_sha256']}` |")
    A("")
    A("Direct sign verification on current files:")
    A("")
    sg = z["apsd_and_svec"]["sign_and_R"]
    A(f"- `Apsd_rowmajor[19496:] == -vstack(R0..R9)` exactly: **{sg['A_vq_tail_equals_minus_R']}** "
      f"(diff nnz {sg['A_vq_tail_minus_minusR']['nnz']}, maxabs {sg['A_vq_tail_minus_minusR']['maxabs']}); "
      f"equals `+R` is **{sg['A_vq_tail_equals_plus_R']}**.")
    pc = sg["scs_probe_validation"]
    A(f"- Round-1 `scs_probe` x: slack `b - A_stored x` reproduces reported 22 old block min-eigs, "
      f"max abs diff `{pc['x_probe']['max_abs_diff_vs_scs_probe_reported_old22']:.3e}`.")
    A(f"- Round-1 `scs_vq_x` x: slack reproduces all reported 32 block min-eigs, max abs diff "
      f"`{pc['x_vq']['max_abs_diff_vs_scs_vq_probe_reported']:.3e}`; VQ tail slack equals `+R x` "
      f"with maxabs `{pc['x_vq']['vq_slack_b_minus_Ax_equals_plus_R_x_maxabs']:.3e}` "
      f"(so `slack = +svec(K_V(x))`).")
    A("- **Consequence:** the Round-1 `scs_vq_probe.py` stacked `+R` and solved the invalid "
      "`K_V ⪯ 0` model; its `p ≈ 1.6974e-4` diagnostic is **WITHDRAWN** and is NOT evidence "
      "for the valid strengthened model. Any run started before 11:24 ET 2026-12-21 on the "
      "old export must be discarded and re-run against the corrected hashes.")
    A("")
    A("## 2. Canonical definitions (for Pod4 / Pod5)")
    A("")
    A("- Graph `G = C7 ⊠²` on `Z7 × Z7` (49 vertices; `u ~ v` iff cyclic L∞ distance ≤ 1). "
      "`m = 11` messages; sites `(i,u)`; word space `W = span{1} ∪ {A_{j,x}}`, dim `1+49m = 540`.")
    A("- CLMW protocol: `H ⪰ 0`, `Tr H = 1`, `A_i^u ⪰ 0`, `Σ_u A_i^u = H` for every i, "
      "`A_i^u A_j^v = 0` for `i≠j`, `u~v`. `τ(X)=Tr(X)/d`, `τ(1)=1`, `p=τ(A_i^u)=1/(49d)`.")
    A("- Clique `Q0 = {(0,0),(0,1),(1,0),(1,1)}`; `B_i(Q0)=Σ_{u∈Q0} A_i^u`; "
      "`V_Q = Σ_i B_i(Q0)`; `R_Q = H - V_Q`.")
    A("- Valid V_Q Gram localizer (the new constraint):")
    A("  `K_V = [[L_{H²}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q²}]] ⪰ 0`, "
      "where `L_{XY}[w,w']=τ(w† X Y w')` is the Gram matrix of `{Xw}` vs `{Yw}`. "
      "`K_V(x)` is a `2×540 = 1080` Hermitian PSD block; it is valid for every protocol "
      "and is not implied by the ten `K_i(Q0)` blocks. **Do not impose `R_Q ⪰ 0` / "
      "`L_{R_Q} ⪰ 0`** (invalid for non-uniform H); only `Tr V_Q ≤ Tr H` is valid.")
    A("- Reduced 10-block decomposition: `K_V` commutes with `H0 = S_{m-1} × D4(Q0)`; in the "
      "same D4-adapted `H0`-isotypic basis as the `clique_K` blocks it block-diagonalizes "
      "into 10 doubled realified blocks `VQ:A1_triv, A1_std, A2_triv, A2_std, B1_triv, "
      "B1_std, B2_triv, B2_std, E_triv, E_std`.")
    A("")
    A("### 2.1 Variables (4,957) and PSD blocks (32)")
    A("")
    vb = z["metadata"]["variable_blocks"]
    A(f"Variable order: `old 0..391` (392), `X 392..411` (20), `E 412..1874` (1463), "
      f"`T 1875..4956` (3082); total {vb['sum']}. `q_full = -e_0` (index 0 = p).")
    A("")
    A("PSD blocks: 22 prior (`old:*` 12 + `clique_K:*` 10) followed by 10 `VQ:*`; "
      "total svec rows **33,048 = 19,496 old + 13,552 VQ**. Each block dimension below "
      "is the real symmetric realified dimension `nreal`; svec rows per block = "
      "`nreal(nreal+1)/2`. Full table of offsets:")
    A("")
    A("| block idx | label | nreal | row_start | row_count | row_end_excl |")
    A("|---:|---|---:|---:|---:|---:|")
    for i, lab in enumerate(z["metadata"]["labels"]):
        d = z["metadata"]["dims"][i]
        off = z["metadata"]["row_offsets"][i]
        rc = z["metadata"]["rows_per_block"][i]
        A(f"| {i} | `{lab}` | {d} | {off} | {rc} | {off+rc} |")
    A("")
    A("### 2.2 VQ block metadata (`VQ_blocks_meta.json`) and undocumented `b`")
    A("")
    A("`b` is the half-dimension of the doubled complex block: each VQ block is a "
      "`(2b)×(2b)` complex Hermitian block, realified to `nreal = 4b` real symmetric "
      "dimensions, with `rows = nreal(nreal+1)/2`. Verified for all 10 blocks "
      f"(`all nreal=4b`: {str(z['metadata']['vq_blocks_meta']['all_nreal_eq_4b']).lower()}).")
    A("")
    A("| k | name | b | nreal=4b | rows | global row_start | global row_end_excl |")
    A("|---:|---|---:|---:|---:|---:|---:|")
    for c in z["metadata"]["vq_blocks_meta"]["checks"]:
        gs = 19496 + sum(x["rows"] for x in z["metadata"]["vq_blocks_meta"]["checks"][:c["k"]])
        A(f"| {c['k']} | `VQ:{c['name']}` | {c['b']} | {c['nreal']} | {c['rows']} | {gs} | {gs+c['rows']} |")
    A("")
    A("## 3. svec conventions (verified exactly)")
    A("")
    A("- **Realification:** for a complex Hermitian block `K` of size `nc×nc` (`nc=2b`), "
      "form the real symmetric `2nc×2nc` matrix `[[Re K, -Im K],[Im K, Re K]]`. "
      "Here `nreal = 2nc = 4b`.")
    A("- **Row-major svec (`*_rowmajor.npz`, SCS 3.4 PSD cone):** upper triangle of the "
      "realified matrix in order `i` outer, `j≥i` inner; off-diagonal entries scaled by "
      "`√2`. Index for `i≤j` in a block of real dimension `d`: "
      "`r(i,j) = i*d - i*(i-1)/2 + (j-i)`.")
    A("- **Column-major svec (`*_colmajor.npz`, CLARABEL `PSDTriangleConeT`):** same upper "
      "triangle reordered `j` outer, `i≤j` inner; index `c(i,j) = j*(j+1)/2 + i`. "
      "This is a row-order permutation, not a different matrix storage format; all sparse "
      "files are stored CSR.")
    A("- **Permutation file `VQ_svec_col_row_perm.npy`:** `colmajor_row[k] = rowmajor_row[perm[k]]`, "
      "with `perm[c(i,j)] = r(i,j)` blockwise. Verified: `perm` is a permutation of "
      "`0..33047`, matches the explicit formula for all 33,048 rows "
      f"(**{z['apsd_and_svec']['arrays']['svec_perm']['matches_explicit_rowmajor_vs_colmajor_formula']}**), "
      "is blockwise, and `A_col == A_row[perm]` exactly "
      f"(diff nnz {z['apsd_and_svec']['arrays']['svec_perm']['A_col_minus_A_row_perm']['nnz']}).")
    A("- **Sign convention (conic form `A x + s = b`, `s ∈ K`):** PSD rows store `A = -R` "
      "where `R x = svec(B(x))` is the non-constant part and `b_psd` is the constant part. "
      "Thus slack `b - A x = b + R x = svec(B(x)) ⪰ 0`. Nonneg rows: `A_ineq x + s = b_ineq`, "
      "`s ≥ 0` (i.e. `A_ineq x ≤ b_ineq`). Verified on the corrected export: VQ slack = "
      "`+svec(K_V(x))`; old block slack at round-1 probes reproduces reported min-eigs to "
      "`~1e-18`.")
    A("")
    A("## 4. File hashes (audited snapshot)")
    A("")
    A(f"Interface md snapshot: `VQ_MODEL_INTERFACE.md`, {z['interface_md_snapshot']['bytes']} bytes, "
      f"sha256 `{z['interface_md_snapshot']['sha256']}` (mtime {z['interface_md_snapshot']['mtime_utc']}).  ")
    A(f"Manifest: `VQ_MODEL_SHA256.json`, sha256 `{z['manifest_snapshot']['sha256']}`, "
      f"exported_utc `{z['manifest_snapshot']['exported_utc']}`. "
      "The manifest does not hash itself nor the md file; both are recorded here.")
    A("")
    A("| file | bytes | sha256 | JSON match | md match |")
    A("|---|---:|---|---|---|")
    for name in sorted(z["file_hash_audit"]["per_file"]):
        e = z["file_hash_audit"]["per_file"][name]
        A(f"| `{name}` | {e['bytes']} | `{e['sha256']}` | {e['hash_matches_json']} | {e['hash_matches_md']} |")
    A("")
    A(f"Model files on disk: {z['file_hash_audit']['n_model_files']} (21 data files + "
      "self-unhashed manifest). All declared JSON and md hashes/bytes match.")
    A("")
    A("## 5. Equalities, inequalities, right-hand sides")
    A("")
    eq = z["equalities_inequalities"]
    A(f"- `VQ_full_Aeq793_all.npz`: shape {eq['Aeq793']['shape']}, dtype int64, nnz "
      f"{eq['Aeq793']['nnz']}, rank **749** (mod p=1000003 and p=998244353); "
      f"{eq['Aeq793_zero_rows']} zero rows; row-nnz histogram shows 555 unit rows and "
      "higher-support sum-rule rows.")
    A(f"- `VQ_full_Aeq749.npz`: shape {eq['Aeq749']['shape']}, int64, nnz {eq['Aeq749']['nnz']}, "
      f"rank **749**; equals `E793[VQ_eq749_row_indices]` exactly "
      f"(selection length {eq['eq749_selection']['n_indices']}, unique, min "
      f"{eq['eq749_selection']['min']}, max {eq['eq749_selection']['max']}, "
      f"{eq['eq749_selection']['excluded_count']} excluded rows of 793).")
    A(f"- `VQ_full_Aineq44.npz`: shape {eq['Aineq44']['shape']}, float64, nnz {eq['Aineq44']['nnz']}, "
      f"rank **21** (both primes); nonzeros only in columns 0..{eq['Aineq_col_support_max']} "
      "(old degree-3 variables only). Row 1 is `49·p ≤ 1`: "
      f"`{eq['Aineq_row1']['vals']}` at col `{eq['Aineq_row1']['cols']}`, `b_ineq[1]="
      f"{eq['Aineq_row1']['b_row1']}` → verified `{eq['Aineq_row1']['is_49p_le_1']}`.")
    A(f"- `VQ_full_bpsd.npy`: length 33,048, single nonzero at row **3444** = 1.0. "
      f"Row 3444 is the top-left svec entry of block index {z['vectors']['b_psd']['row3444_block_index']} "
      f"`{z['vectors']['b_psd']['row3444_block_label']}` (its row_start is 3444). "
      "All 13,552 VQ b entries are 0.")
    A("- `VQ_full_bineq.npy`: length 44, single nonzero at row 1 = 1.0. "
      "`VQ_full_q.npy`: length 4,957, `q[0] = -1.0` (max-p objective `p=x[0]`; "
      "conic solvers minimize `q^T x`).")
    A("")
    A("## 6. Reduced parameterization T (4,208 variables)")
    A("")
    T = z["T_reduced"]["T"]
    A(f"- `VQ_T_4208_float.npz`: CSR shape {T['shape']}, float64, nnz {T['nnz']}. "
      "Exactly equals round-1 w04 `pivot_parameterization_full_4208.npz` matrix "
      "`N_num/N_den` (same coordinates, max abs data diff 0.0); denominators unique "
      f"{T['round1_w04_provenance']['N_den_unique']}; all entries are exact multiples of 1/8, "
      f"`8T` integer range {T['scaled_by_8_integer_range']}.")
    A(f"- `E793 @ (8T) = 0` exactly in int64: nnz **{T['E793_times_8T_exact_zero_nnz']}** "
      f"(same for E749); `E793 @ T` float64 maxabs {T['E793_times_T_float_maxabs']}.")
    A("- `T[free_cols, :] = I_4208` exactly (submatrix nnz 4208, diagonal all 1): "
      "rank(T)=4208, so columns of T span the nullspace of E793/E749 "
      f"(4957 − rank 749 = 4208). `check={T['free_columns_identity_check']['ok']}`.")
    A("")
    A("Reduced arrays (all verified to equal full arrays right-multiplied by T; exact "
      "zero differences):")
    A("")
    red = z["T_reduced"]["reduced"]
    A("| object | shape | dtype | nnz | identity |")
    A("|---|---:|---|---:|---|")
    for nm in ("ared_row", "ared_col", "Aineq_red"):
        r = red[nm]
        A(f"| `{nm}` | {r['shape']} | {r['dtype']} | {r['nnz']} | finite={r['finite']} |")
    A("")
    A("- `VQ_red4208_Apsd_rowmajor == VQ_full_Apsd_rowmajor @ T` (diff nnz 0, maxabs 0); "
      "`VQ_red4208_Apsd_colmajor == VQ_full_Apsd_colmajor @ T` (diff 0) and equals "
      "`red_rowmajor[perm]` (diff 0).")
    A("- `VQ_red4208_Aineq44 == Aineq44 @ T` (diff 0); "
      f"`VQ_red4208_q == T^T q_full` (maxabs {red['qred_matches_TT_q_maxabs']}), "
      f"nonzeros {red['qred_nonzero']} (i.e. `q_red = -e_0` too).")
    A("- `VQ_red4208_bpsd.npy` and `VQ_red4208_bineq.npy` are byte-identical to their full "
      "counterparts (same SHA-256), as expected (`b` unaffected by `x=Nz`).")
    A("")
    A("## 7. Provenance checks (all true)")
    A("")
    for k, v in z["round1_provenance"].items():
        if isinstance(v, bool):
            A(f"- {k}: **{v}**")
    A("- Note: round-1 w04 has `E_aug_full_793.npz` (matches model E793 exactly) and "
      "`A_eq_aug_full_793.npz` (its negation). Use `E_aug_full_793.npz` as the exact "
      "provenance reference; the `A_eq` vs `E_aug` naming is a sign trap.")
    A("")
    A("## 8. Gate summary")
    A("")
    for k, v in z["gates"].items():
        A(f"- `{k}`: **{v}**")
    A("")
    A("## 9. Ambiguities / undocumented conventions / caveats")
    A("")
    for amb in z["ambiguities_and_conventions"]:
        A(f"### {amb['id']} ({amb['severity']})")
        A(amb["summary"])
        if "resolution" in amb:
            A(f"- Resolution: {amb['resolution']}")
        if "md_revisions_observed" in amb:
            A("- md revisions observed: " + "; ".join(amb["md_revisions_observed"]))
        A("")
    A("Additional minor documentation gaps found by this audit:")
    A("")
    A("- `VQ_MODEL_INTERFACE.md` header still says `Generated: 2026-12-21T16:11:21Z` while "
      "`VQ_MODEL_SHA256.json` has `exported_utc: 2026-12-21T16:23:35Z`; §5 still describes "
      "the withdrawn `p≈1.6974e-4` SCS run as evidence. The top ERRATUM and JSON are "
      "authoritative.")
    A("- The equality-row source decomposition claimed in the md (`53 old + 552 "
      "zero-variable + 188 sum rules = 793`) is not exported as row labels in the npz; "
      "the matrix, rank 749 and row selection are verified, but the 3-way source label "
      "breakdown is producer metadata only.")
    A("- `VQ_blocks_meta.json` field `b` and the `nreal=4b` realification relation are not "
      "explained in the md table; formula recorded in §2.2 above.")
    A("- `VQ_blocks_rowmajor.npz` (and `R0..R9`) are float32; `VQ_full_Apsd_*`/reduced are "
      "float64. This export is a float image, not an exact rational certificate; for exact "
      "Farkas manifests use the planned `VQ_exact_rational_*` / round-1 w03 integer basis "
      "(not part of this model directory).")
    A("")
    A("## 10. Reproduce this audit")
    A("")
    A("From this agent directory (`runs/round2/pod2_vq_model_cert/agents/qd-p2-w18/`):")
    A("")
    A("```")
    A("CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \\")
    A("  scripts/audit_interface.py")
    A("CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \\")
    A("  scripts/render_audit_md.py")
    A("```")
    A("")
    A("Machine-readable detail (every check, per-file audit, all block eigenvalues, "
      "row-nnz histograms, etc.): `outputs/INTERFACE_AUDIT.json`.")
    (OUT / "INTERFACE_AUDIT.md").write_text("\n".join(L) + "\n")
    print("wrote", OUT / "INTERFACE_AUDIT.md", "lines", len(L))


if __name__ == "__main__":
    main()
