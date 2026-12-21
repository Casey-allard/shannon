# svec convention audit summary (qd-p4-w17)

fixtures: 6; all exact roundtrips: True
normalized col==row[perm] full: True red4208: True
perm matches independent row->col: True
total moved rows: 32868 / 33048
manifest hash mismatches: 0 (checked 21)
interface present: True

- [warning] W1_ROW_VS_COL_EXPORT: Pod-1 Round-1 VQ block export metadata (vq_blocks_meta.json order field) declares ROW-major sqrt2 svec ('A_row=-R for SCS/Clarabel-form Ax+s=b'), while CLARABEL PSDTriangleConeT requires COLUMN-major svec. Directly placing VQ_blocks_rowmajor / VQ_full_Apsd_rowmajor into CLARABEL silently permutes upper-triangle entries. Use VQ_full_Apsd_colmajor.npz / VQ_red4208_Apsd_colmajor.npz or apply VQ_svec_col_row_perm.npy: A_col = A_row[perm,:].
- [warning_resolved] W6_VQ_SIGN_ERRATUM: SIGN CONVENTION VIOLATION IN INITIAL POD-1 EXPORT (16:11:21Z): VQ rows were stored as +R (R x = svec(K_V(x))) instead of the required A = -R, so the published model enforced K_V(x) <= 0 (slack s = b - A x = -R x). This is independent of the svec row ordering and affected both rowmajor and colmajor, full and reduced arrays. Detected by Pod4 w12/w08/lead; qd-pod1 notified and corrected: exporter now uses Apsd_vq = -sp.vstack(vrows). CURRENT RE-EXPORT (exported_utc 2026-12-21T16:23:35Z) VERIFIED: last 13,552 rows equal MINUS VQ_blocks_rowmajor exactly; row/col permutation identity still exact. Users must discard the 16:11:21Z export and re-take the corrected files.
- [info] W2_DIM2_INVISIBLE: Row-major and column-major orders coincide for dim<=2; only dim>=3 fixtures reveal the mismatch. For 3x3 the row-major slot 2 (entry (0,2)*sqrt2) and slot 3 (diagonal (1,1)) are misread by the opposite-order inverse. F3 PD maps to a different matrix (ledger has it explicitly); F4 rank-1 PSD maps to a non-PSD matrix whose exact leading 2x2 minor is -4-sqrt(2) < 0.
- [info] W3_SOLVER_CHOICE: SCS 3.4 PSD cone uses row-major per Pod-1 exporter; CLARABEL uses column-major. The two exported arrays are the same model in two row orders (verified bitwise); do not mix vectors/duals across solvers without the same permutation.
- [info] W4_INTERFACE_PRESENT: VQ_MODEL_INTERFACE.md is present and read (sha256 6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef); section 4 rowmajor/colmajor/√2 statements agree with the runtime verification. No convention conflict.
- [info] W5_REALIFICATION_SCOPE: For the complex Hermitian blocks Pod-1 uses a realified 2*nc x 2*nc symmetric representation (nreal=2*nc) and svec on that real symmetric matrix. This audit verifies the outer row/col svec ordering and sqrt2 scaling convention on all 32 blocks; it does not re-derive the internal realification interleaving from the complex K_V operator.
