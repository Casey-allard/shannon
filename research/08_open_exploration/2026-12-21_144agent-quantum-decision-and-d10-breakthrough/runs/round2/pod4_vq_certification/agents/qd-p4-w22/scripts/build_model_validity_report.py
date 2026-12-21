#!/usr/bin/env python3
"""Build the consolidated MODEL_VALIDITY report (qd-p4-w22, Round 2 task-44).

Reads the current Pod-1 Round-2 model manifest and this worker's independent
check capture, then writes MODEL_VALIDITY.json, MODEL_VALIDITY.md, README.md,
submission.json in this agent directory. Read-only outside this directory.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve()
AG = HERE.parents[1]
for p in HERE.parents:
    if (p / "memory" / "ARCHIVE_INDEX.sqlite").exists():
        REPO = p
        break
C = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
R2 = C / "runs/round2"
MODEL = R2 / "pod1_quantum_upper_vq/model"
IFACE = R2 / "pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md"
AGENTS = R2 / "pod4_vq_certification/agents"
CAP = AG / "captured/model_validity_checks.json"
AG_REL = AG.relative_to(C).as_posix()  # runs/round2/pod4_vq_certification/agents/qd-p4-w22

man = json.loads((MODEL / "VQ_MODEL_SHA256.json").read_text())
checks = json.loads(CAP.read_text())
manifest_sha = hashlib.sha256((MODEL / "VQ_MODEL_SHA256.json").read_bytes()).hexdigest()
iface_sha = hashlib.sha256(IFACE.read_bytes()).hexdigest()
manifest_bytes = (MODEL / "VQ_MODEL_SHA256.json").stat().st_size
iface_bytes = IFACE.stat().st_size

# ---------------------------------------------------------------------------
# Static constants / tables
# ---------------------------------------------------------------------------
VARS = {"total": 4957, "blocks": {"old_degree3": [0, 391, 392, "p,a_d,b_d,real T3(371)"],
                                  "X": [392, 411, 20], "E": [412, 1874, 1463], "T": [1875, 4956, 3082]}}
EXPORT_UTC = man.get("exported_utc", "2026-12-21T16:23:35Z")
SIGN_CONVENTION = man.get("sign_convention", "")
DIMS = list(man["psd_dims"])
LABELS = json.loads((MODEL / "VQ_psd_labels.json").read_text())["labels"]
ROWS = [d * (d + 1) // 2 for d in DIMS]
ROW_START = [0]
for r in ROWS:
    ROW_START.append(ROW_START[-1] + r)
BLOCKS = []
for k, (d, lab) in enumerate(zip(DIMS, LABELS)):
    BLOCKS.append({"index": k, "label": lab, "dim": d, "svec_rows": ROWS[k],
                   "row_start": ROW_START[k], "row_end": ROW_START[k + 1] - 1})
VQ_META = json.loads((R2 / "pod1_quantum_upper_vq/model/VQ_blocks_meta.json").read_text())["blocks"]
VQ_TABLE = []
for j, m in enumerate(VQ_META):
    VQ_TABLE.append({"index": 22 + j, "label": "VQ:" + m["name"], "b_complex": m["b"],
                     "nreal": m["nreal"], "svec_rows": m["rows"], "herm_build": m["herm"]})

OLD_HASHES_SUPERSEDED = {
    "VQ_full_Apsd_rowmajor.npz": {"bytes": 11227318, "sha256": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91"},
    "VQ_full_Apsd_colmajor.npz": {"bytes": 11058145, "sha256": "e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503"},
    "VQ_red4208_Apsd_rowmajor.npz": {"bytes": 17016014, "sha256": "df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02"},
    "VQ_red4208_Apsd_colmajor.npz": {"bytes": 16967246, "sha256": "ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb"},
}

# key derived numbers (from checks + recorded worker receipts)
c = checks["checks"]
H1 = c["H1_model_sha256"]
H2 = c["H2_dims_labels_rows"]
H3 = c["H3_col_row_perm"]
H4 = c["H4_equalities_exact"]
H5 = c["H5_reduced_models"]
H6 = c["H6_vq_blocks_constants"]
H7 = c["H7_scs_candidate_eval"]
H8 = c["H8_weak_candidate_vq"]
H10 = c["H10_sign_convention_erratum"]
DUALR = checks["checks"]["H7_dual_receipt"]

verified = [
    "Current re-export hash integrity: 21/21 files in VQ_MODEL_SHA256.json match actual bytes/sha256 (H1); current manifest sha256 %s, exported %s, sign_convention field present." % (manifest_sha, EXPORT_UTC),
    "Dimensions/labels: 32 PSD blocks, dims match manifest, per-block svec rows = d(d+1)/2, total 33,048 = 19,496 old22 + 13,552 VQ10, row offsets contiguous (H2).",
    "Row-major vs column-major: column-major matrix equals row-major[perm] exactly (nnz diff 0), perm is a bijection of 0..33047 (H3).",
    "Equalities: E749 = E793[keep] exactly; E793@T = 0 and E749@T = 0 (max abs 0.0 floating); T equals the exact integer parameterization N/8 (max diff 0.0) with E793@N=0 exactly (H4).",
    "Reduced matrices: Apsd_full@T equals reduced row-major/col-major exports (max abs diff 0.0), Aineq@T equals reduced Aineq (0.0), qred = T^T q (0.0) (H5).",
    "VQ blocks are identical to the Round-1 source vq_blocks.npz (max abs diff 0.0); metadata identical; b_psd nonzero only at row 3444=1.0, b_ineq only at row 1=1.0, q=-e_p at index 0 (H6).",
    "Corrected sign convention: current VQ rows 19496:33048 equal -Rstack exactly (diff nnz 0); old rows 0:19496 equal prior w06 Araw PSD rows (diff nnz 0); interface erratum present; all 21 interface hash-table rows match the current manifest/current files (H10).",
    "Round-1 SCS candidate x1 (scs_vq_x, 4957): p=%.17g, q@x=-p, E749 residual max %.3e, ineq violation %.3e, 32-block min eig %.6e reproduces scs_vq_probe.json block min eigs exactly (max diff 0.0)." % (H7["p"], H7["eq749max"], H7["ineq_viol"], H7["min_psd_eig"]),
    "Pre-VQ weak SCS candidate (T_reduction @ scs_probe_x): VQ block min eigs reproduce round-1 vq_build3.log (max diff %.3e), union min eig %.15g = vq_blocks_at_scs.union_min_eig." % (H8["max_diff_vs_build3_log"], H8["min_eig"]),
    "K_V operator structure check: complex top-left b x b block of each VQ block equals the top-left H^2 block of the matching clique_K block at both x1 and x_weak (max abs diff %.3e / %.3e); reconstructed complex blocks Hermitian (0.0)." % (c["H9_top_left_H2_reuse_x1"]["max_abs_top_left_diff"], c["H9_top_left_H2_reuse_x_weak"]["max_abs_top_left_diff"]),
    "Mathematical validity of K_V: Gram matrix of {H w, V_Q w} in the tau inner product, hence PSD for every genuine protocol; equiv. L_{(cH+dV_Q)^2}>=0 for all real c,d (proof + w12/w20 exact/symbolic tests incl. m=2 protocol with V_Q not <= H).",
    "Independent structural audits on same structure (sign-invariant): w04 129/129 checks PASS; w01 manifest 21/21 hashes match; w17 Q(sqrt2) svec row/column-major + realification audit; w11 orbit/facial/redundancy counts; w18 provenance/hashes; w21 reference re-verification 25/25 PASS.",
]
unverified = [
    "Independent first-principles derivation of all 10 V_Q coefficient matrices: this report verifies the exported matrices against the Round-1 coefficient source (vq_blocks.npz) and reproduces its spectra, but does not itself re-derive the W=span{1,A} Gram coefficients from protocol algebra. w02 orbit census is present; w03/w13 independent coefficient validation is not yet complete/present in the snapshot.",
    "No exact rational / interval PSD or Farkas certificate for the corrected-sign model. No CLARABEL / high-precision primal-dual solution; no verified dual Y>=0 with D<=0.",
    "The corrected-sign SCS diagnostic (w12, 401 iters, 215.8 s, status inaccurate, time limit) gives p~0.020410 with min PSD slack eig -9.67e-5 and ineq violation 0.0204: it is neither a feasible point nor a certificate and cannot be read as evidence of infeasibility or feasibility.",
    "Exact rational/integer-isotypic export promised in interface section 6 (VQ_exact_rational_*) is absent at snapshot; all arrays are float64/float32 images of exact algebraic coefficients.",
    "w07 alternating-projection 'dual candidate' has bTy=+8.491e-5>0 (not a Farkas exclusion); w07 sign_audit records it as not a certificate for the valid model; corrected-sign stationarity numbers need final reconciliation.",
    "Threading/mathematical sufficiency: whether K_V is strong enough to exclude m=11 is OPEN; no claim of infeasibility/feasibility is made here.",
]
invalidity_risks = [
    "SIGN BUG (pre-fix export; RESOLVED by 16:23:35Z re-export): initial export stacked VQ rows as +R instead of -R under the stated A=-R convention. With b_VQ=0 and s=b-Ax, that enforced s=-R x=-svec(K_V(x)) >=0, i.e. K_V<=0 (opposite cone). Old hashes (rowmajor d31132f7, colmajor e856cdd3, red rowmajor df0cd59a, red colmajor ff7e1246) are superseded/invalid; any solve started before the re-export on old files must be discarded. Round-1 scs_vq_probe.py also stacked +R; its p=1.697e-4 is WITHDRAWN and is not evidence for the valid model. Current corrected hashes: rowmajor 51caee1a..., colmajor cd68fa43..., red rowmajor 3d1a3a2d..., red colmajor 5fcc30dc....",
    "Do NOT impose V_Q <= H / R_Q >= 0 / L_{R_Q} >= 0: false for non-uniform H (explicit m=2, d=2 protocol in w12/w20/w06 notes: scaled H=[[1,1/2],[1/2,1]]/2 with V_Q=diag(3/4,0)+diag(0,3/4) scaled, R_Q min eig -1/8; L_{R_Q} min eig -0.04565). K_V uses only Hermitian squares; L_{R_Q^2} is valid and a compression of K_V. w20 found no R_Q first-order block label in the export.",
    "Notation collision B_i(Q): prior w06 notes defined B_i(Q)=H-A_i(Q) (complement); the Round-1/Round-2 V_Q build uses B_i(Q)=sum_{u in Q} A_i^u. The built V_Q=sum_i sum_{u in Q0} A_i^u equals the prior note's V_Q; do not confuse with the complement. Also H_0=D4 x S_{m-1} and D7 wr S3 order conventions differ between documents (w11: Aut(C7^2) order 392, S11 order 39,916,800, Aut x S11=15,647,385,600, H0=S10 x D4 order 29,030,400).",
    "svec convention mix-up: SCS 3.4 consumes row-major upper-triangle sqrt2 svec; CLARABEL PSDTriangleConeT consumes column-major. Complex Hermitian blocks are realified [[Re,-Im],[Im,Re]] (nreal=2*nc, e.g. b=21 -> nc=42 -> nreal=84). Wrong order silently changes the matrix for d>=3 (w17 exact fixtures); use VQ_svec_col_row_perm.npy (colmajor[k]=rowmajor[perm[k]]).",
    "Float images: all coefficients float64/float32; row counts are exact but rational Farkas/POD5 certification must not treat float arrays as exact; reconstruct exact rational/integer blocks (T integer N denominators {1,2,4,8}) before an exact certificate.",
    "Raw affine feasibility is vacuous: x=0 is always feasible; naive p=1 in raw variables is unsound (N p<=1); the correct exclusion is the homogeneous cone C cap {p=1}=empty or exact dual with D<=0 (D=0 needed). A positive dual bound (e.g. 8.49e-5) is not an exclusion.",
    "Re-export / stale table: w01 snapshot at 16:25Z found manifest 21/21 match but 8 interface table rows stale; current interface (sha256 %s, %d bytes) contains the erratum and its 21-row table now matches the current manifest/files (H10). Always re-hash before use." % (iface_sha, iface_bytes),
    "Some worker outputs were produced on the pre-fix export (hashes d311.../e856.../df0c.../ff7e...), e.g. w11 counts/facial, w14 exposed-block audit, w16 candidate spectra, w04 historical audit hashes. Their structural counts are sign-invariant, but their hash tables and VQ spectra/sign diagnostics refer to superseded files; cite corrected-export checks (this report H1-H10) for current state.",
    "Expectation risk: the corrected-sign SCS diagnostic (w12) no longer shows p collapsing to ~1e-4; it sits near 1/49 (0.02041) in an inaccurate, time-limited run. Do not cite w12 as evidence that K_V makes the model infeasible; it is only a diagnostic. No feasibility claim either (residuals large).",
    "Operator-validity checks confirm K_V is a valid constraint, not that all 10 exported VQ blocks are correctly indexed/projected; this rests on coefficient consistency with the validated-clique-localizer source plus pending w03/w13 first-principles rebuild. A misindexed block could over-constrain and create a spurious exclusion.",
]

worker_evidence = [
    {"agent": "qd-pod1", "path": "runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md", "role": "published interface + ERRATUM (corrected hashes, withdrawn Round-1 p=1.70e-4).", "sha256_at_report": iface_sha},
    {"agent": "qd-pod1", "path": "runs/round2/pod1_quantum_upper_vq/model/VQ_MODEL_SHA256.json", "role": "current manifest: exported %s; sign_convention states VQ rows corrected to -R." % EXPORT_UTC, "sha256_at_report": manifest_sha},
    {"agent": "qd-pod4/qd-p4-w01", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w01/INTERFACE_AUDIT.md", "role": "interface/hash audit: 21/21 manifest files match; at 16:25Z 8 interface table rows stale; svec convention probe (SCS row-major, CLARABEL col-major)."},
    {"agent": "qd-p4-w02", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w02/run_stdout.txt", "role": "independent orbit/layout reconstruction log (D4 isotypic multiplicities {A1:10,A2:3,B1:6,B2:6,E:12}, blocks [21,10,6,3,12,6,12,6,24,12])."},
    {"agent": "qd-p4-w04", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w04/outputs/audit_report.json", "role": "full strengthened SDP assembly audit: 129/129 PASS on structural dimensions, indices, svec ordering, ranks, reduced parameterization (pre-fix hash table; structure sign-invariant)."},
    {"agent": "qd-p4-w08", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w08/outputs/vq_model_meta.json", "role": "independent rebuild; caught sign: 'R_k gives svec(K_V(x)) positive; valid strengthening is R_k x >=0 i.e. A_vq=-R_k'; R_sign_correct_r nnz 2,771,531."},
    {"agent": "qd-p4-w08", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w08/outputs/clarabel_probe_correct_30s.log", "role": "correct-sign CLARABEL probe log (30s limit; no completed iteration/result in snapshot)."},
    {"agent": "qd-p4-w11", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w11/outputs/part1_counts.json", "role": "group/orbit counts, rank/redundancy (Aeq793 rank 749, Aineq44 rank 21, 19 essential/25 implied), zero rows; sign_diagnostic on old export (+R)."},
    {"agent": "qd-p4-w12", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w12/out/audit_export_sign.json", "role": "decisive sign audit: old VQ export = +R exactly (fro diff 0.0 vs +R; 49149.6 vs -R); at old SCS candidate K_V eig [-0.042622, 2.673743], exported-slack min eig -2.673743. Corrected-sign SCS diagnostic p~0.020410 (inaccurate)."},
    {"agent": "qd-p4-w12", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w12/out/operator_validity.json", "role": "operator validity: m=2 d=2 protocol with V_Q not <= H (R_Q eig -0.125), K_V PSD (-1.8e-16..), L_{R_Q} non-PSD (-0.04565), L_{R_Q^2} PSD; classical m=10 d=1 and m=1 uniform controls."},
    {"agent": "qd-p4-w14", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w14/outputs/audit_exposed_blocks.json", "role": "exposed-block rational/POD5 audit (pre-fix hashes)."},
    {"agent": "qd-p4-w17", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w17/outputs/svec_audit_ledger.json", "role": "exact Q(sqrt2) svec row/column-major + realification audit; 6 fixtures, all exact; wrong order changes matrix for d>=3."},
    {"agent": "qd-p4-w18", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w18/outputs/ADDENDUM_VQ_SIGN_ERROR.md", "role": "provenance/hash audit unchanged (hashes authentic) + addendum recording sign error and need for re-export."},
    {"agent": "qd-p4-w20", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w20/outputs/model_validity_checks.json", "role": "model-validity cross-review from Pod2 perspective: exact m=2 counterexample (V_Q<=H false, K_V PSD), general identities, corrected export structure (A=-R), no R_Q block labels found."},
    {"agent": "qd-p4-w21", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w21/AUDIT.json", "role": "independent round-2 audit: reference VQ verification 25/25 PASS; stage snapshot."},
    {"agent": "qd-pod4", "path": "runs/round2/pod4_vq_certification/agents/qd-pod4/lead_model_linalg_audit.json", "role": "lead linear-algebra/dimension/hash audit of model."},
    {"agent": "qd-p4-w07", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w07/outputs/sign_audit.json", "role": "dual candidate y bTy=+8.491e-5 (not exclusion); sign audit across published/corrected conventions."},
    {"agent": "qd-p4-w16", "path": "runs/round2/pod4_vq_certification/agents/qd-p4-w16/outputs/direct_clarabel_corrected.json", "role": "independent CLARABEL attempt on corrected model: NumericalError after 1 iteration, x=0 candidate (no result)."},
]

# ---------------------------------------------------------------------------
# MODEL_VALIDITY.json
# ---------------------------------------------------------------------------
out = {
    "schema": "pod4-model-validity-v1",
    "agent": "qd-p4-w22",
    "pod": "pod4_vq_certification",
    "round": 2,
    "task": "task-44",
    "assignment": "Consolidated MODEL_VALIDITY report for the V_Q-strengthened degree-4 model: exact definitions, operator inequality checks, svec convention, dimension/block/hash tables, verified vs unverified, invalidity risks.",
    "generated_utc_date": "2026-12-21",
    "verdict": {
        "one_line": "Intended K_V Gram localizer is mathematically valid; the initial Pod1 Round-2 export (16:11:21Z) had a critical +R sign error (enforced K_V<=0) and was invalid; Pod1 re-exported corrected (-R) model at 16:23:35Z, independently re-verified here (12/12 checks pass). Corrected model is structurally valid K_V>=0; its sufficiency for excluding m=11 is OPEN, no certificate exists.",
        "initial_export_status": "INVALID sign for VQ rows (A=+R -> slack -R x -> K_V<=0); superseded hashes: " + json.dumps(OLD_HASHES_SUPERSEDED),
        "current_export_status": "CORRECTED/VALID sign for VQ rows (A=-Rstack; diff nnz 0), old rows unchanged; manifest sha256 %s (bytes %d), interface sha256 %s (bytes %d)." % (manifest_sha, manifest_bytes, iface_sha, iface_bytes),
        "certificate_status": "NONE. No exact rational/interval Farkas or primal certificate; no CLARABEL/high-precision solution. Corrected-sign SCS diagnostic only (inaccurate/time-limited; p~0.02041, PSD slack min eig -9.67e-5, ineq viol 0.0204).",
        "alpha_star_bracket": "10 <= alpha*(C7^2) <= 11 (unchanged); no alpha*<=10 claim.",
    },
    "exact_definitions": {
        "graph_protocol": "G=C7 boxtimes C7 on Z7^2, 49 vertices; u~=v iff cyclic L_infty distance <=1. m=11 messages. H>=0, Tr H=1; A_i^u>=0; sum_u A_i^u=H for each i; A_i^u A_j^v=0 for i!=j and u~=v. tau(X)=Tr(X)/d, tau(1)=1, tau(H)=1/d, p=tau(A_i^u)=1/(49d).",
        "word_space": "W = span{1} union {A_{j,x}: j in [m], x in Z7^2}; dim W = 1+49m = 540 at m=11.",
        "localizer": "L_{XY}[w,w'] = tau(w^dagger X Y w'); for X=Y=P>=0 it is the Gram matrix of {P^{1/2} w} in <U,V>=tau(U^dagger V), hence PSD.",
        "clique_Q0": "Q0={(0,0),(0,1),(1,0),(1,1)}; B_i(Q0)=sum_{u in Q0} A_i^u (clique operator); V_Q=sum_{i=0}^{m-1} B_i(Q0); R_Q=H-V_Q.",
        "prior_K_i": "K_i(Q0)=[[L_{H^2}, L_{H B_i}],[L_{B_i H}, L_{B_i^2}]] >= 0; equivalently L_{(cH+dB_i)^2}>=0 for all real c,d.",
        "new_K_V": "K_V = [[L_{H^2}, L_{H V_Q}],[L_{V_Q H}, L_{V_Q^2}]] >= 0; equivalently L_{(cH+dV_Q)^2}>=0 for all real c,d. Covers L_{V_Q^2} (bottom-right block) and L_{(H-V_Q)^2}=[I,-I]K_V[I;-I]^T (compression).",
        "not_implied_by_K_i": "Summing K_i gives [[m L_{H^2}, L_{H V_Q}],[L_{V_Q H}, sum_i L_{B_i^2}]]>=0 with V_Q^2=sum_i B_i^2 (B_iB_j=0, i!=j, since every pair in Q0 is confusable). Its Schur complement gives only L_{V_Q^2} >= (1/m)L_{H V_Q}^* L_{H^2}^{-1} L_{H V_Q}; K_V gives the m-times stronger L_{V_Q^2} >= L_{H V_Q}^* L_{H^2}^{-1} L_{H V_Q}. So K_V is a strictly stronger valid constraint.",
        "valid_but_weaker_others": "L_{(H-V_Q)^2} and L_{V_Q^2} are compressions of K_V and add nothing once K_V is imposed.",
        "invalid_not_imposed": "V_Q<=H / R_Q>=0 / L_{R_Q}>=0 is FALSE for non-uniform H; explicit m=2,d=2 protocol counterexample (w12/w20): H=[[1,1/2],[1/2,1]]/2 (Tr=1), A_1(Q0)=diag(3/8,0)+? scaled so V_Q=diag(3/8,3/8), R_Q has negative eigenvalue -1/8; K_V remains PSD (min eig ~ -1.8e-16), L_{R_Q} min eig -0.04565. Only Tr V_Q <= Tr H survives.",
        "semantics_of_exclusion": "Exclusion of m=11 iff homogeneous cone C cap {p=1}=empty (or exact dual D<=0; because x=0 is feasible in raw affine form, the only possible exclusion is D=0). Raw x=0 is always feasible; naive p=1 raw is unsound. SCS max-p p>0 or small p is not a proof.",
    },
    "operator_inequality_checks": {
        "proof": "For genuine protocol, H and V_Q are Hermitian. For real c,d, P=cH+dV_Q is Hermitian, so P^2>=0; L_{P^2}[w,w']=tau(w^dagger P^2 w') is the Gram matrix of {P w} in the Hilbert-Schmidt inner product <U,V>=tau(U^dagger V), hence PSD. [c,d] K_V [c,d]^T = L_{(cH+dV_Q)^2}; all real (c,d) give K_V PSD. This is valid even though V_Q<=H is false.",
        "independent_numeric": {
            "m2_d2_counterexample": {"K_V_min_eig": -1.77e-16, "K_V_max_eig": 1.3242466179783885, "K_V_trace": 1.5439453125, "K_0_message0_min_eig": -1.994e-16, "V_Q_le_H": False, "R_Q_min_eig": -0.125, "L_RQ_min_eig": -0.04564698658602676, "L_RQ2_compression_min_eig": -2.786e-17},
            "classical_m10_d1": {"K_V_min_eig": -1.16e-14, "K_V_max_eig": 22.0, "K_V_trace": 22.0, "V_Q_scalar": 1},
            "m1_uniform_povm": {"K_V_min_eig": -1.22e-16, "K_V_max_eig": 2.0544161021343146},
            "source": "qd-p4-w12/out/operator_validity.json; qd-p4-w20/outputs/model_validity_checks.json",
        },
        "exported_block_checks": {
            "VQ_at_weak_scs_candidate": H8["vq_block_min_eigs"],
            "union_min_eig_weak": H8["min_eig"],
            "reported_round1_build3_match_maxdiff": H8["max_diff_vs_build3_log"],
            "K0_min_eig_weak_reported": -1.6186e-17,
            "top_left_H2_block_reuse_maxdiff_x1": c["H9_top_left_H2_reuse_x1"]["max_abs_top_left_diff"],
            "top_left_H2_block_reuse_maxdiff_xweak": c["H9_top_left_H2_reuse_x_weak"]["max_abs_top_left_diff"],
            "complex_hermiticity_maxdiff": 0.0,
            "note": "VQ block spectra at the pre-VQ weak SCS candidate reproduce round-1 vq_build3.log / vq_blocks_at_scs.json exactly; top-left H^2 block of each VQ block equals matching clique_K block numerically.",
        },
    },
    "svec_convention": {
        "scaling": "upper-triangle, diagonal unscaled, off-diagonal multiplied by sqrt(2); then svec(M)^T svec(N)=Tr(MN).",
        "complex_realification": "Hermitian nc x nc Z=A+iB -> real symmetric 2nc x 2nc [[A,-B],[B,A]]; nreal=2*nc; e.g. b=21 -> nc=42 -> nreal=84 -> svec rows 84*85/2=3570.",
        "rowmajor": "i outer, j>=i; SCS 3.4 PSD cone expects this order.",
        "colmajor": "j outer, i<=j; CLARABEL PSDTriangleConeT expects this order; VQ_svec_col_row_perm.npy: colmajor_row[k]=rowmajor_row[perm[k]].",
        "conic_form": "A x + s = b, s in K. PSD rows must store A=-R where R x=svec(B(x)), b_psd=constant part. Nonneg rows A_ineq x + s = b_ineq. q=-e_p at index 0.",
        "verification": "w01 svec convention probe: CLARABEL accepts column-major, SCS row-major; w17 exact Q(sqrt2) 6-fixture audit (all roundtrips exact; wrong order changes matrix for d>=3); this report H3/H10 exact permutation and row/sign checks.",
        "sign_erratum": {
            "initial_export_utc": "2026-12-21T16:11:21Z",
            "bug": "VQ rows 19496:33048 stored A=+R (b_VQ=0) while all other PSD rows store A=-R. Standard slack s=b-Ax=-R x=-svec(K_V(x)) then enforces K_V(x)<=0 (opposite cone).",
            "detected_by": "qd-p4-w12, qd-p4-w08, qd-pod4 lead (and qd-pod2); independently reproduced here (pre-fix state recorded in w12 audit_export_sign.json and w08 build_vq_model.py comments).",
            "old_hashes_superseded": OLD_HASHES_SUPERSEDED,
            "fixed_export_utc": EXPORT_UTC,
            "fixed_hashes": {k: man["files"][k] for k in ["VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz", "VQ_red4208_Apsd_rowmajor.npz", "VQ_red4208_Apsd_colmajor.npz"]},
            "fixed_check": "current VQ rows = -Rstack exactly (diff nnz 0); old rows = prior w06 Araw (diff nnz 0); interface erratum present; interface table 21/21 match current manifest.",
            "withdrawn": "Round-1 scs_vq_probe.py stacked +R VQ rows with b=0, hence solved the invalid K_V<=0 model; its p=0.00016974 result is WITHDRAWN and is not evidence for the valid model.",
        },
    },
    "dimension_tables": {
        "variables": VARS,
        "constraints": {
            "Aeq793_all": {"shape": [793, 4957], "nnz": 16548, "rank_Q": 749, "composition": "53 old equalities + 552 zero-variable rows + 188 sum-rule rows"},
            "Aeq749": {"shape": [749, 4957], "nnz": 12864, "rank_Q": 749, "note": "independent selection from Aeq793; spans all 793 rows."},
            "Aineq44": {"shape": [44, 4957], "nnz": 251, "rank_Q": 21, "essential": 19, "polyhedrally_redundant": 25, "rows": "includes 49p<=1 (row 1, RHS 1)"},
            "b_psd": {"len": 33048, "nonzero": [3444], "value": [1.0], "meaning": "old:M2_triv top-left constant tau(1)"},
            "b_ineq": {"len": 44, "nonzero": [1], "value": [1.0], "meaning": "49 p <= 1"},
            "q": {"len": 4957, "nonzero": [0], "value": [-1.0], "meaning": "max p = -min q^T x (q=-e_p)"},
            "T_parameterization": {"shape": [4957, 4208], "nnz": 18745, "note": "x=T z; integer N with common denominator 8; E793@N=0 exactly; free block 8I -> full column rank 4208"},
        },
        "psd_blocks": {
            "count": 32, "labels_old_cliqueK_vq": [12, 10, 10], "dims": DIMS,
            "rows_per_block": ROWS, "row_starts": ROW_START,
            "old22_rows": 19496, "vq10_rows": 13552, "total_rows": 33048,
            "rowmajor_shape": [33048, 4957], "rowmajor_nnz": 3463538,
            "colmajor_shape": [33048, 4957], "colmajor_nnz": 3463538,
            "old22_nnz": 268671, "vq10_nnz": 3194867,
            "red_rowmajor_shape": [33048, 4208], "red_rowmajor_nnz": 6811320,
            "red_colmajor_shape": [33048, 4208], "red_colmajor_nnz": 6811320,
            "Aineq_red_nnz": 202,
            "full_canonical_shape_749eq44ineq_psd": [33841, 4957], "full_canonical_nnz": 3476653,
            "full_with_793eq_shape": [33885, 4957], "full_with_793eq_nnz": 3480337,
            "reduced_exported_shape_psd32_ineq44": [33092, 4208], "reduced_exported_nnz": 6811522,
            "blocks": BLOCKS,
            "vq_blocks": VQ_TABLE,
        },
        "groups_orbits": {
            "Aut_C7sq_order": 392, "S11_order": 39916800, "Aut_x_S11_order": 15647385600,
            "H0_S10_x_D4_order": 29030400, "D4_Q0_order": 8,
            "D4_isotypic_multiplicities": {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12},
            "K_and_VQ_complex_sizes": [42, 20, 12, 6, 24, 12, 24, 12, 48, 24],
            "old_complex_block_sizes": [21, 10, 6, 3, 12, 6, 12, 6, 24, 12],
            "M2_real_block_sizes": [50, 49],
            "old_orbits": {"total": 392, "p": 1, "a_d": 10, "b_d": 10, "real_T3": 371},
            "X_orbits": 20, "E_orbit_count": 1463, "T_orbit_count": 3082, "D4_ordered_pair_orbits": 325,
            "translation_h0_site_pair_count": 1625, "triple_orbits": {"VO": 325, "CY": 109, "zero_two": 117, "zero_dist": 55},
            "zero_rows_psd_full": 5134, "zero_rows_psd_red4208": 5282,
            "source": "qd-p4-w11 outputs/part1_counts.json; qd-p4-w02 run_stdout.txt; qd-p4-w04 audit_report.json; qd-p4-w01 INTERFACE_AUDIT.md",
        },
        "scs_round1_probe_dimensions": {"n": 4957, "m": 33838, "z": 746, "l": 44, "s": 33048, "ssize": 32,
                                         "decomposition": "746 aug eq + 44 ineq + 22 old/K PSD rows(19496) + 10 VQ PSD rows(13552)"},
    },
    "hash_tables": {
        "hash_kind": man.get("hash_kind", "sha256 of exact on-disk file bytes"),
        "manifest_path": "runs/round2/pod1_quantum_upper_vq/model/VQ_MODEL_SHA256.json",
        "manifest_sha256": manifest_sha, "manifest_bytes": manifest_bytes, "exported_utc": EXPORT_UTC,
        "sign_convention_field": SIGN_CONVENTION,
        "interface_path": "runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md",
        "interface_sha256": iface_sha, "interface_bytes": iface_bytes,
        "current_files": {**{k: v for k, v in man.get("files", {}).items()}, **{k: v for k, v in man.get("extra_files", {}).items()}},
        "current_all_match": bool(c["H1_model_sha256"]["pass"]),
        "old_superseded": OLD_HASHES_SUPERSEDED,
        "interface_table_now_matches": len(c["H10_sign_convention_erratum"]["interface_table_mismatches"]) == 0,
        "w01_snapshot_note": "At 16:25Z w01 recorded manifest 21/21 match but 8 stale interface table rows; current interface (sha above) now includes erratum and matches manifest/files (H10).",
    },
    "verified": verified,
    "unverified": unverified,
    "invalidity_risks": invalidity_risks,
    "worker_evidence": worker_evidence,
    "independent_checks": {
        "script": f"{AG_REL}/scripts/model_validity_checks.py",
        "capture": f"{AG_REL}/captured/model_validity_checks.json",
        "summary": checks["summary"],
        "check_ids": sorted(k for k, v in checks["checks"].items() if isinstance(v, dict) and "pass" in v),
        "all_passed": checks["summary"]["all_passed"],
    },
    "evidence_files": [
        f"{AG_REL}/MODEL_VALIDITY.json",
        f"{AG_REL}/MODEL_VALIDITY.md",
        f"{AG_REL}/README.md",
        f"{AG_REL}/submission.json",
        f"{AG_REL}/scripts/model_validity_checks.py",
        f"{AG_REL}/scripts/build_model_validity_report.py",
        f"{AG_REL}/captured/model_validity_checks.json",
    ],
    "limitations": [
        "This report validates the mathematical model and the exported arrays; it does NOT decide alpha*(C7^2) in {10,11} and produces no certificate.",
        "Independent coefficient derivation from first principles (w03/w13) was not complete in snapshot; validation of V_Q coefficients rests on consistency with the Round-1 source + operator proof + finite tests.",
        "Numerical values from workers are quoted as recorded; no long solver was rerun here (my checks are linear algebra/hash/consistency checks only).",
        "Corrected-sign SCS/CLARABEL diagnostic runs were inaccurate/time-limited or NumericalError; their p values are not feasible points and prove nothing.",
        "Some worker artifacts (w04, w11, w14, w16 candidate) were produced on the pre-fix export; structural results are sign-invariant but hash lists/sign diagnostics refer to superseded hashes.",
        "The interface was updated after w01's 16:25Z snapshot; current interface digest is reported here and was rehashed at report time.",
    ],
}
(AG / "MODEL_VALIDITY.json").write_text(json.dumps(out, indent=1) + "\n")

# ---------------------------------------------------------------------------
# submission.json
# ---------------------------------------------------------------------------
submission = {
    "agent": "qd-p4-w22",
    "pod": "pod4_vq_certification",
    "round": 2,
    "task": "task-44",
    "assignment": "Consolidated MODEL_VALIDITY report for the V_Q-strengthened degree-4 model.",
    "claim": "Model-validity verdict: intended K_V Gram localizer is valid; initial Pod1 export had a critical +R sign error (invalid K_V<=0); Pod1 re-exported corrected -R model at 16:23:35Z; current corrected export independently re-verified (12/12 checks pass). No certificate; m=11 still open.",
    "status": "COMPLETE — consolidated validity report; current model valid/structure-consistent; no primal/dual certificate; no alpha*<=10 claim.",
    "new_certificate": False,
    "model_state": {
        "initial_export": "INVALID (VQ rows +R; enforced K_V<=0); superseded hashes rowmajor d31132f7, colmajor e856cdd3, red rowmajor df0cd59a, red colmajor ff7e1246",
        "current_export": "CORRECTED (VQ rows -R; slack +svec(K_V(x))); manifest sha256 " + manifest_sha + ", exported " + EXPORT_UTC,
        "corrected_key_hashes": {k: man["files"][k]["sha256"] for k in ["VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz", "VQ_red4208_Apsd_rowmajor.npz", "VQ_red4208_Apsd_colmajor.npz"]},
        "interface_sha256": iface_sha, "interface_bytes": iface_bytes,
        "mathematical_validity": "K_V=[[L_H2,L_HV_Q],[L_VQH,L_VQ2]]>=0 is the Gram matrix of {H w, V_Q w}; valid for every protocol; equiv. L_{(cH+dV_Q)^2}>=0. V_Q<=H / L_{R_Q} NOT valid and not imposed.",
        "certificate_status": "none; Round-1 scs_vq_probe p=1.697e-4 WITHDRAWN (wrong-sign model); corrected-sign SCS diagnostic p~0.02041 inaccurate, no feasible point; no CLARABEL/high-precision solution; m=11 open.",
    },
    "key_findings": [
        "Sign bug: initial export VQ rows stored +R instead of -R => standard slack s=-R x=-svec(K_V(x)) forced K_V<=0; found by w12/w08/lead; current export fixed and independently verified (VQ rows=-Rstack diff nnz 0; old rows unchanged).",
        "K_V is a valid PSD localizer (Gram of {H w,V_Q w}); strictly stronger than sum of K_i by factor m in the Schur complement; L_{(H-V_Q)^2}, L_{V_Q^2} are compressions; L_{R_Q} invalid (V_Q<=H false; explicit m=2 protocol with R_Q min eig -1/8).",
        "Dimensions: 4957 vars; 32 PSD blocks (22 prior + 10 VQ); 33,048 svec rows (19,496+13,552); E749 rank 749, E793 rank 749, Aineq44 rank 21; T 4957x4208 exact; full canonical A 33,841x4957.",
        "svec: upper-triangle sqrt2 realified; SCS row-major, CLARABEL column-major; colmajor=rowmajor[perm] exact; realification [[Re,-Im],[Im,Re]] (nreal=2*nc).",
        "Round-1 SCS candidate: VQ at weak candidate min eig -0.042622 (A1_triv) matches direct; at x1 all 32 block min eigs reproduce scs_vq_probe exactly; top-left H^2 reuse holds.",
        "Remaining: independent coefficient rebuild (w03/w13 pending), exact rational export absent, no high-precision solution/dual; corrected-sign SCS p~0.02041 inaccurate is not evidence for infeasibility.",
    ],
    "verified_checks": checks["summary"],
    "invalidity_risks": invalidity_risks[:6],
    "evidence_files": out["evidence_files"] + [
        "runs/round2/pod4_vq_certification/agents/qd-p4-w12/out/audit_export_sign.json",
        "runs/round2/pod4_vq_certification/agents/qd-p4-w12/out/operator_validity.json",
        "runs/round2/pod4_vq_certification/agents/qd-p4-w12/out/scs_corrected_sign.json",
        "runs/round2/pod4_vq_certification/agents/qd-p4-w08/outputs/vq_model_meta.json",
        "runs/round2/pod4_vq_certification/agents/qd-p4-w08/scripts/build_vq_model.py",
        "runs/round2/pod4_vq_certification/agents/qd-p4-w20/outputs/model_validity_checks.json",
        "runs/round2/pod4_vq_certification/agents/qd-p4-w01/INTERFACE_AUDIT.md",
        "runs/round2/pod4_vq_certification/agents/qd-p4-w17/outputs/svec_audit_ledger.json",
        "runs/round2/pod4_vq_certification/agents/qd-p4-w04/outputs/audit_report.json",
        "runs/round2/pod4_vq_certification/agents/qd-pod4/lead_model_linalg_audit.json",
    ],
    "limitations": out["limitations"],
}
(AG / "submission.json").write_text(json.dumps(submission, indent=1) + "\n")

# ---------------------------------------------------------------------------
# MODEL_VALIDITY.md
# ---------------------------------------------------------------------------
md = []
A = md.append
A("# MODEL_VALIDITY — V_Q-strengthened degree-4 clique-localizer SDP for alpha*(C7⊠2) ≤ 10")
A("")
A("**Agent:** `qd-p4-w22` (Pod 4 V_Q certification, Round 2 task-44) · **Generated:** 2026-12-21 · **Scope:** consolidated model-validity report")
A("")
A("**Status: COMPLETE validity report. No certificate; `alpha*(C7⊠2) in {10,11}` remains OPEN.**")
A("")
A("## 0. Executive verdict")
A("")
A("1. **The intended mathematical model is valid.** The new constraint is the Gram localizer")
A("   `K_V = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]] ⪰ 0`, with `V_Q = Σ_i B_i(Q0)`, `B_i(Q0)=Σ_{u∈Q0} A_i^u`,")
A("   `L_{XY}[w,w']=τ(w† X Y w')`, `W=span{1}∪{A_{j,x}}`. For real c,d, `[c,d] K_V [c,d]^T = L_{(cH+dV_Q)^2}`, a Gram")
A("   matrix of `{(cH+dV_Q)w}`, hence PSD for every genuine protocol. This does **not** require `V_Q ⪯ H`,")
A("   which is **false** (explicit m=2, d=2 protocol counterexample).")
A("2. **The initial Pod-1 Round-2 export (2026-12-21T16:11:21Z) was INVALID.** Its 10 new VQ blocks")
A("   (svec rows 19496:33048, 13,552 rows) stored `+R` instead of the stated conic convention `A = −R`.")
A("   With `b_VQ=0` and slack `s=b−Ax`, it enforced `s = −R x = −svec(K_V(x)) ⪰ 0`, i.e. `K_V(x) ⪯ 0` — the")
A("   opposite cone. Superseded hashes: rowmajor `d31132f7…`, colmajor `e856cdd3…`, red4208 rowmajor `df0cd59a…`,")
A("   red4208 colmajor `ff7e1246…`. Any solve started on those files must be discarded.")
A("3. **The sign error is RESOLVED by Pod-1's re-export at 2026-12-21T16:23:35Z.** Current manifest")
A(f"   `VQ_MODEL_SHA256.json` sha256 `{manifest_sha}` ({manifest_bytes} bytes) records `sign_convention =")
A("   \"PSD rows A=-R ... VQ rows corrected to -R (initial export had +R; erratum)\"`. Current key hashes:")
A("   full rowmajor `51caee1a…` (11,227,253 B), full colmajor `cd68fa43…` (11,058,030 B),")
A("   red rowmajor `3d1a3a2d…`, red colmajor `5fcc30dc…`. Current VQ rows equal `−Rstack` exactly (diff nnz 0);")
A("   old rows equal prior w06 export (diff nnz 0). This report's 12 independent checks (H1–H10) all PASS on")
A("   the corrected re-export. The interface (sha256 `" + iface_sha + "`) contains the erratum and its 21-row")
A("   hash table now matches the manifest/current files.")
A("4. **Round-1 `scs_vq_probe.py` result is WITHDRAWN.** It stacked `+R` VQ rows with `b=0` and therefore solved")
A("   the invalid `K_V ⪯ 0` model. Its `p ≈ 1.697e-4` is **not** evidence for the valid strengthened model.")
A("   The corrected-sign SCS diagnostic (w12: 401 iters, 215.8 s, status inaccurate/time-limit; `p≈0.020410`,")
A("   min PSD slack eig `−9.67e-5`, inequality violation `0.0204`) is neither a feasible point nor a")
A("   certificate; it does **not** support near-infeasibility. No CLARABEL/high-precision solution or exact")
A("   rational Farkas certificate exists in the snapshot.")
A("")
A("## 1. Exact definitions (protocol, operators, localizers)")
A("")
A("- **Graph/protocol.** `G = C7 ⊠ C7` on `Z7²`, 49 vertices; `u~=v` iff cyclic `L∞` distance ≤ 1. `m=11` messages.")
A("  `H ⪰ 0`, `Tr H = 1`; `A_i^u ⪰ 0`; `Σ_u A_i^u = H` for every `i`; `A_i^u A_j^v = 0` for `i≠j`, `u~=v`.")
A("  `τ(X)=Tr(X)/d`, `τ(1)=1`, `τ(H)=1/d`, and for a genuine protocol `p = τ(A_i^u) = 1/(49d) > 0`.")
A("- **Word space.** `W = span{1} ∪ {A_{j,x}}`, `dim W = 1 + 49m = 540` at `m=11`.")
A("- **Localizing / Gram matrix.** `L_{XY}[w,w'] = τ(w† X Y w')`. For `X=Y=P⪰0`, `L_P` is the Gram matrix")
A("  of `{P^{1/2} w}` in the Hilbert–Schmidt inner product `⟨U,V⟩=τ(U†V)`, hence `L_P ⪰ 0`.")
A("- **Clique operators.** `Q0={(0,0),(0,1),(1,0),(1,1)}`; `B_i(Q0) = Σ_{u∈Q0} A_i^u` (clique operator);")
A("  `V_Q = Σ_{i=0}^{m-1} B_i(Q0)`; `R_Q = H − V_Q`.")
A("- **Prior K_i master block.** `K_i(Q0) = [[L_{H²}, L_{H B_i}],[L_{B_i H}, L_{B_i²}]] ⪰ 0`.")
A("- **New V_Q Gram localizer.**")
A("  `K_V = [[L_{H²}, L_{H V_Q}],[L_{V_Q H}, L_{V_Q²}]] ⪰ 0`; equivalently `L_{(cH+dV_Q)²} ⪰ 0` ∀ real c,d.")
A("- **Why K_V is not implied by the K_i.** Summing the ten K_i blocks gives")
A("  `[[m L_{H²}, L_{H V_Q}],[L_{V_Q H}, Σ_i L_{B_i²}]] ⪰ 0` with `V_Q² = Σ_i B_i²` (because `B_i B_j = 0` for")
A("  `i≠j`; all vertices of Q0 are mutually confusable). Its Schur complement yields only")
A("  `L_{V_Q²} ⪰ (1/m) L_{H V_Q}^* L_{H²}^{-1} L_{H V_Q}`, whereas `K_V ⪰ 0` gives the **m-times stronger**")
A("  `L_{V_Q²} ⪰ L_{H V_Q}^* L_{H²}^{-1} L_{H V_Q}`. Hence K_V is a strictly stronger valid constraint.")
A("- **Compressions.** `L_{V_Q²}` is the bottom-right principal block of K_V;")
A("  `L_{(H−V_Q)²} = [I,−I] K_V [I;−I]^T`; both add nothing once K_V is imposed.")
A("- **NOT valid / not imposed.** `V_Q ⪯ H`, `R_Q ⪰ 0`, `L_{R_Q} ⪰ 0`: false for non-uniform H. Explicit")
A("  m=2,d=2 protocol: `H=[[1,1/2],[1/2,1]]/2` (Tr H=1), scaled `A_1(Q0)`, `A_2(Q0)` with `V_Q=diag(3/8,3/8)`,")
A("  then `R_Q` has eigenvalue `−1/8`, and `L_{R_Q}` has min eig `−0.04565`; nevertheless `K_V` is PSD and")
A("  `V_Q²=Σ_i B_i²`. Only `Tr V_Q ≤ Tr H` survives. w20 found no `R_Q` first-order block label in the export.")
A("- **Exclusion semantics.** Raw affine feasibility is vacuous (`x=0` feasible). m=11 is excluded iff the")
A("  homogeneous cone satisfies `C ∩ {p=1} = ∅`, equivalently an exact dual with `D ≤ 0`; since `x=0` is")
A("  feasible, necessarily `D = 0`. `max p` or positive dual bounds like `8.49e-5` are not exclusions.")
A("")
A("## 2. Operator-inequality checks")
A("")
A("**Proof (valid for every genuine protocol).** H and V_Q are Hermitian; for real c,d, `P=cH+dV_Q` is")
A("Hermitian, so `P² ⪰ 0`; `L_{P²}[w,w'] = τ(w† P² w')` is the Gram matrix of `{P w}` under `⟨U,V⟩=τ(U†V)`,")
A("hence PSD. `[c,d] K_V [c,d]^T = L_{(cH+dV_Q)²}`, so K_V ⪰ 0. This uses only Hermiticity; it is valid")
A("even though `V_Q ⪯ H` is false.")
A("")
A("**Independent numeric operator checks** (w12 `operator_validity.json`, w20 `model_validity_checks.json`):")
A("")
A("| Test | K_V min eig | K_V max eig | V_Q ≤ H? | Notes |")
A("|---|---:|---:|---|---|")
A("| m=2,d=2 non-uniform protocol | −1.77e-16 | 1.3242466 | **false** (R_Q min eig −0.125) | K_0 PSD; L_{R_Q} min eig −0.04565; L_{R_Q²} PSD (compression of K_V) |")
A("| classical m=10,d=1 independent set | −1.16e-14 | 22.0 | n/a (d=1) | K_V=K_0 PSD, trace 22 |")
A("| m=1 uniform POVM d=2 | −1.22e-16 | 2.0544161 | n/a | K_V=K_0 PSD |")
A("")
A("**Exported-block eigenvalue checks** (this report, corrected export):")
A("")
A("- At the pre-VQ weak SCS candidate `x_weak = T_reduction @ scs_probe_x`: VQ block min eigs reproduce")
A("  `vq_build3.log` to `" + ("%.2e" % H8["max_diff_vs_build3_log"]) + "`; union min eig `" + ("%.15g" % H8["min_eig"]) + "` =")
A("  `vq_blocks_at_scs.union_min_eig` (A1_triv `-0.042622297525739636`). K_0 min eig `-1.6186e-17`.")
A("- At Round-1 SCS candidate x1: all 32 block min eigs reproduce `scs_vq_probe.json` exactly (max diff 0.0);")
A("  min PSD eig `" + ("%.10e" % H7["min_psd_eig"]) + "` (old:M2_triv), augmented-eq max `" + ("%.3e" % H7["eq749max"]) + "`,")
A("  inequality violation `" + ("%.3e" % H7["ineq_viol"]) + "`, `p=" + ("%.17g" % H7["p"]) + "`.")
A("- Top-left `H²` b×b block of every VQ block equals the matching `clique_K` block's top-left block at")
A("  x1 (max diff `" + ("%.2e" % c["H9_top_left_H2_reuse_x1"]["max_abs_top_left_diff"]) + "`) and x_weak")
A("  (`" + ("%.2e" % c["H9_top_left_H2_reuse_x_weak"]["max_abs_top_left_diff"]) + "`); reconstructed complex blocks are Hermitian (0.0).")
A("")
A("## 3. svec convention and signs (critical)")
A("")
A("- **Scaling:** upper-triangle, diagonal unscaled, off-diagonal ×√2, so `svec(M)^T svec(N)=Tr(MN)`.")
A("- **Complex realification:** `Z=A+iB` (Hermitian nc×nc) → real symmetric 2nc×2nc `[[A,−B],[B,A]]`;")
A("  `nreal=2nc`. Example: `b=21 → nc=42 → nreal=84 → 84·85/2 = 3570` svec rows.")
A("- **Row-major:** `i` outer, `j≥i` — SCS 3.4 PSD cone expects this order.")
A("- **Column-major:** `j` outer, `i≤j` — CLARABEL `PSDTriangleConeT` expects this order;")
A("  `colmajor[k] = rowmajor[perm[k]]`, `perm` in `VQ_svec_col_row_perm.npy` (blockwise).")
A("- **Conic form:** `A x + s = b`, `s∈K`. PSD rows store **`A = −R`** where `R x = svec(B(x))`;")
A("  `b_psd` is the constant part. Nonneg rows `A_ineq x + s = b_ineq`. `q = −e_p` (index 0).")
A("- **Verified by:** w01 svec convention probe (CLARABEL accepts column-major; SCS row-major);")
A("  w17 exact `Q(√2)` audit over 6 fixtures (all roundtrips exact; wrong order silently changes the matrix")
A("  for `d≥3`); this report H3 exact sparse permutation identity and H10 sign identity.")
A("")
A("### 3.1 The sign erratum (resolved)")
A("")
A("| | Initial export 16:11:21Z (INVALID) | Corrected re-export 16:23:35Z (current) |")
A("|---|---|---|")
A("| VQ rows 19496:33048 | `A = +R` | `A = −R` (equals `−Rstack`, diff nnz 0) |")
A("| Old rows 0:19496 | `A = −R` | unchanged (equals prior w06 Araw, diff nnz 0) |")
A("| Conic slack for VQ | `s = −R x = −svec(K_V(x))` → enforces `K_V ⪯ 0` | `s = +R x = +svec(K_V(x))` → enforces `K_V ⪰ 0` |")
A("| Rowmajor sha256 | `d31132f7…` (superseded) | `" + man["files"]["VQ_full_Apsd_rowmajor.npz"]["sha256"] + "` |")
A("| Colmajor sha256 | `e856cdd3…` (superseded) | `" + man["files"]["VQ_full_Apsd_colmajor.npz"]["sha256"] + "` |")
A("| Manifest sha256 | old / invalid | `" + manifest_sha + "` |")
A("")
A("At the old SCS candidate, `K_V` eigenvalues range `[−0.042622, +2.673743]`; the pre-fix exported slack had")
A("min eig `−2.673743` (i.e. its PSD condition failed by `+2.673743`). The fix negates the 13,552 VQ rows in")
A("all four full/reduced row-/column-major PSD exports (column-major perm applied after negation).")
A("The Round-1 `scs_vq_probe.py` also stacked `+R`, so its `p≈1.697e-4` is withdrawn.")
A("")
A("## 4. Dimension, block and hash tables")
A("")
A("### 4.1 Variables and constraints (full 4,957-variable model)")
A("")
A("| Object | Shape / value | nnz / detail |")
A("|---|---:|---|")
A("| variables | 4,957 | old degree-3 392 (`p`, 10 `a_d`, 10 `b_d`, 371 real T3) + X 20 + E 1,463 + T 3,082 |")
A("| `Aeq793_all` | 793 × 4,957 | 16,548 nnz; 53 old + 552 zero-var + 188 sum-rule rows |")
A("| `Aeq749` | 749 × 4,957 | 12,864 nnz; exact rank 749; spans all 793 |")
A("| `Aineq44` | 44 × 4,957 | 251 nnz; rank 21; 19 essential / 25 implied; row 1 is `49p≤1` |")
A("| `b_psd` | len 33,048 | nonzero only row 3444 = 1.0 (`old:M2_triv` top-left τ(1)) |")
A("| `b_ineq` | len 44 | nonzero only row 1 = 1.0 |")
A("| `q` | len 4,957 | nonzero only index 0 = −1.0 (`q=−e_p`) |")
A("| `T` | 4,957 × 4,208 | 18,745 nnz; `x=Tz`; exact integer N denominator 8; `E793@N=0` |")
A("| `Apsd` full row-major | 33,048 × 4,957 | 3,463,538 nnz (old 268,671 + VQ 3,194,867) |")
A("| `Apsd` full column-major | 33,048 × 4,957 | 3,463,538 nnz; equals rowmajor[perm] exactly |")
A("| reduced `Apsd` row/col-major | 33,048 × 4,208 | 6,811,320 nnz each; equals full@T exactly |")
A("| `Aineq` reduced | 44 × 4,208 | 202 nnz |")
A("| full canonical (749 eq + 44 ineq + 33,048 PSD) | 33,841 × 4,957 | 3,476,653 nnz |")
A("| full with all 793 eq | 33,885 × 4,957 | 3,480,337 nnz |")
A("| reduced exported (PSD32 + ineq44) | 33,092 × 4,208 | 6,811,522 nnz |")
A("")
A("### 4.2 PSD blocks (32 = 22 prior + 10 VQ)")
A("")
A("| # | label | dim | svec rows | row start | row end |")
A("|---:|---|---:|---:|---:|---:|")
for b in BLOCKS:
    A(f"| {b['index']} | `{b['label']}` | {b['dim']} | {b['svec_rows']} | {b['row_start']} | {b['row_end']} |")
A("")
A("Block-order: 12 `old:*` (indices 0–11) + 10 `clique_K:*` (12–21) + 10 `VQ:*` (22–31).")
A("Total PSD svec rows **33,048** = 19,496 + 13,552. Each block row count `= dim(dim+1)/2`.")
A("VQ block complex sizes `b` = [21,10,6,3,12,6,12,6,24,12], realified `nreal=4b` = [84,40,24,12,48,24,48,24,96,48].")
A("")
A("### 4.3 Symmetry / orbit counts (w11, w02)")
A("")
A("`|Aut(C7²)|=392`, `|S11|=39,916,800`, `|Aut×S11|=15,647,385,600`; `H0=S10×D4(Q0)`, `|H0|=29,030,400`,")
A("`|D4(Q0)|=8`; D4 isotypic multiplicities `(A1,A2,B1,B2,E)=(10,3,6,6,12)`; K/VQ complex sizes")
A("`[42,20,12,6,24,12,24,12,48,24]`; old complex sizes `[21,10,6,3,12,6,12,6,24,12]`; M2 real `[50,49]`;")
A("X 20, E 1,463, T 3,082, D4 ordered-pair orbits 325, translation H0 site-pair orbits 1,625.")
A("Zero rows: 5,134 full / 5,282 reduced; zero columns 0 after reduction.")
A("")
A("### 4.4 Hashes (current corrected export; sha256 of exact file bytes)")
A("")
A(f"Manifest `VQ_MODEL_SHA256.json`: sha256 `{manifest_sha}`, {manifest_bytes} bytes, exported `{EXPORT_UTC}`.")
A(f"Interface `VQ_MODEL_INTERFACE.md`: sha256 `{iface_sha}`, {iface_bytes} bytes.")
A("")
A("| file | bytes | sha256 |")
A("|---|---:|---|")
for fn, e in man.get("files", {}).items():
    A(f"| `{fn}` | {e['bytes']} | `{e['sha256']}` |")
for fn, e in man.get("extra_files", {}).items():
    A(f"| `{fn}` | {e['bytes']} | `{e['sha256']}` |")
A("")
A("Superseded (invalid pre-fix) hashes: see `hash_tables.old_superseded` in `MODEL_VALIDITY.json`; key ones:")
A("rowmajor `d31132f7…`, colmajor `e856cdd3…`, red rowmajor `df0cd59a…`, red colmajor `ff7e1246…`.")
A("")
A("## 5. What is verified vs unverified")
A("")
A("**Independently verified in this report (all 12 H-checks pass on the current corrected export):**")
for v in verified:
    A("- " + v)
A("")
A("**Unverified / pending:**")
for v in unverified:
    A("- " + v)
A("")
A("## 6. Invalidity risks and mitigations")
for i, v in enumerate(invalidity_risks, 1):
    A(f"{i}. {v}")
A("")
A("## 7. Worker evidence consolidated (key items)")
A("")
A("| worker | artifact (under campaign root) | finding |")
A("|---|---|---|")
for w in worker_evidence:
    A(f"| {w['agent']} | `{w['path']}` | {w['role']} |")
A("")
A("## 8. Reproduction")
A("")
A("```bash")
A("cd <repo root>/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/" + AG_REL)
A("CUDA_VISIBLE_DEVICES=\"\" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/model_validity_checks.py")
A("CUDA_VISIBLE_DEVICES=\"\" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_model_validity_report.py")
A("```")
A("")
A("`model_validity_checks.py` performs read-only hash/shape/sign/consistency and eigenvalue checks; it writes")
A("only `captured/model_validity_checks.json`. `build_model_validity_report.py` writes `MODEL_VALIDITY.json/md`,")
A("`submission.json`, `README.md`.")
A("")
A("## 9. Limitations")
for v in out["limitations"]:
    A("- " + v)
A("")
(AG / "MODEL_VALIDITY.md").write_text("\n".join(md) + "\n")

# ---------------------------------------------------------------------------
# README.md
# ---------------------------------------------------------------------------
readme = f"""# qd-p4-w22 — Consolidated MODEL_VALIDITY report (Round 2, task-44)

**Agent:** `qd-p4-w22` (Pod 4 V_Q certification) · **Round:** 2 · **Task:** `task-44`
**Write scope:** only `{AG_REL}/`. No git, no installs, no protected paths; read-only inputs; `CUDA_VISIBLE_DEVICES=""`; pinned Python `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Deliverables

| File | Contents |
|---|---|
| `MODEL_VALIDITY.json` | machine-readable consolidated model-validity report: exact definitions, operator checks, svec convention, dimension/block/hash tables, verified vs unverified, invalidity risks, worker evidence, independent checks |
| `MODEL_VALIDITY.md` | full prose report with tables |
| `submission.json` | worker submission: verdict, model state, key findings, verified checks, risks, evidence, limitations |
| `README.md` | this file |
| `scripts/model_validity_checks.py` | independent read-only checks H1–H10 on the current model (hashes, dims, svec perm, equalities/T, reduced models, VQ block identity, SCS candidate evaluation, weak-candidate VQ spectra, top-left H² reuse, sign/erratum/interface table) |
| `scripts/build_model_validity_report.py` | builds `MODEL_VALIDITY.json/md`, `submission.json`, `README.md` from current manifest + captured checks |
| `captured/model_validity_checks.json` | captured results of `model_validity_checks.py` (12/12 PASS) |

## Headline verdict

- **Intended model valid:** `K_V = [[L_H², L_HV_Q],[L_VQH, L_VQ²]] ⪰ 0` is the Gram matrix of `{{H w, V_Q w}}`; equivalently `L_(cH+dV_Q)² ⪰ 0`. `V_Q ⪯ H` / `L_RQ` is **false** and not imposed.
- **Initial export invalid (sign bug):** first re-export (16:11:21Z) stored VQ rows as `+R` instead of `−R` under `A x+s=b`; that enforced `K_V ⪯ 0`. Superseded hashes: rowmajor `d31132f7…`, colmajor `e856cdd3…`, red rowmajor `df0cd59a…`, red colmajor `ff7e1246…`. Round-1 `scs_vq_probe.py` `p≈1.697e-4` is **WITHDRAWN**.
- **Resolved erratum:** Pod1 re-exported corrected `−R` model at **16:23:35Z**, manifest sha256 `{manifest_sha}`. Current VQ rows `= −Rstack` exactly (diff nnz 0); old rows unchanged. All 12 independent checks PASS.
- **No certificate:** no exact rational/interval Farkas or primal certificate; no CLARABEL/high-precision solution. Corrected-sign SCS diagnostic (w12: 401 iters/215.8 s, inaccurate/time-limit, `p≈0.020410`, min PSD slack eig `−9.67e-5`, ineq violation `0.0204`) is neither a feasible point nor a certificate. `alpha*(C7⊠2) in {{10,11}}` remains **OPEN**.
- **Pending:** first-principles coefficient rebuild (w02 census present; w03/w13 not complete at snapshot), exact rational export, high-precision solve/Farkas, independent audit of corrected blocks.

## Reproduce

```bash
cd <repo root>/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/{AG_REL}
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/model_validity_checks.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_model_validity_report.py
```

`model_validity_checks.py` reads the current `runs/round2/pod1_quantum_upper_vq/model/` and Round-1 artifacts read-only; it writes only `captured/model_validity_checks.json`. `build_model_validity_report.py` reads the current manifest and captured checks, writes `MODEL_VALIDITY.json/md`, `submission.json`, `README.md`.

## Key evidence (worker artifacts, read-only)

- `runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md` (erratum + corrected hashes; sha256 `{iface_sha}`).
- `runs/round2/pod1_quantum_upper_vq/model/VQ_MODEL_SHA256.json` (current manifest; sha256 `{manifest_sha}`, exported `{EXPORT_UTC}`).
- `runs/round2/pod4_vq_certification/agents/qd-p4-w12/out/audit_export_sign.json`, `operator_validity.json`, `scs_corrected_sign.json`.
- `runs/round2/pod4_vq_certification/agents/qd-p4-w08/outputs/vq_model_meta.json`, `scripts/build_vq_model.py` (caught sign; corrected A_vq = −R).
- `runs/round2/pod4_vq_certification/agents/qd-p4-w20/outputs/model_validity_checks.json` (exact m=2 counterexample; corrected export structure).
- `runs/round2/pod4_vq_certification/agents/qd-p4-w01/INTERFACE_AUDIT.md`, `qd-p4-w04/outputs/audit_report.json`, `qd-p4-w17/outputs/svec_audit_ledger.json`, `qd-p4-w11/outputs/part1_counts.json`, `qd-pod4/lead_model_linalg_audit.json`.
- `runs/round2/pod4_vq_certification/agents/qd-p4-w07/outputs/sign_audit.json` (dual candidate bTy=+8.491e-5 > 0; not an exclusion).
- `runs/round2/pod4_vq_certification/agents/qd-p4-w16/outputs/direct_clarabel_corrected.json` (CLARABEL NumericalError, no result).
"""
(AG / "README.md").write_text(readme)

print("WROTE MODEL_VALIDITY.json, MODEL_VALIDITY.md, submission.json, README.md")
print("checks:", checks["summary"])
print("manifest:", manifest_sha, "interface:", iface_sha)
