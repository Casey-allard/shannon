# Chunk 27 — Independent Gamma Verification Report

- **OVERALL:** `PASS` | `failed=[]`
- **Runtime:** `0.339 s` (single-threaded, zero shared code)
- Alpha `results.json` SHA-256: `eb8974c97a96292ca3d581f6903cae0bed9fc56d9385351ff92290c279471d39`
- Beta `results.json` SHA-256: `e271ded233df82def13a2d71c8930445e600fbd325bffb335842d8c01b90c8e6`

## Checks
```json
{
  "chunk": 27,
  "date": "2026-12-23",
  "hygiene": {
    "py_compile": "OK",
    "ast_audit": "OK",
    "n_scripts": 3
  },
  "alpha": {
    "status": "PASS",
    "part_a": {
      "C_7^4_M108": {
        "max_rel_int_err": 2.886579864025324e-14,
        "lovasz_defect_rel_err": 3.747790859296553e-15,
        "Type1_total": 232,
        "Type1_N0": 0,
        "Type1_N1": 4,
        "Type2_total": 40,
        "Type2_N0": 0
      },
      "C_7^5_M367": {
        "max_rel_int_err": 3.270946731861258e-14,
        "lovasz_defect_rel_err": 7.164336492735853e-15,
        "Type1_total": 1320,
        "Type1_N0": 0,
        "Type1_N1": 4,
        "Type2_total": 121,
        "Type2_N0": 0
      }
    },
    "d5_witness": {
      "max_B0_leak": 9.090913760861507e-18,
      "Q_5": 5.353881277434654e-15,
      "Phi_box": 0.0259375413757711
    }
  },
  "beta": {
    "status": "PASS",
    "checks": {
      "eps_0.10": {
        "delta_min": 0.2502097976368418,
        "C7_x_Cbar7_diag14_1_7": 0.9863775905202158,
        "C7_x_Cbar7_milp_1_7": 0.986377590514181,
        "C7_x_Cbar7_milp_002": 1.0000834266550882,
        "C7_x_C7_milp_002": 0.9917234183756479,
        "H8_pullback_max_IS": 1.0000000000647289
      },
      "eps_0.20": {
        "delta_min": 0.4269065584707903,
        "C7_x_Cbar7_diag14_1_7": 0.9794357648955065,
        "C7_x_Cbar7_milp_1_7": 0.9794357648897453,
        "C7_x_Cbar7_milp_002": 1.0001941529677696,
        "C7_x_C7_milp_002": 1.0002154217776562,
        "H8_pullback_max_IS": 1.000000000047034
      }
    },
    "eps_010_min_duality_slack": 0.0
  },
  "alpha_results_sha256": "eb8974c97a96292ca3d581f6903cae0bed9fc56d9385351ff92290c279471d39",
  "beta_results_sha256": "e271ded233df82def13a2d71c8930445e600fbd325bffb335842d8c01b90c8e6",
  "runtime_seconds": 0.339,
  "overall": "PASS",
  "failed": []
}
```
