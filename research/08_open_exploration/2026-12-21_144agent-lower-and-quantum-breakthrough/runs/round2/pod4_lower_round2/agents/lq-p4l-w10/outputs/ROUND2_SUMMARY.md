# R2-6 W10 round-2 summary

- **No m=11 code / no `<1e-12` candidate.** No `povm_code` manifest created.
- **Best near-candidate (PSD, general PSD beta at r=16):** GNS extraction from
  the round-1 degree-3 m=11 SCS p=0.0005 pseudo-moment, normalized `Tr rho=1`:
  `min_eig_beta=+3.53e-6`, `sum_residual=1.1e-16`,
  `cross_product_fro_max=2.290778e-5`. Array:
  `outputs/arrays/gns_r16_raw.npz` (`rho`,`betas`).
- **Other GNS ranks:** r=9 cross `5.1184e-5`, r=4 cross `1.2976e-4` (both PSD);
  r=25/36 normalized betas have tiny negative eigenvalues (~−2.8e−6, −2.0e−6)
  with cross 1.67e−5 / 8.60e−6 (not PSD; outside r≤16).
- **Block-frame polish:** complete general-PSD `K=r` frame, fast identities
  `β=(A)^H A`, `Fo=Σ tr(β_i (S_tot−S_i))`, `∇Fo=2 A_i(S_tot−S_i)`;
  r=16 warm start, 250 Stiefel-Adam steps, lr 0.01, 123.5 s:
  Fo 2.34704→0.711222, Q Stiefel error 3.55e−15, sum residual 7.2e−16,
  min_eig_beta −8.1e−17, but validation `cross_product_fro_max=8.08e−2`
  (worse than raw GNS: surrogate misalignment / rank collapse of 6 lam modes).
- **SDP context:** round-1 `θ=θ'=11.0069156990…` (CLARABEL θ optimal
  11.0069157246978, θ′ 11.0069157012986); HS-Gram m≤11 / m=12 infeasible;
  twirled Shor trivial. No new CLARABEL SDP solve in the wrap-up window; SCS
  pseudo-moment used only as a seed, not as a certificate.
- **Falsifier:** residual `<1e-12` ensemble via `common.verify_ensemble` would be
  a candidate m=11 code; absence is only negative numerical evidence.
