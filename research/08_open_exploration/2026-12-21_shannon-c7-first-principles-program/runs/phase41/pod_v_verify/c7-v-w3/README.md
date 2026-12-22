# c7-v-w3 — Phase-41 independent adversarial audit: NO Pod S HiGHS random-objective P6 LP vertices/A/numeric R2,Rphi (w1/w2 absent); w3 P6 theory valid and mixed-baseline flagged; w4 3×336 same-K coset scans+2×56 random_q best baseline no improvement; w5 early incomplete; no drop/counterexample; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-193`.
**Write scope:** `runs/phase41/pod_v_verify/c7-v-w3/` only (phase0–40 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase41 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE41_RESULTS absent close—worker outputs w3,w4,w5 only; w1/w2 ABSENT. Pod E not audited.

## w3 P6 theory valid
P6 N=7^6=117649,rank W6=15625,affine_dim102024; sum p=1 implied by W6p=theta^-6 1 (sum rows (7/theta)^6Σp=theta^-6*7^6=(7/theta)^6); generic vertex support≤15625. Crystal vertex proof: uniform Kperp support2401; q supported H,Wq=0 ⇒ zero-mode Fourier A6 & qhat constant on K cosets,qhat(0)=0; every nonzero K coset meets B6 because K+B6=F7^6 checked cosets_hit_P6=2401/2401 all7 hitting orbit reps(Phase27 exhaustive7) ⇒ q=0 ⇒ W|H injective ⇒ extreme point/vertex full P6. Sound theory; crystals highly degenerate support2401 vs generic≤15625.
Known values: K* canonical R2 .030747107975,Rphi .328194578473,RJ−.02039811996,D11; leadK R2 .190253473026,Rphi .328820050558,RJ−.0208225701,D13; n6 R2min orbit R2 .021955432225 (w4 sampled order Rphi .327422050195; w3 notes other order Rphi .312163109); global n6 Rphi-min separate orbit/order Rphi .296847404346 with R2 .047651994(w3 note)/.171954789950(w4 scan). R2/Rphi order-dependent. Lead baseline .030747108/.296847404 mixes K* R2 with different orbit/order Rphi-min—NOT one crystal; w5 flags. w3 random_objective_vertex descriptive only; no numeric random LP vertices/bound.

## w4 local same-K scans valid sampled no improvement
single_coset_scans three crystals orbit5_R2min,Kstar,Rphimin_scan each336 tested; best R2/Rphi delta0 baseline meta delta0 no improvement: orbit5 .021955432225/.327422050195; Kstar .030747107975/.328194578473; Rphimin_scan .171954789950/.296847404341. random_q only orbit5_R2min,Rphimin_scan each56 tested; best baseline equal1e−14; leadK not scanned. No lower R2/Rphi/no R2/Rphi≤0; same-K cosets/local only, not full P6 LP vertices/distinct-K; sampled only.

## No random-objective P6 LP vertex outputs
w1/w2 dirs ABSENT: no A matrix built/saved, no numerical A shape/rank, no HiGHS statuses/objectives/support/residual/nonneg/basic-vertex checks, no generic sampled vertex R2/Rphi values. No drop/counterexample/evidence below n6 minima from random LP vertices.

## w5 early incomplete
pass FALSE,audit_complete FALSE,core_checks_pass TRUE: known n6 crystal baselines recorded/clarified; reason no Phase41 P6 matrix A/build/LP vertex outputs at audit time; discrepancies no worker outputs/matrix/LP unaudited. w3 theory/w4 local scans later appeared but no LP vertices/A matrix; w5 not updated; no final PASS/cert.

## Deliverables
- `submission.json` —5 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p41_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p41_receipts.{json,out}, phase41_pods_poll.log.

**Bottom line:** NO HiGHS random-objective P6 LP vertices/A/numeric R2/Rphi from Pod S (w1/w2 absent). w3 P6 theory valid N117649,rank15625,dim102024,sum implied; crystal vertex proof W|H injective/K+B6=F7^6 all7 reps; baselines clarified (lead .030747108/.296847404 mixes K* R2 with other-orbit/order Rphi-min not one crystal; order-dependent). w4 same-K scans 3×336 coset scans best delta0 no improvement; random_q2×56 best baseline equal; same-K only. w5 early pass false/incomplete/core true. No R2/Rphi≤0/no drop below n6 minima/no LP vertex numeric result; no Θ(C7) proof; Pod S root/Pod L absent; Pod E not audited; corridor unchanged.
