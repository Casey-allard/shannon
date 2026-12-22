# c7-v-w3 — Phase-29 independent adversarial audit: n12 4D hitting-plane direct sum verified exact P12; R2/R_phi positive; R_J/R_full negativity persists; no R2/R_phi counterexample; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-157`.
**Write scope:** `runs/phase29/pod_v_verify/c7-v-w3/` only (phase0–28 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase29 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE29_RESULTS absent close—worker outputs only. Pod E n12 not separately audited.

## n12 direct-sum P12 point verified
K9(best-R2 shear)⊕line(1,2,3): rows [4,5,0,2,5,1,1,0,0,0,0,0],[5,3,4,5,5,6,6,1,1,0,0,0],[0,0,0,0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]. |K|2401, all2400 nonzero hit{3,4},K∩D12={0}; D=Kperp∩D12 size117,Z=3.241831803465=7^8θ^-12 residual−9.5e−22; W12p=θ^-12 1; uniform Kperp exact P12 u1 minimizer.
Independent D-trie: Ea3.565491918657,target2.099584862043,Cfull.112588932558,Rfull+.084426995957; EC[.6502168169,.8197987733,.6108929884,.8187468072,1,.7358230563,1,1,1,.5878471828,1,1]; R_J.060428640989,R2.087541969856,R_phi.668922237743 all positive; H−L1.176138541482>Rphi. Matches w5 additive values to1e−12.

## n12 direct products/r1 probes all R2/Rphi positive
lead×lead R2.380506946,Rphi.657640101,Rfull−.130694002,RJ.211297534; K*×K* R2.061494216,Rphi.656389157,Rfull.096342222,RJ−.040796240; lead×K* R2.221000581,Rphi.657014629,Rfull−.017175890,RJ.085250647. n9×line bestR2 R2.087541970,Rphi.668922238; bestRphi R2.342702699,Rphi.582173454; K*×line R2.193249530,Rphi.633175904; three lines R2.325004844,Rphi.609962652. Additivity checks~1e−14. w3 r1 n9-lead-split20 probes R2[.39735035,.44658082],Rphi[.66988029,.70918549],Rfull[−.17525950,−.06346403],RJ[.26554330,.30249500] positive R2/Rphi. R_J/Rfull negativity persists n12; R2/Rphi survive; H−L1.176138541482.

## w2 n12 shear search
K12=K9×0+span{(u,L)},L=(1,2,3),u sampled1745 cosets modK9 for5 K9 bases(bestR2,bestRphi,leadK6,Kstar,three_lines)=8725 evals. Best R2 per base .0875419699,.3427026987,.3527558952,.1932495302,.3250048444 positive; best Rphi .6689222377,.5821734541,.6338013765,.6331759044,.6099626518 positive; RJ best per base .0349975,.2591267,.2449910,.1172473,.3040453 positive. No R2/Rphi≤0; sampled only/no global proof/cert.

## w1/w4
w1_n12_products and w4_n12_opt scripts running at close, no outputs; no claims/minima verified from w1/w4; no negative R2/Rphi reported. w5 pass true available data.

## Deliverables
- `submission.json` —5 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p29_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p29_receipts.{json,out}, phase29_pods_poll.log.

**Bottom line:** n12 direct-sum K9bestR2⊕line verified P12: R2.08754197,Rphi.66892224,RJ.06042864,Rfull.08442700 positive; H−L1.17613854. All n12 direct products/r1 probes positive R2/Rphi; R_J negative K*×K*−.040796; Rfull negative lead×lead−.130694,lead×K*−.017176. w2 8725 shears best R2.08754197–.35275590, best Rphi.58217345–.66892224 positive. w1/w4 running no outputs; w5 pass true. No R2/Rphi counterexample/proof/cert; Pod S root/Pod L absent; no Θ(C7) proof; corridor unchanged.

## Addendum — w1/w4 final outputs arrived near close (all R2/R_phi positive)
- **w1 final:** 7 n12 K4 verified exact P12, |K|2401/2400 hit, D sizes81..169. Order-scan minima all R2/Rphi positive: lead⊕lead R2 `.1194501310`, Rphi `.6546544379`; **K*⊕K* R2 `.0439108645`, Rphi `.6395851596`**; K*⊕lead `.0816804977/.6394903284`; lead⊕K* `.0816804977/.6547492691`; n9bestR2⊕line `.0875419699/.6165358543`; n9bestRphi⊕line `.1899275727/.5821734541`; four lines `.3250048444/.6099626518`. R_J negative only K*⊕K* base/min `−.0407962399`; R_full negative lead⊕lead `−.1306940016`, mixed `−.0171758897`; no R2/Rphi≤0.
- **w4 final:** tested **5559**, wall101.87s, **negative_count0 for R2/Rphi**; summary min_R2 `.087541969856` (baseline direct, searched best permutation `.0899069` higher), min_R_phi **`.573899143626` positive**; best_Rphi candidate A141,R2 `.348599872`,RJ `.272202479`,Rfull `−.047301849`; no R2/Rphi≤0, none below n6/n9 minima.
- Updated ledger: P29-N4 now **VALID FINAL w1/w4 / R2,R_PHI POSITIVE**; no w1/w4 negative R2/Rphi.
