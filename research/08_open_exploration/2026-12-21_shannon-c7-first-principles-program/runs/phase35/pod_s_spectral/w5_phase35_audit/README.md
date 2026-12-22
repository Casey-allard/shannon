# w5_phase35_audit — Phase 35 support-type audit (final re-audit)

**Worker:** `c7-s-w5` · **task-174** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase35/pod_s_spectral/w5_phase35_audit/`.
**Status:** final re-audit complete; **`pass:true`, `audit_complete:true`**, early audit superseded; discrepancy only w2 "certifies" wording (numeric identity). 

## Files
- `scripts/phase35_audit.py` — independent baseline trie node/support-type extraction; `outputs/phase35_audit.json`.
- `outputs/phase35_audit.log`, `outputs/verify_phase35_audit.json`.

## Certified baseline trie
D=39,Z=2.4159773526158603,Ea=2.801243955545724,target=1.6495478150368095; **total nodes185**.
| i | nodes | EC | Elog | gap | support types (type:count,mass) |
|---:|---:|---:|---:|---:|---|
|0|1|.650216817|.430449407|0|3:1,1.0|
|1|3|.819798773|.201015804|.00231944|3:1,.792959;2:2,.207041|
|2|7|.610892988|.510114941|.01728146|3:1,.728516;1:4,.100206;2:2,.171278|
|3|11|.818746807|.200706920|.00072653|3:1,.536006;2:10,.463994|
|4|23|1|0|0|1:23,1|
|5|23|.735823056|.313551502|.00678590|3:5,.754173;1:12,.100206;2:6,.145621|
|6–8|39 each|1|0|0|1:39 each|
- Node masses sum1 every level; supports only sizes1,2,3; C atom distributions/node lists saved.
- ΣElog=1.6558385738039127; Σgaps=.027113328866835346; **R2=.006290758767103721; RJ=−.02082257009973154.** All match Phase31/32 moments.

## Pending
No w2 support-type envelope (formulas/masses/conditional moments/residual), no w4 n12/n15 support-type extraction, no w3 finite-state/KKT assessment at audit time. Pass false pending outputs; no finite-only Θ claim.

## Final re-audit (w1/w2/w3/w4 outputs present)
- **w1:** independently confirmed all185 nodes/counts/support masses/EC/mu/var/k3; **within each (level,support-type) C constant** (20 groups, zero violations). Global type totals match: singleton156 mass4.200412080, adjacent pair12 mass.616243729, gap2 pair8 mass.371690065, contiguous triple9 mass3.811654127.
- **w2 type envelope:** sum_barG_type=.027113328866836095 vs actual gaps .027113328866836428, residual_type3.30e−16; sum_barG_size=.027110716433222, residual2.6124e−6. RJ+barG_type=.006290758767103888≈R2; c_type≈.000698973196345≈c0. Because each type class has variable conditional variance0 and single C, exact recovery is an algebraic identity (E[e^-Y]=e^-μ within class), not a new inequality; 'certifies' is numerical/tautological only, not rigorous interval; no overclaim beyond finite n9 baseline.
- **w4:** n9,n18,n12,n15 crystal/direct-sum products tested; **only same four types s1,s2_d1,s2_d2,s3, no new types**; barG_type matches gap~1e−12 and values match our direct sums; no all-n claim.
- **w3:** finite-state/KKT assessment: types same four; state grows exponentially; no all-n finite-state/KKT certificate; qualitative only, consistent with our nodes.
- **Conclusion:** support-type envelope closes baseline gap only by exact type grouping; no universal/all-n result; pass:true, audit_complete:true; discrepancy only 'certifies' wording (numeric identity). No finite-only Θ claim.
