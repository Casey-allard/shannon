# w5_phase34_audit — Phase 34 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-171** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. n18 direct sum verified; no Phase34 w2/w4 candidate outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `scripts/phase34_audit.py`, outputs `phase34_audit.json`, `phase34_audit.log`, `verify_phase34_audit.json`.

## Verified n18 direct sum
Independent D-trie over product D; n9bestR2 calibration D39 matches known.
**n9bestR2⊕n9bestR2:** D=1521; Z=5.83694656835274; uniform K⊥ size7^12 exact P18; Ea=5.602487911091446,target=3.299095630073618,Cfull=.036682803624929886.
- **R2=.012581517534207443** (2×.00629075876710372, additive diff0); **Rφ=1.032863149578008** (diff−6.2e−15); RJ=−.04164514019953458; Rfull=.00635156973758777.
- **H−L=12ln7−18lnθ=1.7642078122227147.**
- Matches expected .012581517534/.1.032863149578/D1521.

## Pending
No Phase34 w1/w2/w4 outputs at audit time (only empty w3 dirs). Cannot audit hitting117648 nonzero, D sizes, P18 uniform membership for sheared/twisted/random candidates, w2/w4 minima/drops below .006290758767 or negative values; n6bestR2^3 other direct sums not yet verified. Pass false pending outputs. Float64 finite sums; direct product D exact; no interval/rational cert; no finite-only Θ claim.
