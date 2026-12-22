# w5_phase34_audit — Phase 34 n18 D-trie audit (early: worker outputs absent)

**Worker:** `c7-s-w5` · **task-171** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase34/pod_s_spectral/w5_phase34_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** n18 direct-sum calibration verified; no Phase34 w2/w4 search or candidate outputs at audit time.

## Files
- `scripts/phase34_audit.py` — independent D-trie over product D (D1×D1); `outputs/phase34_audit.json`.
- `outputs/phase34_audit.log`, `outputs/verify_phase34_audit.json`.

## Certified n18 direct sum
n9bestR2 calibration D39,R2=.006290758767103721,Rφ=.5164315747890071,RJ=−.02082257009973154,Rfull=.003175784868794107.
**n9bestR2⊕n9bestR2:** D=D1×D1=1521; Z=5.83694656835274; uniform K⊥ size7^12 exact P18; Ea=5.602487911091446,target=3.299095630073618,Cfull=.036682803624929886.
- **R2=.012581517534207443** (=2×.00629075876710372; additive diff0).
- **Rφ=1.032863149578008** (=2×; diff−6.2e−15), RJ=−.04164514019953458, Rfull=.00635156973758777.
- **H−L=12ln7−18lnθ=1.7642078122227147.**
- Matches lead expected .012581517534/.1.032863149578/D1521.

## Pending
No Phase34 w1/w2/w4 outputs present (only empty w3 dirs). Cannot audit n18 hitting117648 nonzero, D sizes, uniform K⊥7^12 P18 membership, w2/w4 shear/twist/random candidates, drops below .006290758767, or negative minima; n6bestR2^3 other direct sums not yet recomputed. Pass false pending outputs. Float64 finite sums; direct product D exact; no interval/rational cert; no finite-only Θ claim.
