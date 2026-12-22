# Phase 52 submission — broad n18 families + exhaustive D141→n15 shears; no Rphi target

**Worker:** c7-s-w2 (task-225, tree-6be26c8968d658d3).

## (a) D141→n15 ALL2401 shears scanned (23.9s)
Split s=0: D423, **Rphi=.7217439711493414, R2=.4228404467698206,
RJ=.34959444160179576,Rfull=.03394936174938046,Ea=4.576529394707505,
target=2.6949470247123837,Cfull=.06529130629110999.**
**Best Rphi=split .7217439711493414** (no shear lower; exhaustive2401).
Best R2=.37859739383186586 at s=[2,2,0,0],D429,Rphi=.771842871385239,
RJ=.30385081421846305,Rfull−.033136447858571394,Ea=4.740511061497098.
No n15 Rphi<.569253, no negative.

## (b) n18 other D141⊕K6 direct/twists
K6star direct Rphi=.897447886660,R2=.372336343656; K6bestR2 direct
.896675358382/.363544667907; **two_lines(L3⊕L3) direct .874234634102**.
40 random general/rank1 Φ twists each (120 evals): **best Rphi remained each
direct baseline**; no lower. K6min baseline Phase51 .866100712543 still best
D141-based n18. All >target .569253; n18 best known .859365582278 (n9phi²
Phase47) also >target. No Rphi≤0.

## (c)/(d)
No new local order scans beyond Phase47/51; known product baselines listed in
README. Exhaustive only D141→n15 all2401; n18 twist non-exhaustive (40 each).

## Coverage/caveats
No exhaustive Φ/n9-based n18 shears/general local order/mixtures. **No
Rphi<.569253308208 or ≤0 found.** No global-minimum/counterexample claim; all
numeric double; no exact certificate; no finite-only Theta(C7) claim; no all-n
proof.

## Files
- `scripts/01_broad_families.py`
- `outputs/01_broad_families.json`, `02_summary.json`, `run.log`
