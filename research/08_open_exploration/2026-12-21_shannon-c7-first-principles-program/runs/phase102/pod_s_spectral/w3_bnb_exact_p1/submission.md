# W3 Phase-102 submission to `c7-pod-s` — HONEST PARTIAL (no proof, no counterexample)

**Worker:** `c7-s-w3` (timeline solve-phase102). Scope `runs/phase102/pod_s_spectral/w3_bnb_exact_p1/` only. Pinned Python; no writes outside scope.

## Status
**PARTIAL:** exact D/Z/rank and best-known full-cost gaps verified; scipy1.18.1+highspy available and exact MILP formulated; no complete MILP/BnB run/certificate in this worker; **no rigorous P1max≤p* or full-cost≥threshold proof obtained; no counterexample found.** Gap remains open. No arbitrary caps claimed.

## Verified exact data/thresholds
n24new D22755,Z10.509473441956604,span14; n30new D355543,Z18.92239902041133,span19; p*=.5260475418008436;gamma=.04507545880914533;threshold21gamma=.946584634992052.

## Best-known verified functionals
- **n24new:** P1=**.49845663482408276**, p*−P1=**.02759090697676081**; π=[.4382568199749627,.2492283174120414,.03164327260047721,0,0,.03164327260047721,.24922831741204138]; full cost=**.9515976820262012**, threshold gap **+.005013047034149176**, rate=.04531417533458101 (+2.387e−4 vs gamma); P1>p*=False, cost<threshold=False.
- **n30new** (ambient col22): P1=**.5101904411334428**, p*−P1=**.01585710066740076**; π=[.4898095588665573,.2550952205667214,0,0,0,0,.2550952205667214]; full cost=**.9465940752990498**, threshold gap **+9.44030699778775e−06**, rate=.0450759083475738 (+4.495e−7); P1>p*=False, cost<threshold=False.
- No counterexample; n30 full-cost gap tiny9.44e−6 needs exact proof.

## MILP/BnB attempt/coverage
Tools available scipy.milp1.18.1/highspy. Exact integer formulation derived (v∈F7^d; row residues with q,r integer; binary indicators for r=±1; objective P1 or gain); sizes ~68k vars n24,~1.78M n30; not solved here. Phase101 w1 partial BnB refs: n24 nodes3.145M leaves0 completeFalse; n30 nodes300k leaves0 completeFalse. Phase102 sibling factor-enum incomplete/errors at read; not relied on. Our outputs/01_attack.json records only verified gaps + partial status; no proof claimed.

## Guidance/limits
Full gain objective G=δπ1−c2π2−c3π3 target δp* may prune better than P1; exploit F2 decomposition (n24=n21+n3,n30=n21+n9 cosets)+low-weight forced ranks; no arbitrary caps. Recurrence-only; no Θ overclaim/no finite-only Θ; corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged. Files README.md,submission.md/json,scripts/01_attack.py,outputs/01_attack.json/log.
