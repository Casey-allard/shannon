# Pod S / W3 Phase 102 — exact rank1 P1/full-gain BnB/MILP attack on n24new,n30new (honest partial)

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase102; parent `c7-pod-s`) |
| scope | `runs/phase102/pod_s_spectral/w3_bnb_exact_p1/` only |
| status | **PARTIAL — no proof/upper certificate completed and no counterexample found.** Exact D/Z/rank and best-known P1/full-cost gaps verified; scipy1.18.1 + highspy installed; exact MILP formulated but not solved to completion; no rigorous P1max≤p* or full-cost≥target proof obtained here. No arbitrary caps claimed; gap remains open. |

## 0. Verified data / thresholds

* B=n24new D22755, Z=10.509473441956604, Wspan rank14; p_y=U^wt/Z full.
* B=n30new D355543, Z=18.92239902041133, Wspan rank19.
* p*=.5260475418008436; gamma=.04507545880914533; threshold 21gamma=**.946584634992052**.
* Full coset cost uses all seven π_c: `R0−δπ1+(R2−R0)π2+(R3−R0)π3`; R(±2t*)=1.025850155424>R0; R(±3t*)=1.070974171844>R0. P1>p* necessary but not sufficient; full cost check essential.

## 1. Best-known functionals verified directly

* **n24new:** v coords (Phase101 basis) [1,0,0,0,0,0,0,0,0,0,0,1,0,0]; P1=**.49845663482408276**; p*−P1=**.02759090697676081**; π=[.4382568199749627,.2492283174120414,.03164327260047721,0,0,.03164327260047721,.24922831741204138]; full cost=**.9515976820262012**; threshold gap **+.005013047034149176**; full rate=.04531417533458101 = gamma+2.3871652543567407e−4; P1_gt_pstar=False; full_cost_below=False.
* **n30new:** best known ambient coordinate col22; P1=**.5101904411334428**; p*−P1=**.01585710066740076**; π=[.4898095588665573,.2550952205667214,0,0,0,0,.2550952205667214]; full cost=**.9465940752990498**; threshold gap **+9.44030699778775e−06**; full rate=.0450759083475738 = gamma+4.495384284680659e−7; P1_gt_pstar=False; full_cost_below=False.
* No counterexample found; n30 full-cost gap is very small (~9.44e−6), so numerical float search alone cannot prove; exact/rational proof needed.

## 2. Exact MILP / BnB attempt + status

* Tools checked: scipy1.18.1 has `scipy.optimize.milp`; `highspy` import available; no pulp/ortools.
* Exact MILP formulation derived: integer v∈F7^d (d14/19), per row residue r_i=Σ y_ij v_j−7q_i ∈[−3,3], binary u_i,v_i with big-M equalities forcing u_i=1⇒r_i=1 and v_i=1⇒r_i=−1, u_i+v_i≤1; objective Σ p_i(u_i+v_i) or full gain; exact integer rational structure (p are algebraic float weights, can use interval). Size n24 ~68k vars/constraints; n30 ~1.78M vars; sparse but not solved here.
* BnB: Phase101 w1 reference partial statuses: n24new nodes3,145,728,pruned2,696,331,leaves0,stopped complete=False; n30new nodes300,001,pruned257,131,leaves0,complete=False; both no leaf counterexample. Phase102 sibling factor-enumeration attempts observed incomplete/initial errors at read; not relied upon.
* **Our Phase102 run:** verified exact D/Z/rank/best-known gaps only; did not complete MILP or an independent full BnB tree; no rigorous upper bound certificate; report **partial gap**, not proof. `outputs/01_attack.json` records this status honestly (`honest_status='PARTIAL...'`).

## 3. What remains / guidance

* Need rigorous upper bound P1max≤p* and full-gain bound for both; n30 full cost is only 9.44e−6 above threshold, so P1 bound alone (gap1.59e−2 to p*) could still allow full gain via low π2/π3? Full gain condition: cost<21gamma requires δ(π1−p*)>c2π2+c3π3; best P1 .510 gives deficit δ*(p*−P1)=9.44e−6; any π2/π3 positive worsens, so full-cost gap equals that if πbad=0. Need exclude P1>.51019044 with πbad tiny or any P1>p*; BnB on full gain objective G=δπ1−c2π2−c3π3 with target δp* may prune much better than P1 alone because rows in bad residues contribute negative; recommend branch-and-bound with G objective and factor F2 decomposition (n24=n21+n3, n30=n21+n9 cosets) + low-weight forced ranks; no arbitrary caps; if no completion report partial bound.
* No Θ overclaim/no finite-only Θ; recurrence-only; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.

## 4. Files

`scripts/01_attack.py` → `outputs/01_attack.json` (+log): verified data/best gaps, MILP formulation size/status, honest partial declaration. Pinned Python; no git/installs/pycache/outside writes.
