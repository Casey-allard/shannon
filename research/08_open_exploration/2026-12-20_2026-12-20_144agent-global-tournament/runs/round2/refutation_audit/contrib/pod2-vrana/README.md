# Lead Round-2 refutation audit (`pod2-vrana`)

**Status:** refuted (independent exact verification + gate v7 rerun). No Round-1 file modified.

## What this reproduces

1. **Gate v7 rerun on copies** of the two frozen Round-1 candidates:
   - `P2-W04-CLOSEDWALK-FCC`: `passed=false`, failed exactly
     `gate0.monotonicity.P3_le_Kbar_2` (2.436977360452 > 2),
     `gate0.monotonicity.C4_le_Kbar_2` (2.068510089292 > 2),
     `gate0.monotonicity.P6_le_Kbar_3` (3.373720863911 > 3),
     `gate0.monotonicity.P6_le_C7` (3.373720863911 > 3.278602262107).
   - `P2-W22-MS-QUAD-47`: `passed=false`, failed exactly
     `gate0.monotonicity.P6_le_Kbar_3` (3.295081967213 = 201/61 > 3), while its P6 equals its C7 (201/61).
2. **Explicit complement-homomorphisms** (`bar(lower) -> bar(upper)`):
   - `P3 <= Kbar_2`: `f=[0,0,1]` (bar P3 edge 0-2 maps to K2 edge 0-1).
   - `C4 <= Kbar_2`: `f=[0,0,1,1]` (bar C4 = 2K2 maps to K2).
   - `P6 <= Kbar_3`: `f=[0,0,1,1,2,2]` (colour classes {0,1},{2,3},{4,5} -> K3).
   - `P6 <= C7`: `f=[0,0,4,4,2,2]` (verified on all 10 complement edges).
   All four pass exhaustive edge-preservation checks in `script.py`.
3. **Exact C7 tensor-closure counterexample** (from p2-w11, lead recheck):
   `w=19^3*51^(-223/100)` with exact big-int bounds `1<w<6/5`; `b=c=(H,L,L,L,L,L,H)`
   with `L=2(w-1)`, `H=5-4w`; `J` of size 10 is independent in C7⊠C7 and
   its `(b⊗b)` weight is `1+4(w-1)^2>1` since `w>1`. Hence `b⊗b∉STAB(C7⊠C7)^o`,
   so global tensor closure fails.

## Files / reproduction

- `script.py` (runs the two shared-v7 gates on the copies, hom checks, exact counterexample recheck); `output.json` exact captured output.
- Candidate copies: `P2-W04-CLOSEDWALK-FCC/{manifest.json,evaluate.py,output.json,gate_result.json}` and `P2-W22-MS-QUAD-47/...`.
- Independent lead checks outside this dir: `runs/round2/pod2_vrana/contrib/pod2-vrana/verify_po1_p4.py` and `verify_po1_counterexample.py`.
- Reproduce: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`.
