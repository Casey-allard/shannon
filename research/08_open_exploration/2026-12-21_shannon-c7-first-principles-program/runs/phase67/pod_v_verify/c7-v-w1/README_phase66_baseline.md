# c7-v-w1 — Phase-66 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 66 (goal round 65), timeline tree tree-6be26c8968d658d3, write scope only runs/phase66/pod_v_verify/c7-v-w1/; phase0–65 read-only. Pinned env as assigned. Baseline docs README_phase65_baseline.md, submission_phase65_baseline.md; phase65 hash baseline outputs/phase65_hashes_baseline.json.

## Answer — NEW n18 R_phi record `.8544368358573444`

Own full n18 evaluator (RREF; brute all117648 nonzero hitting; MITM box D split9+9; full sequential trie depth18) for **n18new = n15new ⊕ line L=(1,2,3)**:
- K18 rows = n15new rows padded three zeros + `[0^15|1,2,3]`.
- **rank6, pivots [0,1,2,4,5,15], hitting bad0/117648, D1617, Z5.83694656835274, Ea5.79095590796649, target3.4100773858161406, Cfull.03674883664773287, R_phi `.8544368358573444`, R2 `.5104226738473878` positive, R_J `.39946390534095366`, R_full `−.10642867614778861`.**
- EC `[.5332012186611819,.5596792489068705,.5953465671298609,.8593039569545373,.5462014826407746,.968896464983392,1,.5629375388128842,1,1,.8287725106518734,1,1,1,1,.5878471827791373,1,1]`.
- **Beats previous n18 record `.8559356846309738` by `.0014988487736294`; positive and above n9 `.429682791149`; no Rphi≤0/no counterexample/no Θ proof.** Predicted `.8544368358573396` differs4.8e−15; full trie confirms additive product. w4 independent gives same `.8544368358573444`; own full n18 exact.

n15new factor own phase65: rank5,D539,R_phi `.70194617290369`,R2 `.4291714627587333`,R_J `.3182126942523329`,R_full `−.18767988723644136`,Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509569,Z4.349988393135242. Line own: rank1,D3,R_phi `.1524906629536505`,R2=R_J=R_full `.08125121108865302`,Ea.7642479631112005,target.4500370470057175.

## Additive n21 / n24 options (own; structural hitting/product proof)
D multiplicative/rank additive/hitting factors brute bad0 (n15new16806,line6,n18new117648,K6min48,n9C1342); products hit structurally (any nonzero tuple has nonzero factor codeword hitting), including n18new² rank12 cannot brute all7^12. Z/Cfull multiplicative; Rphi,R2,RJ,Rfull,Ea,target additive; HminusL=logZ additive.

| product | rank | D | R_phi | R2 | R_J | R_full | H−L | vs record |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **n18new = n15new⊕L3** |6|1617|**.8544368358573444**|.5104226738473878|.39946390534095366|−.10642867614778861|1.7642078122227134|beats old n18 .8559356846309738|
| n15new⊕K6min (n21) |7|5929|.998793577245048|.6011262527082968|.4641037137023978|−.1395087761578946|2.0582424475931655|above current n21 .9887710714387499|
| n18new⊕L3 (n21) |7|4851|1.0069274988109949|.5916738849360408|.4807151164296067|−.025177465059135595|2.0582424475931655|above current n21|
| n18new⊕K6min (n24) |8|17787|1.1512842401987025|.6823774637969513|.5453549247910185|−.058257565069241846|2.3522770829636177|above current n24 best|
| n15new⊕n9C1 (n24) |8|22099|1.1316289640528205|.690622950410215|.5208422673900046|−.23482432975699896|2.3522770829636177|lowest new n24 but above old best|
| n18new² (n24) |12|2614689|1.7088736717146888|1.0208453476947756|.7989278106819073|−.21285735229557723|3.528415624445427|structural hit; above old best|

**No new n21 record:** current absolute n21 record remains D153×n9C1 `.9887710714387499`; both new n21 options are higher by `.010022506` and `.018156427`. **No new n24 record:** current best n24 D153² remains `1.1181765605792249`; new options all above (lowest new n24 n15new⊕n9C1 `1.13162896405282`, +.0134524). All positive/no Rphi≤0.

## Worker audit / artifacts
- **Pod S w4 independent full n18:** rank6,bad0/117648,D1617,R_phi `.8544368358573444`,R2 `.5104226738473847`,RJ `.3994639053409448`,Rfull−.10642867614778861 — matches own ~e−14; comparisons/additivity/landscape match own.
- **Pod S w1:** `candidates['n18_n15new+L3']` corrected additive R_phi `.8544368358573373`,D1617,R2.5104226738473854 valid (matches own/w4); all its candidate-table additive values valid. **But its internal `n18_new` block is INVALID:** D_direct_cartesian14553 (=539*27, used full box of line instead of kernel D3=3),Z40.8586,Rphi2.9217,R2 2.53997,D_match False, improvement−2.0658 — ignore; do not cite as result.
- **Pod S w2 independent n18:** rank6,bad0/117648,D1617,R_phi `.854436835850136` (~7.2e−12 LOWER than exact `.8544368358573444` due grid/φ-cache rounding),R2 `.5104226738474202`; **rounding artifact not a lower record; use exact own/w4 value.** Its n15new fast `.7019461728973959` is ~6.3e−12 below exact `.70194617290369` rounding. **w2 alternatives['n15new_plus_n9bestRphi'].Rphi_eval 2.180909959 is an evaluator bug** vs predicted1.131628964/own1.13162896405282; ignore eval. Its n18new⊕K6min and n18new⊕L3 eval match additive within1e−11; order tests258 evals no lower.
- **Pod S w5 early:**passfalse no worker outputs at snapshot; superseded. **Pod E outputs absent at audit snapshot; not relied on.**

## Carried/verdict
New n18 record `.8544368358573444` (rank6,D1617,positive,R2 positive) supersedes old n18 `.8559356846309738`; n15 record remains `.70194617290369` (D539); n21 record remains `.9887710714387499`; n24 best remains `1.1181765605792249`; n12 D153 Rphi `.5590882802896151`; n9 `.429682791149`; finite negative-R2 witnesses D149 `−.098152577055`/Rphi+.643255619926,D173 `−.091859078475`/Rphi+.626351; R2 positivity refuted finite n12; Rphi actual tested positive unproved. **Finite tensor constructions; no all-n positivity/no Θ proof; no Rphi≤0; corridor unchanged3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954; α(C7⁴)=108 never upper (authority108–112,Lean114).**

## Receipts
outputs/selftest_phase66.json,outputs/phase66_claim_audit.json,outputs/n18new_phase66_audit.json,outputs/own_n18new.json,outputs/own_additive_products_phase66.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
