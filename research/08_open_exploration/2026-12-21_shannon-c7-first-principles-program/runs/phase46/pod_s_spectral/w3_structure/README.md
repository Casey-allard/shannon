# Pod S / W3 Phase 46 — D171 structure and **VALID n12 R2<0 counterexample found by double edit**

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-207, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase46/pod_s_spectral/w3_structure/` only |
| status | phase-46 complete; D171 reproduced/analyzed; **double edit row3=5e_6+5e_7+L is rank4, hitting2400/0 bad, D149, R2=−.012314902275<0** (verified two independent evaluators); Rphi still positive .658238; no finite-only Θ claim |

## 0. URGENT main result: valid n12 R2<0 witness

Start from D171 (rows below); add a second entry **5 at 0-index k=7** to row3:
\[
K12_{\rm neg}=\begin{pmatrix}
4&5&0&5&2&1&1&3&4&4&0&0\\
5&3&4&5&5&6&5&3&1&2&0&0\\
0&0&0&0&0&0&1&2&3&2&0&0\\
0&0&0&0&0&0&5&5&0&1&2&3
\end{pmatrix}.
\]
Direct independent checks (our direct 3^12 enumeration and `p36.stats` evaluator):
* rank mod7=**4**; all 7^4=2401 coefficient vectors (**2400 nonzero**) enumerated, **hitting bad=0**.
* D=K⊥∩{0,±1}^12: **149**; Z=**3.241831803464918**; weight histogram `{0:1,3:2,4:6,5:6,6:6,7:20,8:26,9:34,10:32,11:14,12:2}`.
* E[a]=**3.93151689969175**, target=**2.315123286148564**, Cfull=**.1087244940081951**
* **R2=−.0123149022747651 < 0**; Rphi=**.658238108060678>0**; RJ=−.053207557048811; Rfull=−.096185111771239; H−L12=1.176138541>0.
* EC=[.619099591,.755359142,.568525443,.896602162,.807790870,.745963071,.725074309,1,1,1,1,1]; Elog total=2.302808384 (R2+target), Ephi total=2.973361394 (Rphi+target).

This is a genuine **P12 hitting crystal / uniform K12⊥** and **refutes positivity of R2 at n12**. Rphi remains positive, so it is NOT an Rphi counterexample; no all-n claim. Among 48 two-entry additions to row3 of D171, this is the only hitting-valid one; it lowers R2 from D171 .013283 to −.012315.

## 1. D171 reproduced / relation to Phase44 witness

D171 rows:
r0=(4,5,0,5,2,1,1,3,4,4,0,0), r1=(5,3,4,5,5,6,5,3,1,2,0,0), r2=(0,0,0,0,0,0,1,2,3,2,0,0), r3=(0,0,0,0,0,0,5,0,0,1,2,3).

* Rows0–2 K9 part after **swap 0-index coordinates3↔4** is K9gap reordered: first9 rows are [4,5,0,5,2,1,1,3,4], [5,3,4,5,5,6,5,3,1], [0,0,0,0,0,0,1,2,3]; last3 shear columns remain (4,0,0),(2,0,0),(2,0,0) (s=[4,2,2]). The swap alone (pure shear+swap, row3=(0^9|L)) gives D149,R2=.019390791170,Rphi=.647015195134,RJ=−.020930932167.
* Then edit row3 entry [3,6]=5 (0-index): original pure row3=(0,...,0|1,2,3) becomes **5 e_6 + L**, where e_6 is in first9 (7th coordinate), not last3. **Not a 9+3 shear extension**: r3 has a first9 component; projection first9 rank becomes4 (=k), so there is no vector supported purely on last3; K12 is a graph over first9 span(K9',e6) into last3.
* D171 direct: rank4, hitting2400 bad0, D=**171**,Z=3.241831803464918, histogram `{0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12}`, E[a]=4.128111492897,RJ=−.059821711058,Rfull=−.200704186987,R2=**.0132830642853**,Rphi=**.638258822395**, target=2.430890490582,Cfull=.107508399069. Matches lead/w2/w5.
* EC D171=[.610108659,.736183350,.556482509,.877068779,.858232831,.821753513,.653111651,1,1,1,.924794925,1]; levels8–10,12 deterministic, level11 nondegenerate .924795. Elog total=2.444173555; Ephi total=3.069149313. D171 has only first7 plus level11 entropy-carrying.

## 2. Why the edit lowers R2 (vs pure-shear swapped D149)

| quantity | pure shear+swap (before edit) | D171 (edit 5e6) | double negative (add5e7) |
|---|---:|---:|---:|
| D |149|171|149|
| Z |3.2418318035|3.2418318035|3.2418318035|
| E[a] |3.8430928055|4.1281114929|3.9315168997|
| target |2.2630536436|2.4308904906|2.3151232861|
| Cfull |.1110230223|.1075083991|.1087244940|
| Elog total |2.2824445848|2.4441735549|2.3028083839|
| **R2** |.0193907912|**.0132830643**|**−.0123149023**|
| Rphi |.6470151951|.6382588224|.6582381081|
| RJ |−.0209309322|−.0598217111|−.0532075570|
| Rfull |−.0650359523|−.2007041870|−.0961851118|

* Single edit 5e6 increases D149→171 and weight histogram shifts toward higher weights (levels9–11); E[a] +.28502, target +.16784, Elog +.16173; target rises a little more, net R2 −.006108, Rphi also falls slightly .647015→.638259. So D171 is better than pure shear in both R2 and Rphi (though still far above known Rphi min .573899).
* Double edit adding 5e7 drops D back to149, E[a] falls .19659, target falls .11577, Elog falls .14137; target falls less than Elog, so R2 crosses below zero by −.012315; Rphi rises .019979→.658238. This is the mechanism: weight/histogram change trades lower target against even lower collision entropy.

## 3. Block ranks / mutual information

* D171 / negative double: rank K=4; rank first9 projection=**4** (rows0–3 independent; e6 + K9' spans4), rank last3=2 (shear e9 direction +L), so
  \[
  I(9;3)=(\operatorname{rank}K_A+\operatorname{rank}K_B-4)\ln7=(4+2-4)\ln7=\mathbf{2\ln7}.
  \]
* Pure-shear swapped witness before edit: rank first9=3, last3=2 ⇒ MI=ln7. Edit lifts the kernel line into first9, raising MI to2ln7 (maximal entanglement of blocks with last3 rank2).
* D171 weight histogram (above) vs pure D149 `{0:1,3:4,4:2,5:6,6:10,7:12,8:30,9:38,10:30,11:14,12:2}`; double-negative histogram `{0:1,3:2,4:6,5:6,6:6,7:20,8:26,9:34,10:32,11:14,12:2}`. Z same at u1 but distributions differ.

## 4. Local sensitivity (all hitting-validity checked)

Scan family row3=a e_j+L, rows0–2 fixed swapped K9', a∈F7*, j=0..8 (54 candidates):
* D171 (a=5,j=6) is the **only hitting-valid** single-entry lift (hitting_bad0). Other raw low-R2 candidates fail hitting: a=5,j=4 has raw R2=−.000734,D179 but **hitting_bad=12 (invalid)**; a=5,j=2 raw .011331 hitting_bad2; a=5,j=3 raw .011487 hitting_bad8; a=2,j=8 raw .014626 hitting_bad2. So among valid single lifts D171 is unique and local minimum over this family.
* Add second entry b e_k to D171 (a=5,j=6): 48 candidates (k≠6,b=1..6). **Only b=5,k=7 is hitting-valid** (bad0), and it gives the negative R2 counterexample D149 above. All other raw low-R2 doubles fail hitting: b=2,k=4 R2.005190 hitting_bad10; b=2,k=8 .007648 bad2; b=5,k=4 .008823 bad12. Thus the hitting constraint is extremely sharp; valid double edit is unique in this scan.
* Rphi minima among raw scans may be invalid too; valid D171 Rphi .63826, valid double .65824. Rphi still >0; known n12 Rphi best .573899 elsewhere.

## 5. Relation to n9 b / n18 2b / candidate moves

* Negative R2 −.012315 is below n9 b=.006291, below n18 2b=.0125815, below n12 2a and D171. It is a new record at n12 and the first negative R2 seen among hitting crystals (earlier R2 positivity only finite tested).
* Rphi=.658238 remains positive; R2≤Rphi is still consistent (negative R2 no contradiction). RJ/Rfull already negative; R2 now negative at n12.
* Candidate local moves for w1/w2/w4: take K_neg as new base; test **third entry** additions c e_l (l≠6,7) with hitting filter; vary (a,b,k,j); move entries among first9; change other row3 L line to other8 hitting lines; scale values; coordinate swaps/orders for Rphi and further R2; other K9 bases/shear families; block-triangular/general n12; n18/n21 tensor/shear follow-up (can 2×K_neg product give R2=2×negative=−.02463 if product valid? product of hitting crystals is P18; R2 additive →negative R2 at n18! Wait tensor product K_neg⊗K_neg has R2=2R2_neg=−.0246298; Rphi=2*.658238 positive; this would give negative R2 at n18 and any powers! This is a candidate immediate w1/w2/w4 verification; no all-n Theta claim).
* **Careful:** negative R2 at n12 refutes R2 positivity; does not refute Rphi positivity; Rphi at product grows positive 2*.658>0. No finite-only Θ claim.

## 6. Files

* `scripts/01_d171_structure.py` → `outputs/01_d171_structure.json` — D171/D149 pure baseline metrics/EC/hist, all54 single-entry and48 double-entry raw scans, block ranks/MI.
* `scripts/02_counterexample_validate.py` → `outputs/02_counterexample.json` — direct independent validation of D171 and negative double witness (rank/hitting/D/hist/p36.stats); only valid double candidate flagged.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Reproduced:** D171 all values/EC/hist; swapped-pure D149 baseline; ranks/MI edit raises first9 rank3→4, MI ln7→2ln7. **New:** row3=5e_6+5e_7+L is rank4,hitting2400 bad0,D149,Z3.2418318035,R2=**−.0123149023<0**,Rphi=.658238>0,RJ−.0532076,Rfull−.0961851; verified direct enumeration + p36.stats; R2 positivity refuted at n12. Local scans: D171 unique valid single entry; negative double unique valid addition. Rphi remains positive; no Rphi≤0; no all-n Theta claim. **Open:** further entries/orders/K/L/general n12; tensor powers n18 etc; Rphi positivity. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
