# PHASE102_VERIFICATION — Pod V FINAL CORRECTED: fixed dfs0 BnB closes rank1 FULL-GAIN/actual-gain for n24new and n30new (both outer A); Phase101 n21 global-P1 BnB claim RETRACTED; recurrence-only NOT Theta

**Campaign:**2026-12-21_shannon-c7-first-principles-program · Phase102 · Goal round100 · Pod V lead c7-pod-v. Writes runs/phase102/pod_v_verify only. Corrected after late w4 final and lead independent audit.

## 0. HEADLINE

- **PROVEN: rank1 full-gain/actual-gain no-improvement for B=n24new AND B=n30new, outer A=n21 and A=n12.** Lead independently validated both exported BnB inputs,compiled identical-hash fixed source `dfs(0)`,and independently reran both. Complete trees;all leaves bad mass0;minimum leaf costs exceed Effstar for all four (B,A).
- **Independently proven for n24new also by lead’s separate raw-D/RREF exhaustive certificate** (tight forced wt≤6 rows;independent of BnB).
- **RETRACTED:Phase101 n21 global P1≤.52604748427 proof is invalid** due original `dfs(1,...)` skipping t0;covered only t0=0. Global P1max n21 is OPEN. **n21 full-gain exhaustive enumeration still stands** (enumerated all3^13 including t0).
- **Global P1max≤p* for n21/n24/n30 is NOT proved by these gain-BnBs;it remains OPEN/search-only,no counterexample.** The delivered closure is actual-gain/full-gain rank1 closure.
- w3 Lee Fourier theorem remains rejected/withdrawn. Baseline γ21,p* unchanged;recurrence-only NOT−lnα/capacity/Θ.

## 1. Fixed bad-symbol BnB — independent lead audit and rerun

Phase101 w1 `bnb_bad.cpp` called `dfs(1,0,t)` while branches set t[k] and rowsAt[k] uses t[0..k-1];t0 was never branched and stayed0. Its `complete=true` covered only t0=0 subspace. Lead’s earlier rerun used identical source and therefore repeated the same error;that global n21 bound is **retracted**. Input validation of bib_n21 was correct but cannot fix skipped branches.

Phase102 w4 `scripts/bnb_badsymbol.cpp` sha256`f1e5894a157927433b644561bf3de1cdf04e80041eb7dbb853dc89682be8aea1` fixes `dfs(0,0,t)` and adds only residues±2/±3(integer v∈2..5) to bad mass. Lead verified source diff and compiled identical-hash copy;binary removed after run.

**Input validation:**lead `scripts/audit_pods_bnb_inputs_n24_n30.py` verified both exported Phase101 PodE w1 inputs against raw D24new/D30new. Result sha256`41c313becd8e5bc6b2549458b5f360e3901e1119242e5b3ecde3d33a1eab9be2`.

|B|pairs|d|basis invertible/all λ distinct|λ set=zBinv, z=λB|±Y+zero=all raw D|wt hist|q formula|
|---|---:|---:|---|---|---|---|---|
|n24new|11,377|14|yes|yes|yes(22,755 rows)|matches raw/2|diff0|
|n30new|177,771|19|yes|yes|yes(355,543 rows)|matches raw/2|diff0|

**Independent rerun outputs:**n24 [independent_bnb_badsymbol_n24_fixed.out](lead/outputs/independent_bnb_badsymbol_n24_fixed.out) sha256`2f53fec615921f2dd0be2e6191eb2e73f020e62902bc29a45b7a7ccc54793c3e`;n30 [independent_bnb_badsymbol_n30_fixed.out](lead/outputs/independent_bnb_badsymbol_n30_fixed.out) sha256`b115012b71207300b021762827da111d321e69391e41b32e42f24459f48ae681`. Both exit0 stderr empty.

|B|theta loose|nodes|pruned|leaves|bad leaves|complete/stopped|minPrunedAcc|elapsed|
|---|---:|---:|---:|---:|---:|---|---:|---:|
|n24new|.003573815102277495|1,226|1,024|21|21|true/false|.0037346879910367856|0.011s|
|n30new|.003573815102277495|6,384|5,435|29|29|true/false|.0035835190745092307|0.430s|

Counts/pruned/minAcc match w4 within long-double last digits. Every printed leaf has **bad=0 exactly and P2=P3=0**. Max leaf P1≈`.496853494590847`(n24),`.510190441133887`(n30). Any pruned node has accumulated bad≥theta and descendants≥same.

**Why pruning is conservative for gain:**pair mass1−1/Z splits as p0nonzero+p++pbad. Thus p+≤1−1/Z−pbad and G21≤δ(1−1/Z−pbad)−μ2pbad. To beat δp* requires pbad<δ(1−1/Z−p*)/(δ+μ2):exact thresholds≈`.002834947511`(n24),`.003151557565`(n30). Loose theta `.003573815102277495` is larger than both,so every possibly beating functional lies in enumerated leaves. All leaves have bad0;their full costs are above targets.

|B / outer A|minimum leaf full cost|Effstar target|margin|
|---|---:|---:|---:|
|n24 / n21|.9466020152669239|.9465846349920455|+1.7380275e−5|
|n24 / n12|.55732350871953|.5572198145215739|+1.036942e−4|
|n30 / n21|.9465940752990505|.9465846349920455|+9.440307e−6|
|n30 / n12|.55727613728238|.5572198145215739|+5.632276e−5|

**Conclusion:for every rank1 linear ℓ on W24* and W30*,both outer A=n21,n12,G_A(ℓ)<δ_Ap*. No rank1 F2 gain improvement,candidate,or new record.** Global P1≤p* over pruned branches is not established by this gain BnB;best-found P1 remains below p*,no counterexample.

## 2. Independent n24 raw-D exhaustive certificate (corroborates fixed BnB)

Lead `scripts/audit_n24_rank1_gain_cert.py` used raw D24new and its own RREF basis (weights [3,4,4,4,4,5,5,5,6,6,6,6,7,7]). All49 rows wt≤6 must map into{0,±1}:3¹² assignments→5299 survivors;all7² wt7 extensions→567 with≤1 bad wt7 pair;29 qualify loose Pbad. Min full cost`.946602015266923`>target`.946584634992052` by1.7380275e−5. Result sha256`60523893f5494e5c3a155cb10e1df358940160151697486a14239f6b431675ba`. PodS w1 and PodV w5 ran conservative over-inclusive variants with same conclusion.

## 3. n30 factor audit (not used for proof)

PodS w2 naive n21×n9 factor evaluator failed direct-vs-nested verification by≈.005794–.030166 and was discarded. w4 verified shift v=[0,0,3,0,0,0,0,6,0,…],wt2,K21v=t*,Xt=X−y5v∈span(W21),wt30=wt(y)+wt(X),class fractions .613869/.193066/.193066. These are structural sanity checks only;final closure uses fixed complete BnB directly on authoritative D30.

## 4. Retraction of Phase101 n21 BnB claim

**PHASE102 ERRATUM/ACCEPTED RETRACTION — Phase101 n21 global-Pmax BnB proof invalid due off-by-one dfs start.** Phase101 PodE w1 `bnb_bad.cpp` calls `dfs(1,0,t)` while branches assign `t[k]` and rowsAt[k] uses t[0..k-1];therefore t0 stayed0 and result complete=true covered only t0=0 subspace,NOT allF7^13. w4 found this;lead confirmed by reading source. Lead Phase101 earlier rerun used identical-hash source and hence repeated same flaw;its claim and PodE w1 claim are withdrawn. Phase101 n21 global P1≤.52604748427 proof RETRACTED;status OPEN/search only (no counterexample). **Unaffected:**(1)Phase101 independent n21 full-gain exhaustive certificate `audit_w1_n21_rank1_cert.py` enumerated all3^13 including t0 and is valid;it proves G21/δ<p* for every rank1ℓ. (2)Phase102 fixed dfs0 bad-symbol BnB independently audited/rerun proves actual-gain closure n24,n30 for both outer A. (3)w3 Fourier remains rejected. No claim global P1max n21,n24,n30 is proved by any audited BnB;the closure delivered is actual-gain/full-gain only. Baselineγ21,p* unchanged;recurrence-only NOT−lnα/capacity/Θ.

**Phase101 n21 full-gain exhaustive certificate remains valid**,does not rely on the flawed BnB;its enumeration included to and all3^13 assignments. Phase101 docs/ledger have been corrected to mark the BnB claim OVERCLAIM/RETRACTED and n21 global P1max OPEN.

## 5. Ledger and worker finals

**Live ledger:18 counted entries,0 solution claims.** Classes `{'VALID_FRAGMENT': 14, 'OPEN': 2, 'OVERCLAIM': 1, 'PRIOR_ART': 1}`. Lead5+w1 raw0 narrative/receipts+w2 final3+w3 actual0(no submission)+w4 final6+w5 final4 =18 counted.

- **c7-v-w1**:raw_count=0,live=0,submission_sha256=82cd08bbdff3afa9674f363230086dc09f3b759dba39179014883660444e5c8b,README_sha256=c49ccd01082e17cf966c19a8525254e9e54c9886a898996cf62514a1fa191da5. FINAL raw0 submission sha25682cd08bbdff3afa9674f363230086dc09f3b759dba39179014883660444e5c8b;READMEc49ccd01082e17cf966c19a8525254e9e54c9886a898996cf62514a1fa191da5. Reports n24 full-gain proof;n30 open at time;warns partial n30 misnormalized;no candidate.
- **c7-v-w2**:raw_count=3,live=3,submission_sha256=617dfc175dbe21c2ebcf84180bff8d402be833c8fdbae31bd3245e0d67749a68,README_sha256=6c8accdc672df496befe127a443ea60d381911386925f5987ed44c44c4ba2798. FINAL actual3 submission sha256617dfc175dbe21c2ebcf84180bff8d402be833c8fdbae31bd3245e0d67749a68;README6c8accdc672df496befe127a443ea60d381911386925f5987ed44c44c4ba2798. Exact Dec180 candidates no beat;n30 factor invalid;own BnB incomplete at time.
- **c7-v-w3**:raw_count=0,live=0,submission_sha256=None,README_sha256=None. No Phase102 submission persisted our poll;count0.
- **c7-v-w4**:raw_count=6,live=6,submission_sha256=3570c1c8c76ec1a997d179582e04767767c3bb408a66a9425d9ba12317268cbf,README_sha256=32b9de1f5f0c512f3ff16769a79bfb98ae25291bf2d3286df1c1d4a83f943761. FINAL actual6 entries S102-01..05+ALL102-01. submission sha2563570c1c8c76ec1a997d179582e04767767c3bb408a66a9425d9ba12317268cbf;README32b9de1f5f0c512f3ff16769a79bfb98ae25291bf2d3286df1c1d4a83f943761. Found Phase101 n21 BnB dfs(1) off-by-one;fixed dfs(0) bad-symbol BnB complete n24(nodes1226,pruned1024,leaves21),n30(nodes6384,pruned5435,leaves29),all leaves bad0,mincost margins positive both outerA;independently audited/rerun by lead. n30 factor shift analysis;no candidate. Global P1 n24/n30 open.
- **c7-v-w5**:raw_count=4,live=4,submission_sha256=95870fcc8e484702ada21dd44622d3a39b245a4b19651339c8c0b73f7f616a2e,README_sha256=4b134b4591b8186dfc241fa3dbfb7eb6bda7f08b530eaf5e81b07d0b6537df22. FINAL actual4 submission sha25695870fcc8e484702ada21dd44622d3a39b245a4b19651339c8c0b73f7f616a2e;README4b134b4591b8186dfc241fa3dbfb7eb6bda7f08b530eaf5e81b07d0b6537df22. Conservative n24 proof rerun;n30 open at time;weights/gain audited.

## 6. Open status

Only global P1max≤p* for n21/n24/n30 remains unproved by these gain BnBs;no counterexample. Rank1 full-gain no-improvement closed for all three B (n21 valid exhaustive;n24 two independent proofs;n30 fixed independent BnB). Baselineγ21,p* unchanged;finite recurrence-only NOT−lnα/capacity/Θ;no global proof/noTheta;Rφ positive sole live positive relaxation unproved;R₂ positivity dead finite;corridor unchanged `3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954`;α(C7⁴)=108 never upper authority108–112 Lean114;n2 OPEN.