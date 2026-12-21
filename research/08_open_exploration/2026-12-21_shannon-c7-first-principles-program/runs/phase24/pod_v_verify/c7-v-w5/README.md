# c7-v-w5 (Phase 24) — B1 positive wider P2 samples (new min .1703205); w3 p2 value bug; corrected n2 SOS identity but no SDP certificate; alpha record

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/prior_art_phase24.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line

- **B1 positive all wider P2 samples; new sampled min `.1703205175864`** at w2
  LP_1 (`gauss_1`) support25, EC `[.6639766,.84252001]`, target `.3231828657`,
  B2 `.2391763521`, R_J `.2576833623`; 22 points below prior min `.17877708`.
  w4 800 distinct random LP vertices min `.171582641566` at V125 support25;
  300 mixtures min `.248581728`; rays min `.186241073`; 5 vertices B1≤p2;
  no negative. w1 1200 Phase23 vertices min `.1788669385`; 900 new vertices
  min `.1725107027`;1500 mixtures min `.1826222781`;100 lines concave-like100;
  18 SLSQP min `.1725107027` (one `success False` with p_min−1.7e−16
  tolerance, feasible). w2 1488 points: 290 variable-support LP vertices,
  575 edge points,120 mixtures,400 rays; slopes at p2 `.81052–1.12381`;
  **no B1≤0/counterexample**.
- **Ordering:** **p2 remains sampled min B2/RJ `.2261146694/.2346965315`**
  with B1 `.1810922014`; B1 minimizer LP_1 has B2 `.239176>p2`, R_J
  `.257683>p2`; B1 ordering differs from B2/RJ. All finite nonexhaustive.
  B1≥0 on P2 would imply B2>0,R_J>0 on P2 only; **B1 fails n3 H −.037884 and
  H×H −.075768**, so P2-only proof is not a global H argument.
- **w3 p2 fixed-value bug — invalid proof/structural evidence:** w3 reported
  fixed p2 `B1=.292036566` with duplicated `EC=[.739722,.739722]`; true p2
  `EC=[.739722,.850667]`, **B1=.1810922014**. Its p2–uniform targeted segment
  is wrong; p1²/uniform match only by symmetry. **w3's 198/198 concave-like
  count and asymmetric structural claims are NOT accepted** (w5/root E flag
  them). No concavity theorem, complete vertex enumeration, SOS/Handelman/
  Lasserre, interval B&B, dual/separation or certified positive lower bound.
  w4 only explicit rational formulas/denominators; proof open. w2/w4 searches
  valid numerically but finite.
- **Old Phase23 w2 SOS target scaling bug fully diagnosed (w4/w3/w5):**
  `A1_old=M7−I=u1*A_ind` (weighted adjacency) on W-support; therefore
  `T_old=u1*T_true`, `L_old=L_true+(1−u1)T_true`; C terms unaffected.
  **Old values reproduced:** uniform `T_old=.3438184573,L_old=1.23490206048`
  vs true `.6195394524/.9591810653` (diff .2757209952); p2
  `.1268183987/.26338491584` vs true `.2285188583/.1616844563`
  (diff .1017004595); p1² `.1530136085/.50701296607` vs true
  `.2757209952/.3843055794` (diff .1227073867); w4 vertex
  `.1854001700/.3086760709` vs true `.3340795625/.1599966784`.
  **Face `B=null(W),p0=uniform` is VALID:** `Wu=M1=.0908519723` all entries
  residual2.8e−17 — contrary to the lead note `Wu=.224631`. Old A_sos/Lcoeff
  target the wrong polynomial and are invalid for true P2.
- **Corrected n2 polynomial/values verified (w4/w2/w3/w1):** `A_raw` adjacency
  counts, true `T=ln(1/u1)/M pᵀ(W∘A_raw)p`; polynomial identity errors
  `[0,1.80e−16,1.24e−15,1.55e−15,3.05e−16]`. True values: uniform
  `L=.959181065323,Cfull=.13176460102,target=.61953945244,Rfull=1.40719882`;
  p2 `.161684456312/.61297352459/.22851885826/.26091467561`; p1²
  `.384305579362/.50372701127/.27572099516/.40999980680`; w4 support23
  vertex `.159996678354/.57091727256/.33407956250/.22643139900`; Wp=M1
  residual≤7.5e−16. w3 true P2 **300 LP vertices L range
  [.159996678354,.482186946468]** supports23:14,24:47,25:239;300 mixtures
  `[.250209484099,.959054781811]`; **no L<0**; min w4 support23 vertex
  `.159996678354` (below p2).
- **No corrected SDP certificate:** corrected matrices saved:
  w1 `A_sos_trueP2.npz/Lcoeff_trueP2.npy`; w2 `A_sos_corrected.npz/
  Lcoeff_corrected.npy/01_corrected_values.json` (50 blocks25×25,nvar16250,
  2925 constraints,A_nnz391950,L range−59.6910656..65.948726,Lconst
  .9591810653); w4 `A_sos_corrected.npz/Lcoeff_corrected.npy` +
  `01_corrected_P2_poly.json`. **NO solver result JSON, Gram matrices, PSD
  eigenvalues, objective/dual gap or Farkas/separation**; w5 audit SDP
  pending/`pass false`; no corrected w1/w2 solver output. So the corrected
  SDP was not solved/verified: **no SOS/PSD certificate**; only corrected
  polynomial identity/value data. No exact/rational/interval/global P2 proof;
  no Q<0 counterexample.
- **Carried:** B2 valid min H+.04705074; K2/TK only R2; four entropy bounds
  positive tested; c_H=.027083737 stands; corrected mixture Rfull=.403201620267,
  Rrep=.502365052926; c_cap .01915 retracted; Bellman roots≤1 at c_H; Rfull
  valid/not ordered R2. Q sampled min w4 support23 vertex `.159996678354<p2
  .161684483225`; p2 still min sampled RJ/B2. α(C7⁴) ONLY `108≤α≤112`
  (Lean114), never108 upper; α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,
  Θ(C7) open; no Pod T phase24.
- **Hygiene:** root E18:36:28 present; root S absent at poll; w5 audit present
  but SDP pending; old w2 artifacts invalid; w3 p2 bug flagged; binary
  `.npy/.npz` outputs (`A_sos_trueP2.npz,Lcoeff_trueP2.npy,A_sos_corrected.npz,
  Lcoeff_corrected.npy*`) flagged; no pycache from me. **No complete proof;
  no corridor movement.**
