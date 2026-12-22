# LEDGER (Phase 54) - Pod E, task-230

**Timeline:** tree-6be26c8968d658d3. **Lead:** c7-pod-e. **Roster:** unchanged6. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-54 results | Status |
| :--- | :--- | :--- | :--- |
| C1 | candidate α−.8025,β2.4934 | w1 grid300029 incl breakpoints/near endpoints: no negative margin,min0 atC=1,max1.370303 at1/7; breakpoint margins1/2 .002697793,1/3 .317982,1/4 .628746,1/5 .906292,1/6 1.151813,1/7 1.370303. w4 200001 similar, interior tight~.0021–.0027 near.5/.6. Dense numeric only, NO interval/analytic rigorous proof. | numerically feasible; not rigorous |
| C2 | corrected crystal evaluation | Elog=ΣE[−lnC_i]=R2+target (NOT −lnE[C]); n9C1 Elog1.969911415927,sum(1−EC)1.483572543364 ⇒ G=.409825940066<Rphi .429682791149 margin .019856851083, above R2 .261451. Lead .409867 rounded. All15 crystals w1: G>0 and G<Rphi; minG .151265960 n3, min margin .00122470262 n3; n21new G .941869084,n18 .819651880,n15 .683309104,n12 .532043144,n6Rphi .293383056,D171 .456026973,D149 .528418049. w2 14 similar. | candidate below Rphi; no improvement |
| L1 | LP optimization | two-basis maxsumG α−.933705029759,β2.665418150655,sumG7.513895875942; maxminG α−.961840160394,β2.701770095038,t.152490725766 exceeds n3 Rphi6.28e−8 grid artifact not cert; w2 feasible-adjusted α−.960271535533,β2.699742020413,minG.152488241066,n9G.405153347138,minmargin2.42e−6; w4 aggregate α−1.0524925,β2.8177922 violation−4.54e−8 atC=.606143 unsafe. deg2 maxminG unbounded; deg3 coeffs[-.8215116521,2.5822159011,-.1574517486,.0209386723],t.152490663104≈n3Rphi but lowers G other crystals. | candidate not optimal but close; no safe improvement |
| O1 | logical obstruction | any pointwise g≤φ gives G=ΣEg−target≤ΣEφ−target=Rphi identically; cannot yield valid lower bound >Rphi (only approximate φ/equality at support states). No valid bound >Rphi found. | G>Rphi impossible for pointwise lower bound |
| A1 | audit | w1/w4 docs present; w3 outputs/scripts JSON invalid/no docs; w5 docs present PASS4/4. | partial |
| M1 | Missing | rigorous interval/analytic pointwise proof; w3 valid docs/results; w5 audit; stronger route; no Rphi≤0; no all-n proof; no unconditional Theta. | open |

## Verdict

Candidate α−.8025,β2.4934 passes dense-grid g≤φ (no violation) but no rigorous proof; corrected Elog=R2+target gives n9C1 G .40982594<Rphi .42968279; all15 crystals G>0 but all G<Rphi. Any pointwise g≤φ gives G≤Rphi, so no valid lower bound can yield >Rphi. LPoptimα nearby/unsafe/grid-artifact; richer bases no improvement. w1/w4 docs,w2 docs present,w3 docs present,w5 docs present PASS4/4. Corridor unchanged; EOH out of scope.
