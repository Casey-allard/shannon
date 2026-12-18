# Topologist addendum — FINAL β homology of Ind(C7²) (probe5 completed)

The Sunday-night probe5_betti.py run finished (mod-2 boundary ranks, k=1..9). With
c = [49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980]
and ranks r_k = [0, 48, 932, 9456, 54097, 175811, 310857, 265874, 80115, 980] (r_k=rank ∂_k from k-simplices to (k−1)-simplices):

β0=1; β1=β2=β3=β4=β5=0; **β6=125; β7=392**; β8=β9=0 (over F2).

Check: Σ(−1)^k β_k = 1 + 125 − 392 = −266 = χ(Ind(C7²)) (Lefschetz L(1)=−266), exact. Total dim 518.

So the earlier "H₃ dim 267" statement is superseded: the homology is concentrated in degrees 6 and 7 (the Euler-forced 267 is split as 125+392, not in degree 3). Also C5²: r ranks? (its β3=141 from the pipeline).
