# Phase 11 lead notes — CE/Gibbs at u1 face

Pod `c7-pod-s`, task-101, tree-6be26c8968d658d3. Targets: collision
||p||²≤7^{-2n/3}, H≥(2/3)nln7, weak H≥(17/16)L_n on P_n=ker R_n∩Δ at u1.

## Outcome
No proof/no counterexample; **Gibbs diagonal-atom CE bound insufficient**.

## Exact identities (verified w1,w4,w5)
m=θ^{-n}; t=p/m∈[0,1]; W^{⊗n}t=1; Σt=θ^n; K(x,y)=t_yW^{⊗n}_{xy}
row-stochastic stationary t; q marginals p. H−L=m(−Σt ln t); H(Y|X)=H−L+
nΛln(1/u1); CE=mΣ t h_bin(t)−nΛln(1/u1)≤H−L.

## CE uniform obstruction (lead; independently w1,w4,w5)
p=1/7^n∈P_n. t=(θ/7)^n; Λ=2u1/(1+2u1)=.5260475418; nΛln1/u1=
.3097697262n. CE:
n1 +.382019891; n2 −.086832451; n3 −.590250355; n4 −1.039214211;
n5 −1.435940525. Actual H−L=nln(7/θ)=.7466482615n. CE→−∞. So CE cannot
prove positivity; H−L≥CE holds but loose at uniform n≥2.
Also p_H n3 CE+.11745586<weak .2248616/strong .2940346 (actual gap .2940346);
n3 max-atom vertex CE −.0111313; random n3 CE −.061648..−.003139; coset
mixtures CE min −.55536; n2 random sometimes below weak target; n1 p1
+.24294, n2 p2+.26373.

## Other verified
- n2 exact: t_x≤1⇒p_x≤θ^{-2}=.09085197228222658 (attained; matches LP);
  filler k=11,r=.0006283048955 gives H≥2.4016489393520914>L2=2.398523775160116
  by .0031251642 (exact weaker H≥2lnθ for n2), but <17/16L2=2.5484315111
  (short .14678257). Task target arithmetic warning.
- n2 collision target ||p||²≤7^{-4/3}=.0746797084 (||t||²≤9.04761046);
  sampled max .06317315631, minH2.846534; no global cert.
- t-space w2: n3 80 vertices minH4.46765307 maxcoll .01371947; n4 one vertex
  H6.1359 coll .002577 support625; all pass.
- Uniform K=(θ/7)^n W^{⊗n} eigenvalues 1,.801938×2,.356896×2,0×2; spectral
  gap .1980622642; simple gap bound insufficient; actual H(Y|X) uniform n3
  3.1694 vs atom bound .3391.
- w5 audit pass with CE-positive discrepancy; H−L≥CE holds; coset mixtures
  n3 negative CE (min −.555359714) actual gap positive.

## Open
Prove collision/entropy/weak gap; need sharper bound on full conditional
entropy H(Y|X) via K support/weights/spectral gap/LSI or another inequality;
n2 global cert; n3 supports; s>u1; no Θ claim.
