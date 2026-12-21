#!/usr/bin/env python3
"""Phase-3 independent audit of the Q_H -> C7 quotient reduction algebra and
logical directions; includes exact finite checks."""
import itertools, json, math
P=7
B=(1,2,3)
def pi(x): return ((x[1]-2*x[0])%P,(x[2]-3*x[0])%P)
H={(t,(2*t)%P,(3*t)%P) for t in range(P)}
B3=[x for x in itertools.product((-1,0,1),repeat=3) if x!=(0,0,0)]
S=set(pi(x) for x in B3)
S0=S|{(0,0)}
# 1. quotient map properties
ker=[x for x in itertools.product(range(P),repeat=3) if pi(x)==(0,0)]
cosets={}
for x in itertools.product(range(P),repeat=3): cosets.setdefault(pi(x),[]).append(x)
out={
 "kernel_size":len(ker), "kernel_is_H":set(ker)==H,
 "surjective_49_images":len(cosets), "all_fibers_size7":all(len(v)==7 for v in cosets.values()),
 "S_size":len(S),"S_equals_pi_B3":S==set(pi(x) for x in B3),
 "zero_notin_S":(0,0) not in S,
 "B3_maps_into_S0":all(pi(x) in S0 for x in B3),
}
# 2. B2 subset S_H, so identity C7^2 -> Q is homomorphism (C7^2 connection B2)
B2={x for x in itertools.product((-1,0,1),repeat=2) if x!=(0,0)}
B2m={tuple(v%P for v in x) for x in B2}
out["B2_subset_S_H"]=B2m<=S
# 3. branch: is Q isomorphic to a quotient Cayley? direct verify lift from 20-set already done.
# 4. rate algebra exact
th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); thQ=th**3/7
out["theta_Q_equals_theta3_over7"]=abs(thQ-th**3/7)
out["lift_rate_Q2"]=(7*math.sqrt(20))**(1/3); out["980_root"]=980**(1/6)
out["lift_rate_Q3"]=(7*80**(1/3))**(1/3); out["27440_root"]=27440**(1/9)
out["conditional_identity_check"]=(7*thQ)**(1/3)-th
out["logical_notes"]={
  "valid_conditional":"Theta(Q)=theta(Q) => (7 Theta(Q))^{1/3}=theta => Theta(C7)>=theta and Theta(C7)<=theta => Theta(C7)=theta",
  "valid_contrapositive":"Theta(C7)<theta => Theta(Q)<=Theta(C7)^3/7<theta^3/7=theta(Q)",
  "invalid_converse":"Theta(C7)=theta does NOT imply Theta(Q)=theta(Q); only Theta(Q)<=theta(Q) follows",
  "invalid_strict_converse":"Theta(Q)<theta(Q) does NOT imply Theta(C7)<theta (a bound on one quotient does not bound all C7 codes)",
}
print(json.dumps(out,indent=2))
