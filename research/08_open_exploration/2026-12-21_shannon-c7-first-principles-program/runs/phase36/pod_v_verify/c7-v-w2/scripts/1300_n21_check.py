import math,json
base="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_e_entropy/members/"
# known verified component values
n9b=(.006290758767103277,.5164315747890067,-.02082257009973376,.003175784868794107,39)
n9r=(.26145148765148196,.429682791149131,.20262957313767171,-.047144442520557606,41)
kstar=(.03074710797495106,.328194578472768,-.020398119959693872,.04817111107854677,11)
k6=(.19025347302616802,.3288200505592871,.10564876689941305,-.06534700081814604,13)
n12best=(.043910864451,.654844100390,.005354764,.096342222,121)
line=(.08125121108865263,.152490662954,.08125121108865219,.08125121108865263,3)
def add(parts):
 return tuple(sum(p[i] for p in parts) for i in range(4))+(math.prod(p[4] for p in parts),)
for name,parts in [("n9best^2+L3",[n9b,n9b,line]),("n12best+n9best",[n12best,n9b]),("n9rphi^2+L3",[n9r,line,n9r]),("K*^3+L3",[kstar,kstar,kstar,line]),("K6^3+L3",[k6,k6,k6,line])]:
 print(name,add(parts))
print("H-L14ln7-21lnθ",14*math.log(7)-21*math.log(theta:=7/(1+2/(2*math.cos(math.pi/7)))))
with open(base+"c7-e-w2/outputs/01_n21_hitting_scan.json") as f:d=json.load(f)
print("w2 nplanes",d["summary"]["n_planes"],"minR2",{k:d["summary"]["min_R2"].get(k) for k in ["tag","R2","R_phi","R_J","R_full","Hcube_size"]},"minRphi",{k:d["summary"]["min_R_phi"].get(k) for k in ["tag","R2","R_phi","R_J","R_full","Hcube_size"]})
