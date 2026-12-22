import math,json
base="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase34/pod_e_entropy/members/"
with open(base+"c7-e-w1/outputs/trie18.json") as f:t=json.load(f)
rows={r["name"]:r for r in t["rows"]}
for nm in ["n9best n9","K* n6","K6 n6","n9rphibest n9","K*+K* n12"]:
 print(nm,rows.get(nm,{}).get("R2"),rows.get(nm,{}).get("R_phi"),rows.get(nm,{}).get("R_J"),rows.get(nm,{}).get("R_full"),rows.get(nm,{}).get("D_size"))
b=rows["n9best n9"]
print("n9best+n9best additive expected R2",2*b["R2"],"Rphi",2*b["R_phi"],"RJ",2*b["R_J"],"Rfull",2*b["R_full"],"D",b["D_size"]**2,"H-L",2*b["HminusL"])
k6s=rows["K* n6"]
print("K*^3 additive R2",3*k6s["R2"],"Rphi",3*k6s["R_phi"],"RJ",3*k6s["R_J"],"Rfull",3*k6s["R_full"],"D",k6s["D_size"]**3)
with open(base+"c7-e-w1/outputs/trie18.json") as f:pass
for nm in ["n9best+n9best n18","K*^3 n18","n9rphi+n9rphi n18","K6+K*+K* n18","K6^3 n18"]:
 r=rows[nm]; print("w1",nm,"D",r["D_size"],"R2",r["R2"],"Rphi",r["R_phi"],"RJ",r["R_J"],"Rfull",r["R_full"],"HL",r["HminusL"])
print("H-L expected 12ln7-18lntheta",12*math.log(7)-18*math.log(7/(1+2/(2*math.cos(math.pi/7)))))
# direct mixture w4 min Rphi from phase28 verified component values
p28K6line_R2=.2715046841148202; p28K6line_Rphi=.4813107135129363
p28Ksline_R2=.11199831906360325; p28Ksline_Rphi=.4806852414264179
print("direct mixture n9(K6+line)+n9(K*+line): additive R2",p28K6line_R2+p28Ksline_R2,"Rphi",p28K6line_Rphi+p28Ksline_Rphi,"vs w4 log .9619959532215581")
