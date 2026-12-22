import json,os,time
base="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase37/pod_e_entropy/"
with open(base+"members/c7-e-w2/outputs/01_mix_search.json") as f:w=json.load(f)
print("w2 crystals",len(w["crystals"]),"pairs",list(w["pair_scans"].keys()),"summary",{k:w["summary"][k] for k in ["any_pair_R2_le_0","any_pair_Rphi_le_0","any_below_n9_R2","any_below_n9_Rphi"]})
for name,ps in w["pair_scans"].items():
 print(" w2",name,"cosets",ps["cosets"],"cweight",ps["cweight"],"minR2",ps["best_grid_R2"]["t"],ps["best_grid_R2"]["R2"],"minRphi",ps["best_grid_Rphi"]["t"],ps["best_grid_Rphi"]["R_phi"],"t.5",[g for g in ps["grid"] if abs(g["t"]-.5)<1e-9][0]["R2"],[g for g in ps["grid"] if abs(g["t"]-.5)<1e-9][0]["R_phi"])
p=base+"members/c7-e-w1/outputs/mixture_n9.json"
if os.path.exists(p):
 with open(p) as f:d=json.load(f)
 print("w1 keys",list(d.keys())); print(str(d)[:1800])
else: print("w1 output absent")
for rel in ["PHASE37_RESULTS.md","ROSTER.json","POD_REPORT.md","members/c7-e-w1/README.md","members/c7-e-w1/outputs/mixture_n9.json"]:
 p=base+rel
 if os.path.exists(p): print(rel,time.strftime('%H:%M:%S',time.localtime(os.path.getmtime(p))))
