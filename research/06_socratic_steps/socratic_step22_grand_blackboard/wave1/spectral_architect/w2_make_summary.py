import json, math
D=json.load(open("results/w2_passband_typeLP.json"))
TH=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
out={"passband":[]}
for r in D:
    d=r["d"]; thr=r["threshold"]
    minpp=r.get("minPpass_optface",0)/7**d; maxpp=r.get("maxPpass_optface",0)/7**d
    out["passband"].append(dict(d=d,T=r["T"],threshold=thr,minPpass=minpp,maxPpass=maxpp,
        minratio=minpp/thr,maxratio=maxpp/thr,
        optvertex_Ppass=r.get("Ppass_at_optvertex"),
        feasible_minPpass=r.get("minPpass_feasible",0)/7**d if "minPpass_feasible" in r else None))
for r in out["passband"]:
    print(r["d"],r["T"],"thr %.6e"%r["threshold"],"minPpass %.6e"%r["minPpass"],"minratio %.9f"%r["minratio"],"maxratio %.9f"%r["maxratio"],"optvertex %.6e"%r["optvertex_Ppass"])
out["profile"]={"claimed":21.97583682974007,"better_y":"0.5(e5+e9)","lambda":0.75,"Deff":10.6666666667,"bound":18.048229112670718,
                "weights2":[0,0,0,0,0,0.5,0,0,0,0.5],"random_search_best":19.727392816846066}
out["C5_fusion"]={"typeLP_minPpass_ratio":{"d1":1.0,"d2":1.0,"d3":1.0},
   "exhaustive_minPpass":{"d1":0.476393202250021,"d1_ratio":1.0652475842498528,"d2":0.2,"d2_ratio":1.0},
   "threshold":{"d1":0.4472135954999579,"d2":0.19999999999999998,"d3":0.08944271909999157},
   "n_independent_sets":{"d1":11,"d2":1411}}
out["typemix_endpoint"]={"max_abs_theta0_minus_lambda":0.3465735902740141,"mean":0.16271818306636668}
json.dump(out,open("results/w2_summary.json","w"),indent=1)
print("saved")
