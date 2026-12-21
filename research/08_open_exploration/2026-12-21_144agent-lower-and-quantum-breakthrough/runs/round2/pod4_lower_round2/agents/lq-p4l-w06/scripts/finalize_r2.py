#!/usr/bin/env python3
"""Build SUMMARY_R2.json + verify_polished.json (fresh common.verify_ensemble)
+ MANIFEST.json for R2 W06."""
import json, time
import numpy as np
import r2lib as L

def main():
    c7sq=L.c7sq
    with open(L.OUT/"gns_extract.json") as f: ge=json.load(f)
    with open(L.OUT/"polish_d4.json") as f: p4=json.load(f)
    with open(L.OUT/"polish_d56.json") as f: p56=json.load(f)
    pruns={r["d"]:r for r in p4["runs"]+p56["runs"]}
    summary={"agent":"lq-p4l-w06","pod":"pod4_lower","task":"R2-6 task-33",
             "description":"Reconstructed upper-W08 GNS extractions (d=4,5,6; rank r=d^2) and polished general PSD beta ensembles with rho-free projected gradient (PSD+equal-sum alternating projections). No candidate reaches residual <1e-12; honest near-candidates only.",
             "d":{}}
    fresh={}
    for d in (4,5,6):
        gd=ge["d"][str(d)]
        r=pruns[d]
        npz=L.ARRAYS/f"polished_d{d}.npz"
        z=np.load(npz)
        rho=z["rho"].astype(np.complex128); betas=z["betas"].astype(np.complex128)
        t=time.time(); ver=c7sq.verify_ensemble(rho,betas); vt=time.time()-t
        fresh[str(d)]=ver
        summary["d"][str(d)]={
            "r":d*d,
            "gns_before": {
                "cross_product_fro_max":gd["verify_ensemble"]["cross_product_fro_max"],
                "residual_metric":gd["verify_ensemble"]["residual_metric"],
                "sum_residual":gd["verify_ensemble"]["sum_residual"],
                "min_eig_betas":gd["verify_ensemble"]["min_eig_beta"],
                "min_eig_rho":gd["verify_ensemble"]["min_eig_rho"],
                "raw_orth_pair01_max_fro":gd["raw_orth_confusable_pair01_max_fro"],
                "orientation_confirmed":gd["orientation"]["orientation_confirmed"],
            },
            "polished": {
                "cross_product_fro_max":ver["cross_product_fro_max"],
                "residual_metric":ver["residual_metric"],
                "sum_residual":ver["sum_residual"],
                "min_eig_betas":ver["min_eig_beta"],
                "min_eig_rho":ver["min_eig_rho"],
                "hermiticity_beta_max":ver["hermiticity_beta_max"],
                "improvement_factor_cross":gd["verify_ensemble"]["cross_product_fro_max"]/ver["cross_product_fro_max"],
                "F_objective":r["best_F"],
                "steps":r["best_step"],
                "seconds_pgd":r["seconds_pgd"],
                "npz":str(npz.relative_to(L.AGENT)),
                "npz_sha256":L.sha_file(npz),
                "rho_hash":c7sq.hash_array(rho),
                "betas_hash":c7sq.hash_array(betas),
                "verify_fresh_seconds":round(vt,2),
            },
            "is_m11_exact_witness": bool(ver["feasible_numeric_1e-12"] and ver["residual_metric"]<1e-12),
        }
    with open(L.OUT/"verify_polished.json","w") as f: json.dump(fresh,f,indent=2)
    with open(L.OUT/"SUMMARY_R2.json","w") as f: json.dump(summary,f,indent=2)
    files=[]
    for p in sorted(L.OUT.rglob("*")):
        if p.is_file():
            if p.name in ("MANIFEST.json",): continue
            files.append({"path":str(p.relative_to(L.AGENT)),"bytes":p.stat().st_size,"sha256":L.sha_file(p)})
    scripts=[]
    for p in sorted((L.AGENT/"scripts").iterdir()):
        if p.suffix==".py" and not p.name.startswith("_"):
            scripts.append({"path":str(p.relative_to(L.AGENT)),"sha256":L.sha_file(p)})
    with open(L.OUT/"MANIFEST.json","w") as f: json.dump({"agent":"lq-p4l-w06","outputs":files,"scripts":scripts},f,indent=2)
    for d in (4,5,6):
        s=summary["d"][str(d)]
        print("d=%d r=%d before_cross=%.4e polished_cross=%.4e factor=%.2f min_eig_beta=%.2e sum_res=%.2e exact=%s"
              %(d,d*d,s["gns_before"]["cross_product_fro_max"],s["polished"]["cross_product_fro_max"],
                s["polished"]["improvement_factor_cross"],s["polished"]["min_eig_betas"],
                s["polished"]["sum_residual"],s["is_m11_exact_witness"]))
if __name__=="__main__": main()
