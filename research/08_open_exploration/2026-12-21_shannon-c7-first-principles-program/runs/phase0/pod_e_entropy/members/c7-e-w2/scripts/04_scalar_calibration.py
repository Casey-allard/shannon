"""Scalar calibration of the collapsed collective object (f_coll = vartheta).
All constants are exact formulas or record values; finite numerics are not
Theta bounds.
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "outputs"); os.makedirs(OUT, exist_ok=True)
th7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
th7bar = 7 / th7
sqrt5 = math.sqrt(5)
sqrt10 = math.sqrt(10)
Theta_lo = 3.2588407547461085
window_lo_at_theta_lo = 7 / Theta_lo
window_hi = sqrt5
res = {
    "C5_uniform": {"lambda": 0.5 * math.log(5), "f_coll": sqrt5,
                   "calibration": "exact log(sqrt5), f(C5)=sqrt5"},
    "C7": {"vartheta": th7, "lambda_uniform": math.log(th7), "f_coll": th7,
           "Theta_lower_certified": Theta_lo, "ge_3": th7 >= 3.0,
           "ge_sqrt10": th7 >= sqrt10, "below_vartheta": False,
           "note": "f_coll(C7)=vartheta(C7), not a strict gap; W32.3 window requires a value <vartheta, so not applicable"},
    "C7bar": {"vartheta": th7bar, "f_coll": th7bar,
              "product_with_C7": th7 * th7bar,
              "W32_3_window_for_a_new_point": [th7bar, window_hi],
              "lower_endpoint_at_Theta_lo": window_lo_at_theta_lo},
    "C7_product_check_abs": abs(th7 * th7bar - 7.0),
    "sqrt5": sqrt5, "sqrt10": sqrt10,
    "G27_record": {"vartheta_G27": 9, "Theta_upper_record": 7,
                   "f_coll_G27": 9,
                   "passes_le_7_control": False,
                   "note": "f_coll=vartheta, so it gives 9 on G27; a new point below vartheta would have to give <=7. This failure is expected for the collapsed theta object."},
    "W01_distinction": {"H_f_C5": 2.5, "sqrt5": sqrt5, "equal": False,
                        "true_statement": "the type-refined fractional-Haemers uniformity calibration fails; its non-uniform gap question is logically separate"},
    "corridor_unchanged": {"Theta_lo": Theta_lo, "vartheta_C7": th7}
}
assert abs(th7 * th7bar - 7) < 1e-12
assert th7 >= sqrt10
with open(os.path.join(OUT, "04_scalar_calibration.json"), "w") as f:
    json.dump(res, f, indent=2)
print("C5 f_coll =", sqrt5, " lambda =", 0.5 * math.log(5))
print("C7 f_coll = vartheta =", th7, " (>=sqrt10:", th7 >= sqrt10, ")")
print("C7bar f_coll =", th7bar, " product =", th7 * th7bar)
print("G27: f_coll=9 (theta), record Theta(G27)<=7, control <=7 fails as expected for theta")
print("wrote", os.path.join(OUT, "04_scalar_calibration.json"))
