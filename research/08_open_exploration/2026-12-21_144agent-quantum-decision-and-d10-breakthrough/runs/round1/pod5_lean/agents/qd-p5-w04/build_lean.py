import json, sys, os
from collections import defaultdict

ROOT = os.path.dirname(os.path.abspath(__file__))
TEMPLATE = os.path.join(ROOT, "proof_template.lean.in")
SEED = os.path.join(ROOT, "../../../../../seeds/d6_M1120.json")

def load_points(limit=None):
    with open(SEED) as f:
        data = json.load(f)
    assert data["d"] == 6 and data["claimed_M"] == 1120 and len(data["points"]) == 1120
    pts = [tuple(p) for p in data["points"]]
    assert len(set(pts)) == 1120
    if limit is not None:
        pts = pts[:limit]
    return pts

def tree_literal(pts):
    root = {}
    for p in pts:
        d = root
        for c in [5,4,3,2,1]:
            d = d.setdefault(p[c], {})
        d.setdefault("sfx", []).append(p[0])
    def lit(d):
        cs = sorted(k for k in d if k != "sfx")
        if not cs:
            return "[" + ", ".join(map(str, sorted(d.get("sfx", [])))) + "]"
        return "[" + ", ".join(f"({k}, {lit(d[k])})" for k in cs) + "]"
    return lit(root)

def checker_defs():
    out = []
    for k in range(1, 6):
        out += [
            f"def crossOne{k} (v : Nat) (t : T{k-1}) : T{k} -> Bool",
            "  | [] => true",
            f"  | (w, u) :: rest => (if close v w then checkC{k-1} t u else true) && crossOne{k} v t rest",
            "",
            f"def withinChildren{k} : T{k} -> Bool",
            "  | [] => true",
            f"  | (v, t) :: rest => checkW{k-1} t && crossOne{k} v t rest && withinChildren{k} rest",
            "",
            f"def checkW{k} (xs : T{k}) : Bool := withinChildren{k} xs",
            "",
            f"def crossTwo{k} : T{k} -> T{k} -> Bool",
            "  | [], _ => true",
            f"  | (v, t) :: cs, ds => crossOne{k} v t ds && crossTwo{k} cs ds",
            "",
            f"def checkC{k} (xs ys : T{k}) : Bool := crossTwo{k} xs ys",
            "",
        ]
    return "\n".join(out)

def soundness():
    out = []
    for k in range(1, 6):
        km1 = k - 1
        out += [
            f"theorem crossOne{k}_sound : ∀ (v : Nat) (t : T{km1}) (rest : T{k}),",
            f"    v < 7 → WF{km1} t → WF{k} rest →",
            f"    crossOne{k} v t rest = true →",
            f"    ∀ q ∈ rest, CClose v q.1 →",
            f"      ∀ u ∈ pts{km1} t, ∀ w ∈ pts{km1} q.2, ¬ CV.close u w := by",
            "  intro v t rest hv hwt hwrest hcheck",
            "  induction rest with",
            "  | nil =>",
            "      intro q hq",
            "      cases hq",
            "  | cons pair rest' ih =>",
            "      obtain ⟨w0, u0⟩ := pair",
            f"      simp only [crossOne{k}] at hcheck",
            "      have hfirst : (if close v w0 then checkC" + str(km1) + " t u0 else true) = true := bool_and_left hcheck",
            f"      have htail : crossOne{k} v t rest' = true := bool_and_right hcheck",
            f"      have hw0 : w0 < 7 ∧ WF{km1} u0 := hwrest.2 (w0, u0) (by simp)",
            f"      have hwf_rest : WF{k} rest' := by",
            "        refine ⟨hwrest.1.2, ?_⟩",
            "        intro p hp",
            "        exact hwrest.2 p (by simp [hp])",
            "      intro q hq hC u hu w hw",
            "      rcases List.mem_cons.mp hq with hqeq | hq'",
            "      · cases hqeq",
            "        have hcw : close v w0 = true := (close_iff_CClose hv hw0.1).mpr hC",
            "        rw [hcw] at hfirst",
            f"        have hcc : checkC{km1} t u0 = true := by simpa using hfirst",
            f"        exact checkC{km1}_sound hwt hw0.2 hcc u hu w hw",
            "      · exact ih hwf_rest htail q hq' hC u hu w hw",
            "",
            f"theorem withinChildren{k}_sound : ∀ xs : T{k},",
            f"    WF{k} xs → withinChildren{k} xs = true → PackCV (pts{k} xs) := by",
            "  intro xs",
            "  induction xs with",
            "  | nil =>",
            "      intro _ _",
            "      exact pack_nil",
            "  | cons pair rest ih =>",
            "      obtain ⟨v, t⟩ := pair",
            "      intro hwf hcheck",
            f"      simp only [withinChildren{k}] at hcheck",
            "      have h12 := bool_and_left hcheck",
            f"      have hrest : withinChildren{k} rest = true := bool_and_right hcheck",
            f"      have htcheck : checkW{km1} t = true := bool_and_left h12",
            f"      have hcrossOne : crossOne{k} v t rest = true := bool_and_right h12",
            "      have hv : v < 7 := (hwf.2 (v, t) (by simp)).1",
            f"      have hwt : WF{km1} t := (hwf.2 (v, t) (by simp)).2",
            f"      have hwf_rest : WF{k} rest := by",
            "        refine ⟨hwf.1.2, ?_⟩",
            "        intro p hp",
            "        exact hwf.2 p (by simp [hp])",
            f"      have hpack_t : PackCV (pts{km1} t) := checkW{km1}_sound hwt htcheck",
            f"      have hpack_rest : PackCV (pts{k} rest) := ih hwf_rest hrest",
            f"      have hsplit : pts{k} ((v, t) :: rest) =",
            f"          (pts{km1} t).map (fun vec => CV.cons v vec) ++ pts{k} rest := by",
            f"        show lift pts{km1} ((v, t) :: rest) = _",
            "        unfold lift",
            "        rw [List.flatMap_cons]",
            "        rfl",
            "      rw [hsplit]",
            "      apply pack_append (pack_map_cons v hpack_t) hpack_rest",
            "      intro x hx y hy",
            "      rw [List.mem_map] at hx",
            "      obtain ⟨u, hu, rfl⟩ := hx",
            f"      have hy' : y ∈ lift pts{km1} rest := hy",
            "      rw [mem_lift] at hy'",
            "      obtain ⟨q, hq, w, hw, rfl⟩ := hy'",
            "      intro hcl",
            f"      exact (crossOne{k}_sound v t rest hv hwt hwf_rest hcrossOne q hq hcl.1 u hu w hw) hcl.2",
            "",
            f"theorem checkW{k}_sound {{xs : T{k}}} (hwf : WF{k} xs) (h : checkW{k} xs = true) :",
            f"    PackCV (pts{k} xs) :=",
            f"  withinChildren{k}_sound xs hwf h",
            "",
            f"theorem crossTwo{k}_sound : ∀ xs ys : T{k},",
            f"    WF{k} xs → WF{k} ys → crossTwo{k} xs ys = true →",
            f"      ∀ a ∈ pts{k} xs, ∀ b ∈ pts{k} ys, ¬ CV.close a b := by",
            "  intro xs",
            "  induction xs with",
            "  | nil =>",
            "      intro ys _ _ _ a ha",
            f"      have ha' : a ∈ lift pts{km1} ([] : T{k}) := ha",
            "      rw [mem_lift] at ha'",
            "      obtain ⟨p, hp, u, hu, haeq⟩ := ha'",
            "      cases hp",
            "  | cons pair rest ih =>",
            "      obtain ⟨v, t⟩ := pair",
            "      intro ys hwfx hwfy hcheck a ha b hb",
            f"      simp only [crossTwo{k}] at hcheck",
            f"      have hco : crossOne{k} v t ys = true := bool_and_left hcheck",
            f"      have hrestcheck : crossTwo{k} rest ys = true := bool_and_right hcheck",
            "      have hv : v < 7 := (hwfx.2 (v, t) (by simp)).1",
            f"      have hwt : WF{km1} t := (hwfx.2 (v, t) (by simp)).2",
            f"      have hwf_rest : WF{k} rest := by",
            "        refine ⟨hwfx.1.2, ?_⟩",
            "        intro p hp",
            "        exact hwfx.2 p (by simp [hp])",
            f"      have ha' : a ∈ lift pts{km1} ((v, t) :: rest) := ha",
            "      rw [mem_lift] at ha'",
            "      obtain ⟨p, hp, u, hu, haeq⟩ := ha'",
            "      subst a",
            f"      have hb' : b ∈ lift pts{km1} ys := hb",
            "      rw [mem_lift] at hb'",
            "      obtain ⟨q, hq, w, hw, hbeq⟩ := hb'",
            "      subst b",
            "      intro hcl",
            "      rcases List.mem_cons.mp hp with hpeq | hp'",
            "      · cases hpeq",
            f"        exact (crossOne{k}_sound v t ys hv hwt hwfy hco q hq hcl.1 u hu w hw) hcl.2",
            "      · have hmem : CV.cons p.1 u ∈ pts" + str(k) + " rest := by",
            f"          have hmem' : CV.cons p.1 u ∈ lift pts{km1} rest :=",
            f"            (mem_lift pts{km1} rest (CV.cons p.1 u)).mpr ⟨p, hp', u, hu, rfl⟩",
            "          exact hmem'",
            f"        exact ih ys hwf_rest hwfy hrestcheck (CV.cons p.1 u) hmem (CV.cons q.1 w) hb hcl",
            "",
            f"theorem checkC{k}_sound {{xs ys : T{k}}} (hwx : WF{k} xs) (hwy : WF{k} ys)",
            f"    (h : checkC{k} xs ys = true) :",
            f"    ∀ a ∈ pts{k} xs, ∀ b ∈ pts{k} ys, ¬ CV.close a b :=",
            f"  crossTwo{k}_sound xs ys hwx hwy h",
            "",
        ]
    return "\n".join(out)

def pts_bound():
    out = []
    for k in range(1, 6):
        out += [
            f"theorem pts{k}_bound {{xs : T{k}}} (h : WF{k} xs) : ∀ x ∈ pts{k} xs, CVBound x := by",
            "  intro x hx",
            f"  have hx' : x ∈ lift pts{k-1} xs := hx",
            "  rw [mem_lift] at hx'",
            "  obtain ⟨p, hp, u, hu, rfl⟩ := hx'",
            f"  exact ⟨(h.2 p hp).1, pts{k-1}_bound (h.2 p hp).2 u hu⟩",
            "",
        ]
    return "\n".join(out)

EXPORTS = [
    "Pod5.p5Cyc_self",
    "Pod5.close_iff_CClose",
    "Pod5.CV.close_self",
    "Pod5.CV.close_symm",
    "Pod5.cvClose_iff_point",
    "Pod5.pack_append",
    "Pod5.pack_map_cons",
    "Pod5.okPairs_spec",
    "Pod5.okCrossLeaf_spec",
    "Pod5.WFb5_sound",
    "Pod5.checkW0_sound",
    "Pod5.checkC0_sound",
]
for k in range(1,6):
    EXPORTS += [f"Pod5.checkW{k}_sound", f"Pod5.checkC{k}_sound"]
EXPORTS += [
    "Pod5.seedWFb",
    "Pod5.seedWF",
    "Pod5.seedCheck",
    "Pod5.seedCV_pack",
    "Pod5.seedPoints_nodup",
    "Pod5.seedPoints_packing",
    "Pod5.seedPoints_length",
    "Pod5.p5SeedD6_packing",
]

def build(outpath, limit=None):
    pts = load_points(limit)
    with open(TEMPLATE, encoding="utf-8") as f:
        tmpl = f.read()
    tmpl = tmpl.replace("__BUCKET_LITERAL__", tree_literal(pts))
    tmpl = tmpl.replace("__CHECKER_DEFS__", checker_defs())
    tmpl = tmpl.replace("__CHECKER_SOUNDNESS__", soundness())
    tmpl = tmpl.replace("__PTS_BOUND__", pts_bound())
    tmpl = tmpl.replace("__PRINT_AXIOMS__", "\n".join(f"#print axioms {name}" for name in EXPORTS))
    tmpl = tmpl.replace("__M__", str(len(pts)))
    with open(outpath, "w", encoding="utf-8") as f:
        f.write(tmpl)
    print("wrote", outpath, "points", len(pts), "bytes", len(tmpl.encode("utf-8")))

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "dev"
    if mode == "dev":
        n = int(sys.argv[2]) if len(sys.argv) > 2 else 8
        build(os.path.join(ROOT, "proof_dev.lean"), limit=n)
    else:
        build(os.path.join(ROOT, "qd-p5-w04.lean"))
