#!/usr/bin/env python3
"""Exact integer verification of Tandon arXiv:2608.30273:
  * admissibility of all 10 BPZ combining rules (condition (i)+(ii), Def. 6),
  * pairwise separation of all 3 terminal codes,
  * every printed Gao / heterogeneous profile in Sections 3.1 and 4.2,
  * the BPZ cardinality recursion, final n25 and M_star,
  * the root M_star^(1/500) and its exact relation to the campaign baseline
    B = 32588407547461085 / 10^16,
  * the Appendix B Table 5 component arithmetic and B.5 parameter arithmetic.

Output: ledger_output.json
"""
import json
import os
import sys
from decimal import Decimal, getcontext
from fractions import Fraction
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
LABELS = ["B", "N", "A", "D", "O", "H", "V"]
LI = {l: i for i, l in enumerate(LABELS)}
PERP = {"B": {"O", "H", "V"}, "N": {"A", "D", "O", "H", "V"}, "A": {"N", "D", "H"},
        "D": {"N", "A", "V"}, "O": {"B", "N"}, "H": {"B", "N", "A"}, "V": {"B", "N", "D"}}
sys.set_int_max_str_digits(20000)
BASE_B = "32588407547461085"
BASE_DEN = 10 ** 16


def load(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as fh:
        return json.load(fh)


# ------------------------------------------------------------------ rules
def check_rules(rules):
    rep = {"combining": {}, "terminal": {}}
    CR = rules["combining_rules"]
    for name, R in sorted(CR.items()):
        comp = {k: [tuple(x) for x in v] for k, v in R["components"].items()}
        arity = R["arity"]
        # duplicates?
        nodup = all(len(set(v)) == len(v) for v in comp.values())
        # condition (i): any two distinct tuples in same output component separated somewhere
        cond_i_bad = []
        for lam in LABELS:
            ts = comp[lam]
            for a in range(len(ts)):
                for b in range(a + 1, len(ts)):
                    if not any(ts[a][i] in PERP[ts[b][i]] for i in range(arity)):
                        cond_i_bad.append((lam, ts[a], ts[b]))
        # condition (ii): for every lambda perp mu, tuples from the two components separated
        cond_ii_bad = []
        for lam in LABELS:
            for mu in sorted(PERP[lam]):
                for ta in comp[lam]:
                    for tb in comp[mu]:
                        if not any(ta[i] in PERP[tb[i]] for i in range(arity)):
                            cond_ii_bad.append((lam, ta, mu, tb))
        rep["combining"][name] = {
            "arity": arity,
            "total_words": sum(len(v) for v in comp.values()),
            "duplicates": not nodup,
            "cond_i_bad_count": len(cond_i_bad),
            "cond_ii_bad_count": len(cond_ii_bad),
            "admissible": nodup and not cond_i_bad and not cond_ii_bad,
        }
        assert rep["combining"][name]["admissible"], (name, cond_i_bad[:2], cond_ii_bad[:2])
    TC = rules["terminal_codes"]
    for name, T in sorted(TC.items()):
        words = [tuple(x) for x in T["words"]]
        arity = T["arity"]
        nodup = len(set(words)) == len(words)
        bad = []
        for a in range(len(words)):
            for b in range(a + 1, len(words)):
                if not any(words[a][i] in PERP[words[b][i]] for i in range(arity)):
                    bad.append((words[a], words[b]))
        rep["terminal"][name] = {"arity": arity, "total_words": len(words),
                                 "duplicates": not nodup, "separated_pairs_bad": len(bad),
                                 "valid": nodup and not bad}
        assert rep["terminal"][name]["valid"], (name, bad[:2])
    return rep


def apply_rule(rule, vecs):
    """BPZ Proposition 1 cardinality map. vecs[i] is a 7-vector in LABELS order."""
    out = []
    for lam in LABELS:
        tot = 0
        for tup in rule["components"][lam]:
            prod = 1
            for i, lab in enumerate(tup):
                prod *= vecs[i][LI[lab]]
            tot += prod
        out.append(tot)
    return tuple(out)


def terminal_size(code, vecs):
    tot = 0
    for tup in code["words"]:
        prod = 1
        for i, lab in enumerate(tup):
            prod *= vecs[i][LI[lab]]
        tot += prod
    return tot


# ------------------------------------------------------------------ profiles
def rev(p):
    a, t, s, o, h, v = p
    return (a, t, s, o, v, h)


def gao(L, R):
    aL, tL, sL, oL, hL, vL = L
    aR, tR, sR, oR, hR, vR = R
    return (
        (aL - tL) * (aR - tR) + tL * sR + sL * tR,
        tL * oR + oL * tR,
        sL * sR,
        oL * oR + (hL + vL) * (hR + vR),
        hL * oR + oL * vR,
        vL * oR + oL * hR,
    )


def het(L, R, params):
    (j0, o0, h0, v0), (jH, qH), (jV, qV) = params
    aL, tL, sL, oL, hL, vL = L
    aR, tR, sR, oR, hR, vR = R
    return (
        (aL - tL) * (aR - tR) + tL * sR + sL * tR,
        tL * oR + oL * tR,
        j0 * oR + jH * hR + jV * vR,
        o0 * oR + qH * hR + qV * vR,
        h0 * oR + (jV - qV) * vR,
        v0 * oR + (jH - qH) * hR,
    )


def phi(p):
    a, t, s, o, h, v = p
    return (a - t, o, v, h, t, t, t)  # (B,N,A,D,O,H,V)


def main():
    rules = load("paper_rules.json")
    base = load("base_data.json")
    checks = {}
    rep = {"source": rules["source"]}
    rep["rule_checks"] = check_rules(rules)
    CR = rules["combining_rules"]
    TC = rules["terminal_codes"]

    # ---------------- printed profiles from the paper ----------------
    G5 = (367, 8, 367, 322, 26, 19)
    sG5 = rev(G5)
    assert sG5 == (367, 8, 367, 322, 19, 26)

    def expect(name, got, printed):
        ok = tuple(got) == tuple(printed)
        checks[name] = {"computed": list(got), "printed": list(printed), "match": ok}
        assert ok, (name, got, printed)
        return got

    G10 = expect("G10", gao(G5, G5), (134753, 5152, 134689, 105709, 14490, 14490))
    G10A = expect("G10A", gao(sG5, G5), (134753, 5152, 134689, 105709, 12236, 16744))
    G10D = expect("G10D", gao(G5, sG5), (134753, 5152, 134689, 105709, 16744, 12236))
    assert G10[0:4] == G10A[0:4] == G10D[0:4]

    # check S2a reproduces gao on all ordinary products
    for (label, Lp, Rp, outn) in [("G10", G5, G5, G10), ("G10A", sG5, G5, G10A),
                                   ("G10D", G5, sG5, G10D)]:
        rule_out = apply_rule(CR["S_2a"], [phi(Lp), phi(Rp)])
        expected = phi(outn)
        assert tuple(rule_out) == tuple(expected), (label, rule_out, expected)

    # Eq (111)/(112): fifteen-dimensional gadgets
    G15X = expect("G15X", gao(G10, G5), (49495055, 2504616, 49430863, 35342398, 6674251, 7414214))
    G15A_X = expect("G15A_X", gao(G10A, G5), (49495055, 2504616, 49430863, 35342398, 5948463, 8140002))
    G15D_X = expect("G15D_X", gao(G10D, sG5), (49495055, 2504616, 49430863, 35342398, 8140002, 5948463))
    G15het = expect("G15het", het(G10, G5, ((134689, 105709, 14490, 14490), (134753, 27488), (134753, 27488))),
                    (49495055, 2504616, 49433743, 35275258, 6703815, 7454670))
    G15A_het = expect("G15A_het", het(G10A, G5, ((134689, 105709, 12236, 16744), (134753, 27488), (134689, 28980))),
                      (49495055, 2504616, 49432527, 35303606, 5948463, 8180458))
    G15D_het = expect("G15D_het", het(G10D, sG5, ((134689, 105709, 16744, 12236), (134689, 28980), (134753, 27488))),
                      (49495055, 2504616, 49432527, 35303606, 8180458, 5948463))
    # also check Table 6 J0 parameters sum / cross-consistency
    reps = {
        "G15het": (G15het, ((134689, 105709, 14490, 14490), (134753, 27488), (134753, 27488))),
        "G15A_het": (G15A_het, ((134689, 105709, 12236, 16744), (134753, 27488), (134689, 28980))),
        "G15D_het": (G15D_het, ((134689, 105709, 16744, 12236), (134689, 28980), (134753, 27488))),
    }
    for nm, (p, prm) in reps.items():
        j0, o0, h0, v0 = prm[0]
        assert j0 == o0 + h0 + v0, (nm, prm)

    # Step 2: G30^(6)
    pG30_6 = expect("G30_6", het(G15X, G15het,
                     ((49433743, 35275258, 6703815, 7454670), (49495055, 12839823), (49495055, 12839823))),
                    (2455719231434017, 176870111100096, 2444563032022369, 1426136268314719, 509731462042710, 508695301664940))
    # Step 3
    pG25_8 = expect("G25_8", het(G15A_X, G10D,
                     ((49432527, 35303606, 5948463, 8180458), (49495055, 12839823), (49495055, 12839823))),
                    (6682019915439, 446844487240, 6659829690543, 4104006957194, 1077319494019, 1478503239330))
    pG40_8 = expect("G40_8", het(G15D_X, pG25_8,
                     ((49432527, 35303606, 8180458, 5948463), (49433743, 14045805), (49495055, 12839823))),
                    (331761855244358723969, 26071517201241409024, 329305968864222045505,
                     179001784071649220449, 87767535795425989412, 62536648997146835644))
    # Step 4
    G15Ahet_rev = rev(G15A_het)
    pG30L = expect("G30L", gao(G15A_X, G15Ahet_rev),
                   (2455716185820961, 176941111954464, 2443492469880801,
                    1446768903083453, 420235140891852, 576488425905496))
    pGhat30 = expect("Ghat30", het(G15A_X, G15Ahet_rev,
                      ((49432527, 35303606, 5948463, 8180458), (49495055, 12839823), (49430863, 14088465))),
                     (2455716185820961, 176941111954464, 2444076335041121,
                      1435184942161465, 420235140891852, 588656251987804))
    pGhat25 = expect("Ghat25", het(G15A_X, G10D,
                      ((49432527, 35303606, 5948463, 8180458), (49495055, 12839823), (49433743, 14045805))),
                     (6682019915439, 446844487240, 6659079476911,
                      4118763352946, 1061812884635, 1478503239330))
    pG25R = rev(pGhat25)
    assert pG25R == (6682019915439, 446844487240, 6659079476911, 4118763352946, 1478503239330, 1061812884635)
    pG30pp = gao(G15het, G15het)
    assert pG30pp[0] == 2455726444728097
    checks["G30pp_main_size"] = {"computed": pG30pp[0], "printed": 2455726444728097,
                                 "match": pG30pp[0] == 2455726444728097}
    assert pG30pp[0] == 2455726444728097

    pG55 = expect("G55", het(pG30L, pG25R,
                   ((2444076335041121, 1435184942161465, 420235140891852, 588656251987804),
                    (2455726444728097, 841760069965664), (2455726444728097, 841760069965664))),
                  (16478688413981213775272008847, 1375259276200664518625890664,
                   16304893524159967980117037071, 8049523822718249447032963650,
                   3444579390015851502852512947, 4810790311425867030231560474))

    # ---------------- B.5 derived arithmetic ----------------
    derived = {
        "X10_minus_NX10zero": (134689 - 105709, 28980),
        "X15X_minus_NX15zeroX": (49430863 - 35342398, 14088465),
        "G15het_j0_sum": (35275258 + 6703815 + 7454670, 49433743),
        "G15Ahet_j0_sum": (35303606 + 5948463 + 8180458, 49432527),
        "G15Dhet_j0_sum": (35303606 + 8180458 + 5948463, 49432527),
        "Ghat30_j0_sum": (1435184942161465 + 420235140891852 + 588656251987804, 2444076335041121),
        "B15_size": (G15het[0] - G15het[1], 46990439),
    }
    rep["B5_derived_arithmetic"] = {}
    for k, (got, want) in derived.items():
        ok = got == want
        rep["B5_derived_arithmetic"][k] = {"computed": got, "expected": want, "match": ok}
        assert ok, (k, got, want)

    # ---------------- Table 5 arithmetic ----------------
    a15, t15, s15, o15, h15, v15 = G15het
    comps = [
        ("B15xB15", (a15 - t15) ** 2, 2208101357412721, 827599599610592),
        ("R15xX15^0", t15 * o15, 88350975590928, 6686131598464),
        ("P15^HxX15^H", t15 * h15, 16790482310040, 194829147616),
        ("P15^VxX15^V", t15 * v15, 18671085756720, 194829147616),
        ("X15^0xR15", o15 * t15, 88350975590928, 6694533241984),
        ("X15^HxP15^V", h15 * t15, 16790482310040, 195073609696),
        ("X15^VxP15^H", v15 * t15, 18671085756720, 195073609696),
    ]
    tab5 = []
    for name, got_size, want_size, contrib in comps:
        tab5.append({"component": name, "computed_size": got_size, "printed_size": want_size,
                     "size_match": got_size == want_size, "contribution": contrib})
        assert got_size == want_size, (name, got_size, want_size)
    assert sum(x["computed_size"] for x in tab5) == 2455726444728097
    assert sum(x["contribution"] for x in tab5) == 841760069965664
    rep["table5"] = {"components": tab5, "size_total": sum(x["computed_size"] for x in tab5),
                     "contribution_total": sum(x["contribution"] for x in tab5)}

    # ---------------- BPZ cardinality vectors ----------------
    n6 = phi(pG30_6)
    n11 = phi(rev(pG55))
    n8 = phi(pG40_8)
    n6_printed = (2278849120333921, 1426136268314719, 508695301664940, 509731462042710,
                  176870111100096, 176870111100096, 176870111100096)
    n11_printed = (15103429137780549256646118183, 8049523822718249447032963650,
                   3444579390015851502852512947, 4810790311425867030231560474,
                   1375259276200664518625890664, 1375259276200664518625890664, 1375259276200664518625890664)
    n8_printed = (305690338043117314945, 179001784071649220449, 62536648997146835644,
                  87767535795425989412, 26071517201241409024, 26071517201241409024, 26071517201241409024)
    for nm, got, printed in [("n6", n6, n6_printed), ("n11", n11, n11_printed), ("n8", n8, n8_printed)]:
        checks[nm] = {"computed": list(got), "printed": list(printed), "match": tuple(got) == printed}
        assert tuple(got) == printed, (nm, got, printed)

    n25 = apply_rule(CR["S_3b"], [n6, n11, n8])
    n25_printed = (
        12651555102711866584006925012965893561076969596025225905818339799,
        3066132745665704601020173586804414424611769880543231510544034510,
        4664412231532807578550047842170656906931895714626194718133859805,
        5561607824514622663538712910059154540700557990699908637174352708,
        0,
        911561283323995002333709184151818987697897558779375600768623640,
        911561283323995002333709184151818987697897558779375600768623640,
    )
    checks["n25"] = {"computed": list(n25), "printed": list(n25_printed), "match": tuple(n25) == n25_printed}
    assert tuple(n25) == n25_printed

    M_star = terminal_size(TC["K_4a"], [n25, n25, n25, n25])
    M_star_paper = int(
        "339646729181174569434085175737183332253173907546511006059711"
        "525903249092770468764004403539584283592629896215203947372766"
        "811966557767583863304708327733085591599903170761021314133740"
        "610665958348235292745609889506981587295019498664860797917849"
        "96498585401881281"
    )
    M_star_B4 = int(
        "3396467291811745694340851757371833322531739075465110"
        "0605971152590324909277046876400440353958428359262989"
        "6215203947372766811966557767583863304708327733085591"
        "5999031707610213141337406106659583482352927456098895"
        "0698158729501949866486079791784996498585401881281"
    )
    assert M_star_paper == M_star_B4
    checks["M_star"] = {"computed": str(M_star), "printed_eq106": str(M_star_paper),
                        "printed_B4": str(M_star_B4),
                        "match": M_star == M_star_paper == M_star_B4,
                        "digits": len(str(M_star))}
    assert M_star == M_star_paper == M_star_B4

    # ---------------- root and exact baseline comparison ----------------
    getcontext().prec = 110
    root = (Decimal(M_star).ln() / Decimal(500)).exp()
    paper_root_str = "3.2588326203532663091215390518104754376053875943219555178734747247104368"
    paper_root = Decimal(paper_root_str)
    rep["root"] = {
        "M_star_digits": len(str(M_star)),
        "decimal_root_100": str(root),
        "paper_root_70": paper_root_str,
        "matches_paper_to_64dp": str(root)[:len(paper_root_str)] == paper_root_str or abs(root - paper_root) < Decimal("1e-64"),
        "abs_diff_from_paper": str(abs(root - paper_root)),
        "baseline_B": "3.2588407547461085",
    }
    B = Fraction(int(BASE_B), int(BASE_DEN))
    # exact: M_star < B^500  <=> M_star*10^(16*500) < 32588407547461085^500
    lhs = M_star * (10 ** (16 * 500))
    rhs = int(BASE_B) ** 500
    cmp = (lhs > rhs) - (lhs < rhs)
    rep["baseline_comparison"] = {
        "lhs_Mstar_times_10pow8000": str(lhs),
        "rhs_32588407547461085_pow500": str(rhs),
        "comparison": cmp,
        "beats_campaign_baseline": cmp > 0,
        "exact_statement": "M_star < (32588407547461085/10^16)^500" if cmp < 0 else "M_star >= baseline^500",
    }
    assert cmp < 0
    # decimal gap
    Br = Decimal(BASE_B) / Decimal(BASE_DEN)
    rep["baseline_comparison"]["root_minus_B_decimal"] = str(root - Br)
    rep["baseline_comparison"]["root_lt_B"] = root < Br
    assert root < Br

    # warm-up d=200 printed number (sanity)
    a100 = 2019566410046082519473049091812626784766961954468801
    t100 = 169483552007138542660886975007057178898284167227200
    s100 = 1980800582609313371231331570113696358456445857134401
    a200 = (a100 - t100) ** 2 + 2 * t100 * s100
    # Note: the paper's Eq (72) is the concatenation of two displayed digit runs.
    a200_paper = int(
        "4094232818726419107644671962602278993363036698767319"
        "682486929900807041313140911658278692029232150857601"
    )
    rep["warmup_d200_main_size"] = {"computed": str(a200), "printed": str(a200_paper),
                                    "match": a200 == a200_paper}
    assert a200 == a200_paper

    # paper's BPZ reference root
    rep["reference_roots"] = {
        "Gao_d200": "3.258789153908691016",
        "BPZ_d200": "3.258805369885",
        "BPZ_d500": "3.258827985920007034526478965794221",
        "Tandon_warmup_d200": "3.2588236744275819433344360437765093813959865800495343",
        "Tandon_main_d500": paper_root_str,
    }
    rep["profile_checks"] = checks
    rep["all_assertions_passed"] = True
    with open(os.path.join(HERE, "ledger_output.json"), "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, sort_keys=False)
    print("rules: all 10 combining rules admissible; all 3 terminal codes valid")
    print("profile checks passed:", len(checks), "entries")
    print("n25 =", n25)
    print("M_star =", M_star, " (", len(str(M_star)), "digits )")
    print("root   =", str(root)[:80])
    print("paper root match:", rep["root"]["matches_paper_to_64dp"])
    print("vs baseline B=3.2588407547461085: M_star < B^500 ?", cmp < 0)
    print("  root - B =", rep["baseline_comparison"]["root_minus_B_decimal"])
    print("wrote ledger_output.json")


if __name__ == "__main__":
    main()
