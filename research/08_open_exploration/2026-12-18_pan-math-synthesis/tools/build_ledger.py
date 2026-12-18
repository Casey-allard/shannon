#!/usr/bin/env python3
"""Build wave1/LEDGER.md and wave1/ledger.json from the agent messages on disk.

Run from the campaign dir:
    python3 -B tools/build_ledger.py
"""
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAM = HERE.parent
W = CAM / "wave1"
MAN = json.loads((W / "manifest.json").read_text())
IDS = MAN["field_ids"]
PAIRS = [tuple(p) for p in MAN["pairings"]]


def load(path):
    try:
        return json.loads(path.read_text())
    except Exception:
        return None


def main():
    passports = {fid: load(W / "passports" / (fid + ".json")) for fid in IDS}
    cards = {fid: load(W / "cards" / (fid + ".json")) for fid in IDS}
    fusions = {"X%02d" % (i + 1): load(W / "fusions" / ("X%02d.json" % (i + 1)))
               for i in range(len(PAIRS))}
    rt_field = {fid: load(W / "redteam" / (fid + ".json")) for fid in IDS}
    rt_fusion = {"X%02d" % (i + 1): load(W / "redteam" / ("X%02d.json" % (i + 1)))
                 for i in range(len(PAIRS))}
    int1 = load(W / "integration" / "INT-1-portfolio.json")
    int2 = load(W / "integration" / "INT-2-critique.json")

    lines = ["# WAVE 1 LEDGER — Pan-Math Synthesis Swarm", ""]
    lines.append("Generated from the agent JSON messages under `wave1/`.")
    lines.append("")
    lines.append("- Field passports present: %d / %d" % (sum(bool(v) for v in passports.values()), len(IDS)))
    lines.append("- Field expert files present: %d / %d" % (sum(bool(v) for v in cards.values()), len(IDS)))
    lines.append("- Fusion files present: %d / %d" % (sum(bool(v) for v in fusions.values()), len(PAIRS)))
    lines.append("- Field red-team files present: %d / %d" % (sum(bool(v) for v in rt_field.values()), len(IDS)))
    lines.append("- Fusion red-team files present: %d / %d" % (sum(bool(v) for v in rt_fusion.values()), len(PAIRS)))
    lines.append("")

    vc = Counter()
    for r in rt_field.values():
        if r:
            for t in r.get("targets", []):
                vc[t.get("verdict", "?")] += 1
    for r in rt_fusion.values():
        if r:
            for t in r.get("targets", []):
                vc[t.get("verdict", "?")] += 1
    lines.append("## Red-team verdicts")
    lines.append("")
    lines.append("| verdict | count |")
    lines.append("| :--- | ---: |")
    for k, v in vc.most_common():
        lines.append("| %s | %d |" % (k, v))
    lines.append("")

    lines.append("## Field seats")
    lines.append("")
    lines.append("| id | field | passport | cards | verdicts |")
    lines.append("| :--- | :--- | :--- | :--- | :--- |")
    for fid in IDS:
        p = passports.get(fid)
        e = cards.get(fid)
        r = rt_field.get(fid)
        vt = ""
        if r:
            vt = ", ".join("%s=%s" % (t["target_id"], t["verdict"]) for t in r.get("targets", []))
        ct = ""
        if e:
            ct = "; ".join("%s [%s]" % (c.get("title", ""), c.get("type", "")) for c in e.get("cards", []))
        lines.append("| %s | %s | %s | %s | %s |" % (
            fid, (p or {}).get("field", "PRESENT" if p else "MISSING"),
            "ok" if p else "MISSING", ct or "MISSING", vt))
    lines.append("")

    lines.append("## Field passports — verdicts (verbatim, short)")
    lines.append("")
    for fid in IDS:
        p = passports.get(fid)
        if p:
            lines.append("- **%s** %s — %s" % (fid, p.get("field", ""), p.get("verdict", "").replace("\n", " ")))
    lines.append("")

    lines.append("## Mechanism cards (all)")
    lines.append("")
    for fid in IDS:
        e = cards.get(fid)
        if not e:
            continue
        for c in e.get("cards", []):
            lines.append("### %s — %s" % (c.get("id"), c.get("title")))
            lines.append("")
            lines.append("- type: %s" % c.get("type"))
            lines.append("- formal object: %s" % c.get("formal_object", "").replace("\n", " "))
            lines.append("- statement schema: %s" % c.get("statement_schema", "").replace("\n", " "))
            lines.append("- why not already: %s" % c.get("why_not_already", "").replace("\n", " "))
            lines.append("- breaks: %s" % c.get("breaks", "").replace("\n", " "))
            lines.append("- falsifier: %s" % c.get("falsifier", "").replace("\n", " "))
            lines.append("- calibration: %s" % c.get("calibration", "").replace("\n", " "))
            lines.append("")

    lines.append("## Fusion cards")
    lines.append("")
    for i, pair in enumerate(PAIRS):
        xid = "X%02d" % (i + 1)
        f = fusions.get(xid)
        if not f:
            lines.append("- **%s** %s: MISSING" % (xid, pair)); continue
        lines.append("### %s — %s / %s" % (xid, pair[0], pair[1]))
        lines.append("")
        lines.append("- pair assessment: %s" % f.get("pair_assessment", "").replace("\n", " "))
        for c in f.get("cards", []):
            lines.append("  - **%s** %s [%s]: %s" % (c.get("id"), c.get("title"), c.get("type"),
                                                       c.get("new_object", "").replace("\n", " ")))
    lines.append("")

    if int1:
        lines.append("## Integration readout (INT-1)")
        lines.append("")
        lines.append(int1.get("one_screen", ""))
        lines.append("")
        lines.append("| rank | id | title | score | next probe | kill condition |")
        lines.append("| ---: | :--- | :--- | :--- | :--- | :--- |")
        for i, x in enumerate(int1.get("ranked_portfolio", []), 1):
            lines.append("| %d | %s | %s | %s | %s | %s |" % (
                i, x.get("id", ""), x.get("title", "").replace("|", "\\|"), x.get("score", ""),
                x.get("next_probe", "").replace("|", "\\|"), x.get("kill_condition", "").replace("|", "\\|")))
        lines.append("")
        lines.append("**common missing lemma:** " + int1.get("common_missing_lemma", "").replace("\n", " "))
        lines.append("")
        lines.append("**decisive probes:** " + "; ".join(int1.get("decisive_probes", [])))
        lines.append("")
        lines.append("**revision queue:** " + "; ".join(int1.get("revision_queue", [])))
        lines.append("")
        lines.append("**dissents:** " + "; ".join(int1.get("dissents", [])))
        lines.append("")
    if int2:
        lines.append("## Integration critique (INT-2)")
        lines.append("")
        lines.append("- missing lemma status: " + int2.get("missing_lemma_status", ""))
        lines.append("- recommended next round: " + int2.get("recommended_next_round", ""))
        lines.append("- critique: " + "; ".join(int2.get("critique", [])))
        lines.append("- corrected portfolio: " + "; ".join(int2.get("corrected_portfolio", [])))
        lines.append("")

    (W / "LEDGER.md").write_text("\n".join(lines).rstrip() + "\n")
    out = {
        "counts": {
            "passports": sum(bool(v) for v in passports.values()),
            "experts": sum(bool(v) for v in cards.values()),
            "fusions": sum(bool(v) for v in fusions.values()),
            "rt_field": sum(bool(v) for v in rt_field.values()),
            "rt_fusion": sum(bool(v) for v in rt_fusion.values()),
        },
        "verdicts": dict(vc),
        "passports": passports,
        "cards": cards,
        "fusions": fusions,
        "redteam_field": rt_field,
        "redteam_fusion": rt_fusion,
        "integration": {"INT-1": int1, "INT-2": int2},
    }
    (W / "ledger.json").write_text(json.dumps(out, indent=1, ensure_ascii=False))
    print("wrote", W / "LEDGER.md", "and", W / "ledger.json")
    print("counts:", out["counts"])
    print("verdicts:", out["verdicts"])


if __name__ == "__main__":
    main()
