"""Certify an explicit per-width subset of the two physical row inventories."""
import argparse
import importlib.util
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ahmed", type=Path)
    parser.add_argument("sparks", type=Path)
    parser.add_argument("masks", type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    spec = importlib.util.spec_from_file_location("width_replay", root / "verify.py")
    widths = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(widths)
    a = args.ahmed.resolve()
    s = args.sparks.resolve()
    widths.pin(a, widths.AHMED_REV)
    widths.pin(s, widths.SPARKS_REV)
    sys.path.insert(0, str(a / "src"))
    api = importlib.import_module("verify_final")
    ahmed = widths.parse_books(a / "data/improved-books.json", widths.AHMED_BOOK_HASH)
    sparks = widths.parse_books(s / "updates/2026-12-07/certificate.json", widths.X002_HASH)
    base = api.read(api.DATA / "bpz_seed.json")
    rect = api.read(api.DATA / "rectangles.json.gz")
    lower = api.F.audit(api.DATA)
    api.V.check_terminal_origin(rect, lower["rules"])
    certificate = json.loads(args.masks.read_text())
    widths.check(certificate["columns"] == ["Ahmed", "Sparks X002"], "Source order")
    selection = certificate["selection"]
    widths.check(set(selection) == set(map(str, range(3, 10))), "Missing side width")
    selected_rows = {}
    for k in range(3, 10):
        masks = selection[str(k)]
        widths.check(len(masks) == 2, f"Need one row mask per source at width {k}")
        selected_rows[k] = []
        for source, book in enumerate((ahmed["books"], sparks["rows"])):
            bits = int(masks[source], 16)
            size = len(book[str(k)])
            widths.check(0 <= bits < 1 << size, "Row index exceeds input domain")
            selected_rows[k].extend((source, i) for i in range(size) if bits & (1 << i))
    sides, n_pairs, n_rows = widths.reconstruct_rows(api, ahmed, sparks, selected_rows, base)
    sides[2] = lower["side"][2]
    rule = lower["rules"]["S3b"]
    grouped = api.V.grouped_check(*api.V.load_tables(
        rect, api.V.Geometry(lower["seed"], sides, rule, rect["nodes"])))
    mass, coverage = api.expanded_count(rect, lower["seed"], sides, rule)
    widths.check(mass == int(grouped["M"]), "Grouped and expanded cardinalities disagree")
    root_rate = api.X.checked_floor(mass, 700, 30)
    q = int(root_rate.replace(".", ""))
    widths.check(q**700 < mass * 10**21000 < (q + 1)**700, "Exact root bracket")
    ahmed_mass = int(api.read(a / "results/certificate.json")["M"])
    widths.check(mass > max(ahmed_mass, int(sparks["M"])), "Parent comparison")
    result = {"dimension": 700, "M": str(mass), "root": root_rate,
              "sideCounts": {k: list(map(str, v)) for k, v in sides.items()}}
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "outer.json"
        path.write_text(json.dumps(result))
        node = json.loads(subprocess.check_output(
            ["node", s / "verify_outer.js", s / "upstream", path], text=True))
    widths.check(node["M"] == str(mass) and node["allPairs"] == coverage["rectangle_pairs"],
                 "Node terminal replay disagrees")
    result.update(maskSHA256=widths.digest(args.masks), physicalSideRows=n_rows,
                  physicalSidePairs=n_pairs, terminalRectangles=node["rectangles"],
                  terminalPairs=node["allPairs"], ahmedCommit=widths.AHMED_REV,
                  sparksCommit=widths.SPARKS_REV)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
