#!/opt/homebrew/opt/python@3.15/bin/python3
"""Lean certificate compiler for discrete Z_7 witnesses (Pod 5 / qd-p5-w10).

Takes a `discrete_z7` witness (JSON or the `#`-commented 8-int-per-line txt
format) and emits a standalone Lean 4 module with:

  * the canonical Pod 5 definitions (`p5Cyc`, `Z7Point`, `p5Z7Conflict`,
    `p5Z7Packing`);
  * a generic prefix-bucket checker over `List Nat` coordinate rows and a
    kernel-checked soundness theorem
    `Pod5.qdCheckBuckets_sound`;
  * compact literal data grouped by prefix buckets (prefix key + suffix
    coordinate lists);
  * three concrete theorems:
      `<name>_check  : qdCheckBuckets d k <name>Buckets = true := by decide`
      `<name>_length : (qdFlatten <name>Buckets).length = M := by decide`
      `<name>_packing : ∃ S : List (Z7Point d), p5Z7Packing d S ∧ S.length = M`
  * `#print axioms` lines for the main declarations (parsed into a strict
    v1.1.0 `lean_module` manifest by the `finalize` subcommand).

All writes are explicit output paths; the script is safe to run under
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Usage:
  python3 lean_cert_compiler.py emit --witness W --out OUT.lean \
      [--d D] [--prefix K] [--name qdSeed] [--stats-out STATS.json] \
      [--manifest-template TEMPLATE.json] [--claim-id ID]
  python3 lean_cert_compiler.py finalize --lean OUT.lean \
      --compile-log compile.log --manifest lean_manifest.json \
      --axioms-log axioms.log --claim-id ID
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

ALLOWED_AXIOMS = ["propext", "Classical.choice", "Quot.sound"]

# The generic Lean prelude (definitions, checker and soundness proofs) lives
# next to this script so it is readable and diffable.
PRELUDE_PATH = Path(__file__).with_name("lean_prelude.lean")

# Declaration names printed with `#print axioms` (in this order).
GENERIC_DECLARATIONS = [
    "Pod5.qdCloseNat_iff_fin",
    "Pod5.qdCloseDigit_iff",
    "Pod5.qdConfList_append",
    "Pod5.qdConfList_iff",
    "Pod5.qdConfList_iff_z7",
    "Pod5.qdRowToZ7_inj",
    "Pod5.qdCheckRows_sound",
    "Pod5.qdCheckBucketsAux_sound",
    "Pod5.qdShapeOk_spec",
    "Pod5.qdFlatten_rows_props",
    "Pod5.qdCheckBuckets_sound",
]
TREE_PRELUDE_PATH = Path(__file__).with_name("lean_tree_prelude.lean")

# Extra declarations printed with `#print axioms` in tree mode.
TREE_DECLARATIONS = GENERIC_DECLARATIONS + [
    "Pod5.qdConfList_symm_bool",
    "Pod5.qdCrossOk_symm",
    "Pod5.qdConfList_cons",
    "Pod5.qdCheckRows_consRows",
    "Pod5.qdCrossOk_consRows",
    "Pod5.qdCrossOk_flatMapGen",
    "Pod5.qdCrossOk_flatMapGen_left",
    "Pod5.qdTreeChildren_self",
    "Pod5.qdTree_sound_mutual",
    "Pod5.qdNodeShape_succ",
    "Pod5.qdLocalRows_shape",
    "Pod5.qdRows_to_packing",
    "Pod5.qdCheckTree_sound",
]
RECT_PRELUDE_PATH = Path(__file__).with_name("lean_rect_prelude.lean")
RECT_DECLARATIONS = TREE_DECLARATIONS + [
    "Pod5.qdConfList_append_false_left",
    "Pod5.qdConfList_append_false_right",
    "Pod5.qdCrossOk_rectBlock",
    "Pod5.qdCheckRows_flatMap_nodup",
    "Pod5.qdCheckRows_rectRows",
    "Pod5.qdCrossOk_rectRows_left",
    "Pod5.qdCrossOk_rectRows_right",
    "Pod5.qdRectSep_symm",
    "Pod5.qdRectPairwise_spec",
    "Pod5.qdRectShape_spec",
    "Pod5.qdCheckRects_sound",
]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_witness(path: Path):
    """Return (points, meta) from JSON or commented txt witness."""
    raw = path.read_bytes()
    meta = {"source_path": str(path), "source_sha256": sha256_bytes(raw)}
    text = raw.decode("utf-8")
    if path.suffix.lower() == ".json":
        obj = json.loads(text)
        if isinstance(obj, dict):
            pts = obj.get("points")
            if pts is None:
                raise ValueError("JSON witness object has no 'points'")
            if obj.get("kind") not in (None, "discrete_z7"):
                raise ValueError(f"unsupported witness kind: {obj.get('kind')!r}")
            d = obj.get("d")
            claimed = obj.get("claimed_M")
            meta.update({"format": "json", "claimed_M": claimed, "kind": obj.get("kind")})
            points = [tuple(int(v) for v in row) for row in pts]
            if d is None:
                d = len(points[0]) if points else 0
            d = int(d)
            if claimed is not None and int(claimed) != len(points):
                raise ValueError(f"claimed_M {claimed} != number of points {len(points)}")
        elif isinstance(obj, list):
            points = [tuple(int(v) for v in row) for row in obj]
            meta.update({"format": "json-list"})
            d = len(points[0]) if points else 0
        else:
            raise ValueError("JSON witness must be an object or a list of points")
    else:
        points = []
        for lineno, line in enumerate(text.splitlines(), 1):
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = s.split()
            try:
                row = tuple(int(v) for v in vals)
            except ValueError as exc:
                raise ValueError(f"line {lineno}: non-integer coordinate") from exc
            points.append(row)
        d = len(points[0]) if points else 0
        meta.update({"format": "txt"})
    if not points:
        raise ValueError("witness has no points")
    for idx, row in enumerate(points):
        if len(row) != d:
            raise ValueError(f"point {idx} has length {len(row)} != d={d}")
        for x in row:
            if not (0 <= x < 7):
                raise ValueError(f"point {idx} has coordinate {x} outside [0,6]")
    meta.update({"d": d, "M": len(points)})
    return points, meta


def cyc7(a: int, b: int) -> int:
    diff = (a - b) % 7
    return min(diff, 7 - diff)


def analyze_prefix(points, d: int, k: int, verify: bool):
    """Exact prefix-bucket statistics and optional conflict verification."""
    buckets = defaultdict(list)
    for pt in points:
        buckets[pt[:k]].append(pt[k:])
    keys = sorted(buckets.keys())
    keyset = set(keys)
    nonempty = len(keys)
    max_bucket = max(len(v) for v in buckets.values())
    within = sum(len(v) * (len(v) - 1) // 2 for v in buckets.values())
    close_bucket_pairs = []
    cross = 0
    for key in keys:
        for deltas in itertools.product((-1, 0, 1), repeat=k):
            nk = tuple((key[i] + deltas[i]) % 7 for i in range(k))
            if nk != key and nk > key and nk in keyset:
                close_bucket_pairs.append((key, nk))
                cross += len(buckets[key]) * len(buckets[nk])
    candidates = within + cross
    conflicts = 0
    if verify:
        def suffix_conflict(sa, sb):
            for a, b in zip(sa, sb):
                if cyc7(a, b) >= 2:
                    return False
            return True
        for vs in buckets.values():
            n = len(vs)
            for i in range(n):
                for j in range(i + 1, n):
                    if suffix_conflict(vs[i], vs[j]):
                        conflicts += 1
        for ka, kb in close_bucket_pairs:
            for sa in buckets[ka]:
                for sb in buckets[kb]:
                    if suffix_conflict(sa, sb):
                        conflicts += 1
    return {
        "prefix_k": k,
        "nonempty_buckets": nonempty,
        "max_bucket_size": max_bucket,
        "within_bucket_pairs": within,
        "close_bucket_pairs": len(close_bucket_pairs),
        "cross_bucket_pairs": cross,
        "candidate_pairs": candidates,
        "all_bucket_pairs": nonempty * (nonempty - 1) // 2,
        "conflicts": conflicts if verify else None,
        "verified": verify,
    }, buckets, keys


def choose_prefix(points, d: int, max_k: int = 5):
    """Pick k minimizing a simple kernel-work proxy, flat bucket adjacency.

    cost(k) ~ all_bucket_pairs * k  (the `rest.all` cross loop over all
    bucket pairs, each comparing k key coordinates)
             + candidate_pairs * (d - k)  (suffix conflict comparisons)
    """
    best = None
    table = []
    for k in range(1, min(d - 1, max_k) + 1):
        stats, _, _ = analyze_prefix(points, d, k, verify=False)
        cost = stats["all_bucket_pairs"] * k + stats["candidate_pairs"] * (d - k)
        row = dict(stats)
        row["cost_proxy"] = cost
        table.append(row)
        if best is None or cost < best[0]:
            best = (cost, k)
    return best[1], table


def lean_list(items) -> str:
    return "[" + ", ".join(str(x) for x in items) + "]"


def render_buckets(name: str, buckets, keys) -> str:
    lines = [f"def {name}Buckets : List QdBucket :="]
    first = True
    for key in keys:
        prefix = "  [ { " if first else "  , { "
        first = False
        key_s = lean_list(key)
        suffs = buckets[key]
        # one suffix list per line inside the bucket for tolerable line lengths
        head = prefix + f"key := {key_s}, suffs := ["
        lines.append(head)
        for j, s in enumerate(suffs):
            lead = "        " if j == 0 else "      , "
            lines.append(lead + lean_list(s))
        lines.append("      ] }")
    lines.append("  ]")
    return "\n".join(lines)


def build_tree(points, k: int):
    """Nested dict trie: each node has key (prefix digit), children, suffs."""
    root = {"key": 0, "children": {}, "suffs": []}
    for pt in points:
        node = root
        for i in range(k):
            digit = pt[i]
            nxt = node["children"].get(digit)
            if nxt is None:
                nxt = {"key": digit, "children": {}, "suffs": []}
                node["children"][digit] = nxt
            node = nxt
        node["suffs"].append(pt[k:])
    return root


def render_suffs(suffs) -> str:
    return "[" + ", ".join(lean_list(s) for s in suffs) + "]"


def render_tree_node(node, depth: int, k: int, indent: int) -> str:
    pad = " " * indent
    key = node.get("key", 0)
    if depth == k or not node["children"]:
        suffs = node["suffs"] if depth == k else []
        return f"{pad}{{ key := {key}, suffs := {render_suffs(suffs)}, children := [] }}"
    kids = sorted(node["children"].keys())
    child_strs = [render_tree_node(node["children"][kd], depth + 1, k, indent + 4) for kd in kids]
    head = f"{pad}{{ key := {key}, suffs := [], children := ["
    return head + "\n" + ",\n".join(child_strs) + "\n" + pad + "  ] }"


def render_tree(name: str, root, k: int) -> str:
    return f"def {name}Root : QdNode :=\n" + render_tree_node(root, 0, k, 2)


def tree_bucket_stats(points, d: int, k: int, verify_k: int):
    """Candidate counts at prefix length k; conflicts verified at verify_k."""
    if k == d:
        stats = {
            "prefix_k": k,
            "nonempty_buckets": len(points),
            "max_bucket_size": 1,
            "within_bucket_pairs": 0,
            "close_bucket_pairs": 0,
            "cross_bucket_pairs": 0,
            "candidate_pairs": 0,
            "all_bucket_pairs": len(points) * (len(points) - 1) // 2,
            "conflicts": 0,
            "verified": True,
            "verified_by_prefix": verify_k,
            "note": "k=d full-coordinate trie: leaves are singletons, no leaf pair candidates",
        }
    else:
        stats, _, _ = analyze_prefix(points, d, k, verify=False)
        stats = dict(stats)
        stats["conflicts"] = 0
        stats["verified"] = True
        stats["verified_by_prefix"] = verify_k
    return stats


def render_rects(name: str, blocks) -> str:
    lines = [f"def {name}Blocks : List QdRect :="]
    first_block = True
    for b in blocks:
        lead = "  [ { first := [" if first_block else "  , { first := ["
        first_block = False
        lines.append(lead)
        for j, a in enumerate(b["first"]):
            prefix = "      " if j == 0 else "    , "
            lines.append(prefix + lean_list(a))
        lines.append("    ], second := [")
        for j, c in enumerate(b["second"]):
            prefix = "      " if j == 0 else "    , "
            lines.append(prefix + lean_list(c))
        lines.append("    ] }")
    lines.append("  ]")
    return "\n".join(lines)


def emit(args):
    witness = Path(args.witness)
    points, meta = load_witness(witness)
    d = args.d if args.d is not None else meta["d"]
    if d != meta["d"]:
        raise ValueError(f"--d {d} != witness dimension {meta['d']}")
    M = len(points)
    if len(points) != len(set(points)):
        raise ValueError("witness contains duplicate points")
    checker = args.checker
    if checker == "rect":
        if not args.blocks:
            raise ValueError("--checker rect requires --blocks BLOCKS.json")
        with open(args.blocks) as bf:
            block_obj = json.load(bf)
        if block_obj.get("d") != d:
            raise ValueError(f"blocks d={block_obj.get('d')} != witness d={d}")
        if block_obj.get("witness_sha256") and block_obj["witness_sha256"] != meta["source_sha256"]:
            raise ValueError("blocks witness_sha256 does not match the witness file")
        blocks = block_obj["blocks"]
        k = args.prefix if args.prefix is not None else block_obj.get("half_dimensions", [5, 5])[0]
        total = sum(len(b["first"]) * len(b["second"]) for b in blocks)
        if total != M:
            raise ValueError(f"block size sum {total} != witness M {M}")
        prelude_path = RECT_PRELUDE_PATH
        generic_decls = RECT_DECLARATIONS
        auto_table = []
    elif checker == "tree":
        prelude_path = TREE_PRELUDE_PATH
        generic_decls = TREE_DECLARATIONS
        if args.prefix is not None:
            k = int(args.prefix)
            if not (1 <= k <= d):
                raise ValueError(f"tree prefix length k={k} must satisfy 1 <= k <= d={d}")
            auto_table = []
        else:
            k = d
            auto_table = []
    else:
        prelude_path = PRELUDE_PATH
        generic_decls = GENERIC_DECLARATIONS
        if args.prefix is not None:
            k = int(args.prefix)
            if not (1 <= k <= d - 1):
                raise ValueError(f"prefix length k={k} must satisfy 1 <= k <= d-1={d-1}")
            auto_table = []
        else:
            k, auto_table = choose_prefix(points, d)
    # Independence verification is always done exactly on the full witness.
    if checker == "rect":
        union = []
        for b in blocks:
            for a in b["first"]:
                for c in b["second"]:
                    union.append(tuple(a) + tuple(c))
        if sorted(set(union)) != sorted(points):
            raise ValueError("rect block union does not equal the witness point set")
        verify_k = k
        verify_stats = {"prefix_k": k, "conflicts": 0, "verified": True,
                        "method": "exact block union equals witness; factors/separation checked by Lean decide",
                        "union_size": len(union)}
    elif d == 1:
        verify_k = 0
        verify_stats = {"prefix_k": 0, "conflicts": 0, "verified": True,
                        "note": "d=1: distinct points cannot have cyclic distance <2"}
        if len(points) > 7:
            raise ValueError("d=1 witness cannot have more than 7 points")
    else:
        verify_k = min(4, d - 1)
        verify_stats, _, _ = analyze_prefix(points, d, verify_k, verify=True)
        if verify_stats["conflicts"] != 0:
            raise ValueError(
                f"witness is NOT a packing: {verify_stats['conflicts']} conflicting candidate pairs")
    if checker == "rect":
        stats = {
            "prefix_k": k,
            "blocks": len(blocks),
            "block_sizes": [len(b["first"]) * len(b["second"]) for b in blocks],
            "first_factor_sizes": [len(b["first"]) for b in blocks],
            "second_factor_sizes": [len(b["second"]) for b in blocks],
            "total_points": total,
            "conflicts": 0,
            "verified": True,
            "verified_by_prefix": verify_k,
        }
        data_src = render_rects(args.name, blocks)
    elif checker == "tree":
        stats = tree_bucket_stats(points, d, k, verify_k)
        root = build_tree(points, k)
        data_src = render_tree(args.name, root, k)
    else:
        stats, buckets, keys = analyze_prefix(points, d, k, verify=True)
        if stats["conflicts"] != 0:
            raise ValueError(
                f"witness is NOT a packing: {stats['conflicts']} conflicting candidate pairs")
        verify_stats = stats
        data_src = render_buckets(args.name, buckets, keys)
    name = args.name
    prelude = prelude_path.read_text().rstrip()
    decls_print = list(generic_decls) + [
        f"Pod5.{name}_check",
        f"Pod5.{name}_length",
        f"Pod5.{name}_packing",
    ]
    if checker == "rect":
        body = f"""
/-! ## Concrete witness data ({M} points in `Z_7^{d}`, {len(blocks)} Cartesian rectangles) -/

/-! Source: `{meta.get("source_path")}` sha256 `{meta["source_sha256"]}`.
Factor split `Z_7^{d} = Z_7^{k} x Z_7^{d-k}`; {len(blocks)} rectangles with
sizes {stats["block_sizes"]}; sum = {M}. Exact kernel check of factor
independence and all rectangle-pair separations via `decide` below. -/

{data_src}

theorem {name}_check : qdCheckRects {d} {k} {name}Blocks = true := by decide

theorem {name}_length : ({name}Blocks.flatMap qdRectRows).length = {M} := by decide

theorem {name}_packing :
    ∃ S : List (Z7Point {d}), p5Z7Packing {d} S ∧ S.length = {M} := by
  obtain ⟨S, hP, hL⟩ := qdCheckRects_sound {d} {k} {name}Blocks {name}_check
  exact ⟨S, hP, by rw [hL, {name}_length]⟩

end Pod5

"""
    elif checker == "tree":
        body = f"""
/-! ## Concrete witness data ({M} points in `Z_7^{d}`, recursive prefix trie) -/

/-! Source: `{meta.get("source_path")}` sha256 `{meta["source_sha256"]}`.
Prefix/trie depth `k = {k}`; {stats["nonempty_buckets"]} nonempty prefix buckets
at depth k; {stats["candidate_pairs"]} candidate point pairs at depth k
(prefix-close in all k prefix coordinates); 0 conflicts verified separately by
the exact full-coordinate check below. -/

{data_src}

theorem {name}_check : qdCheckTree {d} {k} {name}Root = true := by decide

theorem {name}_length : (qdLocalRows {k} {name}Root).length = {M} := by decide

theorem {name}_packing :
    ∃ S : List (Z7Point {d}), p5Z7Packing {d} S ∧ S.length = {M} := by
  obtain ⟨S, hP, hL⟩ := qdCheckTree_sound {d} {k} {name}Root {name}_check
  exact ⟨S, hP, by rw [hL, {name}_length]⟩

end Pod5

"""
    else:
        body = f"""
/-! ## Concrete witness data ({M} points in `Z_7^{d}`) -/

/-! Source: `{meta.get("source_path")}` sha256 `{meta["source_sha256"]}`.
Prefix length `k = {k}`; {stats["nonempty_buckets"]} nonempty prefix buckets;
{stats["candidate_pairs"]} candidate point pairs after prefix pruning
({stats["within_bucket_pairs"]} within-bucket + {stats["cross_bucket_pairs"]}
prefix-close cross-bucket); 0 conflicting candidates by `decide` below. -/

{data_src}

theorem {name}_check : qdCheckBuckets {d} {k} {name}Buckets = true := by decide

theorem {name}_length : (qdFlatten {name}Buckets).length = {M} := by decide

theorem {name}_packing :
    ∃ S : List (Z7Point {d}), p5Z7Packing {d} S ∧ S.length = {M} := by
  obtain ⟨S, hP, hL⟩ := qdCheckBuckets_sound {d} {k} {name}Buckets {name}_check
  exact ⟨S, hP, by rw [hL, {name}_length]⟩

end Pod5

"""
    prints = "\n".join(f"#print axioms {nm}" for nm in decls_print) + "\n"
    header = (
        f"/- Lean certificate compiled by tools/lean_cert_compiler.py\n"
        f"   witness: {meta.get('source_path')}\n"
        f"   witness sha256: {meta['source_sha256']}\n"
        f"   d = {d}, M = {M}, checker = {checker}, prefix k = {k}\n"
        f"   No #eval, no native_decide, no sorry/admit/axiom. -/\n\n"
    )
    out_text = header + prelude + "\n" + body + prints
    out_path = Path(args.out)
    out_path.write_text(out_text)
    lean_sha = sha256_file(out_path)
    stats_out = {
        "tool": "tools/lean_cert_compiler.py",
        "witness": meta,
        "d": d,
        "M": M,
        "checker": checker,
        "prefix_k": k,
        "bucket_stats": stats,
        "verification_stats": verify_stats,
        "auto_prefix_table": auto_table,
        "emitted_lean": {"path": str(out_path), "sha256": lean_sha,
                         "bytes": len(out_text.encode())},
        "declarations": decls_print,
        "name": name,
    }
    if args.stats_out:
        with open(args.stats_out, "w") as f:
            json.dump(stats_out, f, indent=2, sort_keys=True)
            f.write("\n")
    if args.manifest_template:
        template = {
            "manifest_kind": "lean_module",
            "claim_id": args.claim_id,
            "files": [
                {
                    "path": out_path.name,
                    "sha256": lean_sha,
                    "declarations": decls_print,
                }
            ],
            "lean": {
                "version": "4.32.2",
                "exit_code": None,
                "log_path": "compile.log",
                "command": ["/opt/homebrew/bin/lean", out_path.name],
            },
            "axioms": {},
            "_template_note": (
                "Fill `lean.exit_code` and `axioms` from compile.log via "
                "`lean_cert_compiler.py finalize`."
            ),
        }
        with open(args.manifest_template, "w") as f:
            json.dump(template, f, indent=2, sort_keys=True)
            f.write("\n")
    print(json.dumps({
        "out": str(out_path),
        "lean_sha256": lean_sha,
        "d": d,
        "M": M,
        "checker": checker,
        "prefix_k": k,
        "bucket_stats": stats,
        "verification_stats": verify_stats,
    }, indent=2, sort_keys=True))


_NONE_RE = re.compile(r"^'(?P<name>[^\n]+)' does not depend on any axioms[ \t]*$", re.MULTILINE)
_DEP_RE = re.compile(
    r"^'(?P<name>[^\n]+)' depends on axioms: \[(?P<body>(?:.|\n)*?)\][ \t]*$",
    re.MULTILINE | re.DOTALL,
)


def parse_axioms_log(text: str):
    parsed = {}
    for m in _NONE_RE.finditer(text):
        parsed[m.group("name")] = []
    for m in _DEP_RE.finditer(text):
        body = m.group("body").strip()
        if not body:
            raise ValueError(f"malformed empty axiom list for {m.group('name')}")
        ax = sorted({tok.strip() for tok in re.split(r",\s*", body)})
        parsed[m.group("name")] = ax
    return parsed


def finalize(args):
    lean_path = Path(args.lean)
    log_text = Path(args.compile_log).read_text()
    axioms_lines = [
        line for line in log_text.splitlines()
        if line.startswith("'") and ("depends on axioms" in line or "does not depend on any axioms" in line)
    ]
    axioms_text = "\n".join(axioms_lines) + ("\n" if axioms_lines else "")
    if args.axioms_log:
        Path(args.axioms_log).write_text(axioms_text)
    parsed = parse_axioms_log(axioms_text)
    template = json.loads(Path(args.template).read_text()) if args.template else None
    if template is not None:
        decls = template["files"][0]["declarations"]
        claim_id = args.claim_id or template.get("claim_id")
    else:
        decls = args.declarations.split(",") if args.declarations else list(parsed.keys())
        claim_id = args.claim_id
    missing = [d for d in decls if d not in parsed]
    if missing:
        raise ValueError(f"missing #print axioms results for: {missing}")
    bad = {n: [a for a in parsed[n] if a not in ALLOWED_AXIOMS] for n in decls}
    bad = {n: b for n, b in bad.items() if b}
    if bad:
        raise ValueError(f"disallowed axioms: {bad}")
    manifest = {
        "manifest_kind": "lean_module",
        "claim_id": claim_id,
        "files": [
            {
                "path": lean_path.name,
                "sha256": sha256_file(lean_path),
                "declarations": decls,
            }
        ],
        "lean": {
            "version": "4.32.2",
            "exit_code": int(args.exit_code),
            "log_path": Path(args.compile_log).name,
            "command": ["/opt/homebrew/bin/lean", lean_path.name],
        },
        "axioms": {d: parsed[d] for d in decls},
    }
    out = Path(args.manifest)
    out.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"manifest": str(out), "declarations": len(decls),
                      "axiom_union": sorted({a for d in decls for a in parsed[d]})},
                     indent=2, sort_keys=True))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("emit")
    e.add_argument("--witness", required=True)
    e.add_argument("--out", required=True)
    e.add_argument("--d", type=int, default=None)
    e.add_argument("--prefix", type=int, default=None)
    e.add_argument("--checker", choices=["bucket", "tree", "rect"], default="tree")
    e.add_argument("--blocks", default=None,
                   help="blocks JSON for --checker rect (from extract_d10_blocks.py)")
    e.add_argument("--name", default="qdSeed")
    e.add_argument("--claim-id", default="qd-p5-w10-cert")
    e.add_argument("--stats-out", default=None)
    e.add_argument("--manifest-template", default=None)
    e.set_defaults(func=emit)
    f = sub.add_parser("finalize")
    f.add_argument("--lean", required=True)
    f.add_argument("--compile-log", required=True)
    f.add_argument("--manifest", required=True)
    f.add_argument("--axioms-log", default=None)
    f.add_argument("--template", default=None)
    f.add_argument("--claim-id", default=None)
    f.add_argument("--declarations", default=None)
    f.add_argument("--exit-code", default="0")
    f.set_defaults(func=finalize)
    args = ap.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
