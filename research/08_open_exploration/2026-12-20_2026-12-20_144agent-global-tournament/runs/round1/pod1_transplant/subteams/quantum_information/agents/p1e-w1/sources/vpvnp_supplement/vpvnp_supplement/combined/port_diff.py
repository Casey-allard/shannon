# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Compare the ported Lean files of `combined/` with their originals and classify every change.

Usage:
  uv run port_diff.py ORIG_VPVNP [--oai OPENAI_LEAN] [--cone FILE]

ORIG_VPVNP is the original `vp-vnp/` directory (anthropics/formal-math at commit 11b6c7e, plus the `Explicit`
library of explicit_threshold/); OPENAI_LEAN, if given, the original `lean/` directory of openai/math (commit
3344da5). FILE is the output of `lake env lean Combined/DefCone.lean`: one line per Anthropic declaration in the
definitional cone of the final statements (name, module, first line, last line). Without --cone the script runs
`lake env lean Combined/DefCone.lean` itself (in the directory of this script).

Checks and output:
  1. Every `.lean` file under Nc/, Ov/, Paper/, NS1/, Explicit/ exists in ORIG_VPVNP. Every changed declaration is
     classified as proof-only (a theorem whose statement text is unchanged), statement (a theorem whose statement
     text changed), definition (any change in a def/abbrev/instance/structure/class/inductive/opaque, signature or
     body), context (import, namespace, open, variable, ... lines) or doc (comments only). Statement, definition
     and context changes are printed in full as unified diffs.
  2. With --oai: every file under OAI/ is byte-identical to its original.
  3. The declarations of the definitional cone (FILE) are textually identical to the originals: none of their
     source lines is touched by a diff hunk, and no context line of their files differs. Every exception is
     listed with its diff.
Ends with ALL OK only if check 2 passes, no context line differs, and check 3 finds no difference; otherwise it
ends with NOT OK and the list of failures (exit code 1).
"""
import difflib
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ANTHROPIC_TOPS = ["Nc", "Ov", "Paper", "NS1", "Explicit"]

DEF_KW = ("def", "abbrev", "instance", "structure", "class", "inductive", "opaque", "axiom")
THM_KW = ("theorem", "lemma", "example")
DECL_KW = r"(?:def|theorem|lemma|abbrev|structure|class|inductive|instance|example|opaque|axiom)"
MODIFIERS = r"(?:(?:noncomputable|private|protected|partial|unsafe|nonrec|scoped|local)\s+)*"
ATTR = r"(?:@\[[^\]]*\]\s*)?"
DECL_RE = re.compile(r"^" + ATTR + MODIFIERS + r"(?:" + ATTR + r")?" + r"(" + DECL_KW + r")\b\s*([^\s:({\[]*)")
CONTEXT_RE = re.compile(
    r"^(?:import|namespace|section|end|open|variable|universe|attribute|noncomputable section|"
    r"set_option|omit|include|export|local notation|notation|scoped|macro|syntax|@\[)\b"
)


def lean_files(root, tops):
    out = []
    for top in tops:
        base = os.path.join(root, top)
        if not os.path.isdir(base):
            continue
        for dirpath, _, files in os.walk(base):
            for f in files:
                if f.endswith(".lean"):
                    out.append(os.path.relpath(os.path.join(dirpath, f), root))
    return sorted(out)


def parse(lines):
    """Return (owner, kind, isdoc) per line.

    owner[i]: qualified name of the declaration containing line i, or '<context>', '<header>', '<doc>'.
    kind[name]: the declaration keyword. isdoc[i]: line i is inside a comment.
    A declaration starts at a DECL_RE line (a doc comment right before it belongs to it) and runs until the next
    declaration, doc comment, or context line at column 0.
    """
    n = len(lines)
    owner = ["<header>"] * n
    isdoc = [False] * n
    kinds = {}
    ns = []
    current = "<header>"
    anon = 0
    pending_doc = []
    in_comment = 0
    for i, ln in enumerate(lines):
        s = ln.rstrip("\n")
        if in_comment:
            isdoc[i] = True
            owner[i] = "<doc>"
            in_comment += s.count("/-") - s.count("-/")
            if in_comment <= 0:
                in_comment = 0
            continue
        if s.startswith("/-"):
            isdoc[i] = True
            owner[i] = "<doc>"
            pending_doc.append(i)
            depth = s.count("/-") - s.count("-/")
            if depth > 0:
                in_comment = depth
            continue
        m_ns = re.match(r"^namespace\s+(\S+)", s)
        m_sec = re.match(r"^(?:noncomputable\s+)?section\b\s*(\S*)", s)
        m_end = re.match(r"^end\b\s*(\S*)", s)
        if m_ns or m_sec or m_end:
            if m_ns:
                ns.append(("ns", m_ns.group(1)))
            elif m_sec:
                ns.append(("sec", m_sec.group(1)))
            elif ns:
                ns.pop()
            owner[i] = "<context>"
            current = "<context>"
            pending_doc = []
            continue
        m = DECL_RE.match(s)
        if m:
            kw, name = m.group(1), m.group(2)
            if not name or name.startswith(":") or kw == "example":
                anon += 1
                name = f"<anonymous {kw} #{anon}: {s.strip()[:70]}>"
            prefix = ".".join(x for k, x in ns if k == "ns")
            if name.startswith("_root_."):
                full = name[len("_root_."):]
            else:
                full = f"{prefix}.{name}" if prefix else name
            kinds[full] = kw
            current = full
            # doc comment lines directly above
            j = i - 1
            while j >= 0 and (isdoc[j] or lines[j].strip() == "") and owner[j] in ("<doc>",):
                owner[j] = full
                j -= 1
            pending_doc = []
            owner[i] = full
            continue
        if CONTEXT_RE.match(s):
            owner[i] = "<context>"
            current = "<context>"
            pending_doc = []
            continue
        if s.strip().startswith("--"):
            isdoc[i] = True
        owner[i] = current
    return owner, kinds, isdoc


def split_statement(text):
    """Split a declaration's text into (statement, body) at the first top-level ':=', 'where' or '|'."""
    depth = 0
    i = 0
    L = len(text)
    opens, closes = "([{⟨⦃", ")]}⟩⦄"
    while i < L:
        c = text[i]
        if text.startswith("--", i):
            j = text.find("\n", i)
            i = L if j < 0 else j
            continue
        if text.startswith("/-", i):
            j = text.find("-/", i)
            i = L if j < 0 else j + 2
            continue
        if c in opens:
            depth += 1
        elif c in closes:
            depth -= 1
        elif depth == 0:
            if text.startswith(":=", i):
                return text[:i], text[i:]
            if re.match(r"\bwhere\b", text[i:i + 6]) and (i == 0 or not text[i - 1].isalnum()):
                return text[:i], text[i:]
            if c == "|" and text[text.rfind("\n", 0, i) + 1:i].strip() == "":
                # a match alternative at the start of a line
                return text[:i], text[i:]
        i += 1
    return text, ""


def decl_lines(lines, owner, isdoc, name):
    return [ln for k, (ln, o) in enumerate(zip(lines, owner)) if o == name and not isdoc[k]]


def run_cone():
    r = subprocess.run(["lake", "env", "lean", "Combined/DefCone.lean"], cwd=HERE, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout)
        print(r.stderr)
        sys.exit("lake env lean Combined/DefCone.lean failed")
    return r.stdout


def main():
    args = sys.argv[1:]
    if not args or args[0].startswith("-"):
        print(__doc__)
        sys.exit(2)
    orig_root = args[0]
    oai_root = cone_file = None
    if "--oai" in args:
        oai_root = args[args.index("--oai") + 1]
    if "--cone" in args:
        cone_file = args[args.index("--cone") + 1]
    failures = []

    # 2. OpenAI files.
    if oai_root:
        oai = lean_files(HERE, ["OAI"])
        bad = 0
        for rel in oai:
            orig = os.path.join(oai_root, rel)
            if not os.path.isfile(orig):
                failures.append(f"OpenAI {rel}: no original")
                bad += 1
                continue
            with open(os.path.join(HERE, rel), "rb") as a, open(orig, "rb") as b:
                if a.read() != b.read():
                    failures.append(f"OpenAI {rel}: differs from the original")
                    bad += 1
        print(f"OpenAI: {len(oai)} vendored files, byte-identical: {len(oai) - bad}")
    else:
        print("OpenAI: not checked (no --oai)")

    # 1. Anthropic and Explicit files.
    files = lean_files(HERE, ANTHROPIC_TOPS)
    print(f"Anthropic and Explicit: {len(files)} files")
    by_kind = {"proof": [], "statement": [], "definition": [], "context": [], "doc": []}
    changed_lines = {"proof": 0, "statement": 0, "definition": 0, "context": 0, "doc": 0}
    identical = 0
    touched_lines = {}  # rel -> set of new-file line numbers (1-based) inside non-equal hunks
    context_changed = set()
    for rel in files:
        orig = os.path.join(orig_root, rel)
        if not os.path.isfile(orig):
            failures.append(f"{rel}: no original")
            continue
        with open(orig, encoding="utf-8") as fh:
            a = fh.readlines()
        with open(os.path.join(HERE, rel), encoding="utf-8") as fh:
            b = fh.readlines()
        if a == b:
            identical += 1
            touched_lines[rel] = set()
            continue
        oa, ka, da = parse(a)
        ob, kb, db = parse(b)
        sm = difflib.SequenceMatcher(a=a, b=b, autojunk=False)
        tl = set()
        hunks_by_name = {}
        for tag, i1, i2, j1, j2 in sm.get_opcodes():
            if tag == "equal":
                continue
            tl.update(range(j1 + 1, j2 + 1))
            if i1 == i2:  # pure insertion: attribute to the line before
                tl.add(j1)
            names = set(oa[i1:i2]) | set(ob[j1:j2])
            if i1 == i2:
                names |= {oa[i1 - 1] if i1 > 0 else "<header>"}
            only_doc = all(da[k] for k in range(i1, i2)) and all(db[k] for k in range(j1, j2))
            for nm in names:
                hunks_by_name.setdefault(nm, []).append((i1, i2, j1, j2, only_doc))
        touched_lines[rel] = tl
        for nm, hs in sorted(hunks_by_name.items()):
            if nm in ("<doc>", "<header>") or all(od for *_, od in hs):
                groups = {"doc": hs}
            elif nm == "<context>":
                groups = {"context": hs}
                context_changed.add(rel)
            else:
                kw = kb.get(nm) or ka.get(nm) or "?"
                if kw in THM_KW:
                    # Statement extent: the non-comment lines of the declaration up to the one containing the
                    # top-level ':=' (or 'where' / '|'). A hunk is a statement change if the statement text differs
                    # and the hunk touches a line of the statement extent; otherwise it is a proof change.
                    ia = [k for k, o in enumerate(oa) if o == nm and not da[k]]
                    ib = [k for k, o in enumerate(ob) if o == nm and not db[k]]
                    sa, _ = split_statement("".join(a[k] for k in ia))
                    sb, _ = split_statement("".join(b[k] for k in ib))
                    if sa == sb:
                        groups = {"proof": hs}
                    else:
                        enda = ia[min(sa.count("\n"), len(ia) - 1)] if ia else -1
                        endb = ib[min(sb.count("\n"), len(ib) - 1)] if ib else -1
                        groups = {}
                        for h in hs:
                            i1, i2, j1, j2, _ = h
                            in_stmt = (i1 < i2 and i1 <= enda) or (j1 < j2 and j1 <= endb)
                            groups.setdefault("statement" if in_stmt else "proof", []).append(h)
                else:
                    groups = {"definition": hs}
            for cls, hh in groups.items():
                changed_lines[cls] += sum(max(i2 - i1, j2 - j1) for i1, i2, j1, j2, _ in hh)
                by_kind[cls].append((rel, nm, hh, a, b, oa, ob, da, db))

    print(f"Anthropic and Explicit: byte-identical files: {identical}, changed files: {len(files) - identical}")
    total = sum(changed_lines.values())
    print(f"changed lines (max of the two sides per hunk, a hunk shared by two declarations counted for each): "
          f"{total}; by kind: " + ", ".join(f"{k} {v}" for k, v in changed_lines.items()))
    print(f"changed declarations: " + ", ".join(f"{k} {len(v)}" for k, v in by_kind.items()))

    def show_full(entry):
        # The hunks of this entry, each with one line of context.
        rel, nm, hs, a, b, *_ = entry
        for i1, i2, j1, j2, _ in hs:
            print(f"      @@ orig {i1 + 1}-{i2} / combined {j1 + 1}-{j2}")
            if i1 > 0:
                print("        " + a[i1 - 1].rstrip("\n"))
            for ln in a[i1:i2]:
                print("      - " + ln.rstrip("\n"))
            for ln in b[j1:j2]:
                print("      + " + ln.rstrip("\n"))

    if "--table" in args:
        # Markdown rows for PORTING.md: one row per changed line pair of each hunk.
        reasons = {}
        rfile = args[args.index("--table") + 1]
        if os.path.isfile(rfile):
            for line in open(rfile, encoding="utf-8"):
                if "\t" in line and not line.startswith("#"):
                    k, v = line.rstrip("\n").split("\t", 1)
                    reasons[k] = v
        rows = []
        for cls in ("proof", "statement", "definition", "context", "doc"):
            for rel, nm, hs, a, b, *_ in by_kind[cls]:
                for i1, i2, j1, j2, _ in hs:
                    for k in range(max(i2 - i1, j2 - j1)):
                        o = a[i1 + k].rstrip("\n").strip() if i1 + k < i2 else "(none)"
                        nw = b[j1 + k].rstrip("\n").strip() if j1 + k < j2 else "(none)"
                        oline = i1 + k + 1 if i1 + k < i2 else f"after {i1}"
                        key = f"{rel}:{j1 + k + 1 if j1 + k < j2 else j1}"
                        why = reasons.get(key, reasons.get(rel, "?"))
                        o, nw = o.replace("|", "\\|"), nw.replace("|", "\\|")
                        rows.append((rel, oline, f"| {rel} | {oline} ({nm}) | `{o}` | `{nw}` | {cls} | {why} |"))
        seen = set()
        print("\n== PORTING rows")
        for rel, oline, r in sorted(rows, key=lambda x: (x[0], str(x[1]).zfill(8))):
            if r not in seen:
                seen.add(r)
                print(r)
    for cls in ("proof", "doc"):
        print(f"\n== {cls} changes ({len(by_kind[cls])} declarations)")
        for rel, nm, hs, *_ in by_kind[cls]:
            spans = ", ".join(f"orig {i1 + 1}-{i2} / new {j1 + 1}-{j2}" for i1, i2, j1, j2, _ in hs)
            print(f"  {rel}: {nm}  [{spans}]")
    for cls in ("statement", "definition", "context"):
        print(f"\n== {cls} changes ({len(by_kind[cls])} declarations), in full")
        for entry in by_kind[cls]:
            rel, nm, hs, *_ = entry
            spans = ", ".join(f"orig {i1 + 1}-{i2} / new {j1 + 1}-{j2}" for i1, i2, j1, j2, _ in hs)
            print(f"  {rel}: {nm}  [{spans}]")
            show_full(entry)
    for rel in sorted(context_changed):
        failures.append(f"{rel}: a context line (import/namespace/open/variable/...) differs")

    # 3. Definitional cone of the final statements.
    text = open(cone_file, encoding="utf-8").read() if cone_file else run_cone()
    cone = []
    for line in text.splitlines():
        parts = line.split("\t")
        if len(parts) == 5 and parts[0] == "CONE":
            cone.append((parts[1], parts[2], int(parts[3]), int(parts[4])))
    print(f"\n== definitional cone of the final statements: {len(cone)} Anthropic declarations")
    if not cone:
        failures.append("definitional cone is empty (DefCone output not parsed)")
    nonid = 0
    seen_ranges = set()
    for name, mod, l1, l2 in cone:
        rel = mod.replace(".", "/") + ".lean"
        if rel not in touched_lines:
            if rel.split("/")[0] in ANTHROPIC_TOPS:
                failures.append(f"cone: {name}: file {rel} not compared")
            continue
        hit = sorted(x for x in touched_lines[rel] if l1 <= x <= l2)
        ctx = rel in context_changed
        if hit or ctx:
            nonid += 1
            why = f"lines {hit} changed" if hit else "context line of its file changed"
            failures.append(f"cone: {name} ({rel}:{l1}-{l2}) differs from the original: {why}")
            if (rel, l1, l2) not in seen_ranges:
                seen_ranges.add((rel, l1, l2))
                with open(os.path.join(orig_root, rel), encoding="utf-8") as fh:
                    a = fh.readlines()
                with open(os.path.join(HERE, rel), encoding="utf-8") as fh:
                    b = fh.readlines()
                sm = difflib.SequenceMatcher(a=a, b=b, autojunk=False)
                for tag, i1, i2, j1, j2 in sm.get_opcodes():
                    if tag != "equal" and j1 + 1 <= l2 and j2 >= l1:
                        print(f"  {name}: {rel} orig {i1 + 1}-{i2} / new {j1 + 1}-{j2}")
                        for ln in a[i1:i2]:
                            print("      - " + ln.rstrip("\n"))
                        for ln in b[j1:j2]:
                            print("      + " + ln.rstrip("\n"))
    print(f"cone declarations textually identical to the originals: {len(cone) - nonid} of {len(cone)}")

    if failures:
        print("\nNOT OK")
        for f in failures:
            print("  " + f)
        sys.exit(1)
    print("ALL OK")


if __name__ == "__main__":
    main()
