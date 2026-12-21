# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Compare the vendored Lean files of e10_bridge with their originals.

Usage:
  uv run statement_diff.py ANTHROPIC_ROOT OPENAI_ROOT

ANTHROPIC_ROOT is the original `vp-vnp/` directory of anthropics/formal-math (commit 11b6c7e),
OPENAI_ROOT the original `lean/` directory of openai/math (commit 3344da5). The vendored files are
the `.lean` files under Nc/, Ov/, Paper/ and OAI/ next to this script.

Checks:
  1. Every vendored OpenAI file is byte-identical to its original.
  2. Every vendored Anthropic file exists in the original. The script lists each declaration whose
     text differs (the port is allowed to change proofs only; PORTING.md gives the reasons).
  3. The protected definitions (the ones the bridge statement depends on) are textually identical,
     line by line, and so are all context lines (import, namespace, section, end, open, variable,
     universe, attribute, instance headers) of the files that contain them. The two files
     Ov/Core/Tensor.lean and Nc/Flag/Cases.lean, which hold most of these definitions, must be
     byte-identical.
Ends with ALL OK, or with a list of failures (exit code 1).
"""
import difflib
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

# Protected definitions, fully qualified, with the file that declares them.
PROTECTED = {
    "Ov/Core/Tensor.lean": [
        "Ov.Ten", "Ov.Ten.Loc", "Ov.Ten.app", "Ov.Ten.Restr", "Ov.Ten.SumRestr", "Ov.Ten.one",
        "Ov.Ten.mul", "Ov.Ten.push", "Ov.Ten.unit", "Ov.Ten.wire", "Ov.Spec", "Ov.Spec.e",
    ],
    "Nc/Price/Basic.lean": ["Nc.Price.specCone", "Nc.Price.Prices", "Nc.Price.IsPrice"],
    "Nc/Flag/Cases.lean": ["Nc.Flag.CaseOne"],
}
BYTE_IDENTICAL_ANTHROPIC = ["Ov/Core/Tensor.lean", "Nc/Flag/Cases.lean"]

DECL_KW = (
    r"(?:def|theorem|lemma|abbrev|structure|class|inductive|instance|example|opaque|axiom)"
)
MODIFIERS = r"(?:(?:noncomputable|private|protected|partial|unsafe|nonrec)\s+)*"
DECL_RE = re.compile(r"^(?:@\[[^\]]*\]\s*)?" + MODIFIERS + DECL_KW + r"\b\s*([^\s:({\[]*)")
CONTEXT_RE = re.compile(
    r"^\s*(?:import|namespace|section|end|open|variable|universe|attribute|noncomputable section|"
    r"set_option|omit|include|export)\b"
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


def blocks(lines):
    """Map each line index to the qualified name of the declaration that contains it.

    A declaration starts at a line matching DECL_RE (a preceding doc comment belongs to it) and ends
    where the next declaration, doc comment or context line starts. Context lines get the name
    '<context>'. Namespaces are tracked to qualify names.
    """
    owner = ["<header>"] * len(lines)
    ns = []  # stack of (kind, name)
    current = "<header>"
    anon = 0
    pending_doc_start = None
    in_doc = False
    for i, ln in enumerate(lines):
        s = ln.rstrip("\n")
        if in_doc:
            owner[i] = "<doc>"
            if "-/" in s:
                in_doc = False
            continue
        if s.startswith("/--") or s.startswith("/-!"):
            pending_doc_start = i
            owner[i] = "<doc>"
            if "-/" not in s[3:]:
                in_doc = True
            continue
        m_ns = re.match(r"^namespace\s+(\S+)", s)
        m_sec = re.match(r"^(?:noncomputable\s+)?section\b\s*(\S*)", s)
        m_end = re.match(r"^end\b\s*(\S*)", s)
        if m_ns:
            ns.append(("ns", m_ns.group(1)))
            owner[i] = "<context>"
            current = "<context>"
            continue
        if m_sec:
            ns.append(("sec", m_sec.group(1)))
            owner[i] = "<context>"
            current = "<context>"
            continue
        if m_end:
            if ns:
                ns.pop()
            owner[i] = "<context>"
            current = "<context>"
            continue
        if CONTEXT_RE.match(s) and not s.startswith(" "):
            owner[i] = "<context>"
            current = "<context>"
            continue
        m = DECL_RE.match(s)
        if m:
            name = m.group(1)
            kw = re.search(DECL_KW, s).group(0)
            if not name or name.startswith(":"):
                anon += 1
                name = f"<anonymous {kw} #{anon}: {s.strip()[:60]}>"
            prefix = ".".join(n for k, n in ns if k == "ns")
            if name.startswith("_root_."):
                full = name[len("_root_."):]
            else:
                full = f"{prefix}.{name}" if prefix else name
            current = full
            if pending_doc_start is not None:
                for j in range(pending_doc_start, i):
                    if owner[j] == "<doc>":
                        owner[j] = full
            pending_doc_start = None
            owner[i] = full
            continue
        if s.strip() == "":
            owner[i] = current
            continue
        pending_doc_start = None if not s.startswith(" ") and owner[i - 1] != "<doc>" else pending_doc_start
        owner[i] = current
    return owner


def decl_text(lines, owner, name):
    return [ln for ln, o in zip(lines, owner) if o == name]


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(2)
    anth_root, oai_root = sys.argv[1], sys.argv[2]
    failures = []

    # 1. OpenAI files: byte-identical.
    oai = lean_files(HERE, ["OAI"])
    print(f"OpenAI: {len(oai)} vendored files")
    if not oai:
        failures.append("no vendored OpenAI files found")
    for rel in oai:
        orig = os.path.join(oai_root, rel)
        if not os.path.isfile(orig):
            failures.append(f"OpenAI {rel}: no original")
            continue
        with open(os.path.join(HERE, rel), "rb") as a, open(orig, "rb") as b:
            if a.read() != b.read():
                failures.append(f"OpenAI {rel}: differs from the original")
    print(f"OpenAI: byte-identical files: {len(oai) - sum(1 for f in failures if f.startswith('OpenAI'))}")

    # 2. Anthropic files: list differing declarations.
    anth = lean_files(HERE, ["Nc", "Ov", "Paper"])
    print(f"Anthropic: {len(anth)} vendored files")
    if not anth:
        failures.append("no vendored Anthropic files found")
    changed_lines_total = 0
    identical = 0
    for rel in anth:
        orig = os.path.join(anth_root, rel)
        if not os.path.isfile(orig):
            failures.append(f"Anthropic {rel}: no original")
            continue
        with open(orig, encoding="utf-8") as fh:
            a = fh.readlines()
        with open(os.path.join(HERE, rel), encoding="utf-8") as fh:
            b = fh.readlines()
        if a == b:
            identical += 1
        elif rel in BYTE_IDENTICAL_ANTHROPIC:
            failures.append(f"Anthropic {rel}: must be byte-identical, differs")
        oa, ob = blocks(a), blocks(b)
        touched = {}
        sm = difflib.SequenceMatcher(a=a, b=b, autojunk=False)
        for tag, i1, i2, j1, j2 in sm.get_opcodes():
            if tag == "equal":
                continue
            names = set(oa[i1:i2]) | set(ob[j1:j2])
            if i1 == i2 and j1 < j2:  # pure insertion: attribute to the neighbor
                names |= {oa[i1 - 1] if i1 > 0 else "<header>"}
            changed_lines_total += max(i2 - i1, j2 - j1)
            for n in names:
                touched.setdefault(n, []).append((i1 + 1, i2, j1 + 1, j2))
        for n, hunks in sorted(touched.items()):
            spans = ", ".join(f"orig {x}-{y} / new {u}-{v}" for x, y, u, v in hunks)
            print(f"  {rel}: changed declaration {n}  [{spans}]")
            if n in ("<context>",):
                failures.append(f"Anthropic {rel}: a context line (import/namespace/open/variable/...) differs")
        for name in PROTECTED.get(rel, []):
            ta, tb = decl_text(a, oa, name), decl_text(b, ob, name)
            if not ta:
                failures.append(f"Anthropic {rel}: protected definition {name} not found in the original")
            elif ta != tb:
                failures.append(f"Anthropic {rel}: protected definition {name} differs")
            elif name in touched:
                failures.append(f"Anthropic {rel}: a diff hunk touches protected definition {name}")
            else:
                print(f"  {rel}: protected {name}: identical ({len(ta)} lines)")
    for rel in PROTECTED:
        if rel not in anth:
            failures.append(f"Anthropic {rel}: protected file not vendored")
    print(f"Anthropic: byte-identical files: {identical}; changed lines (max of the two sides per hunk): "
          f"{changed_lines_total}")

    if failures:
        print("FAILURES:")
        for f in failures:
            print("  " + f)
        sys.exit(1)
    print("ALL OK")


if __name__ == "__main__":
    main()
