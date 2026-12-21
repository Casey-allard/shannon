#!/usr/bin/env python3
"""Extract the BPZ combining rules / terminal codes and the exact certificate
ledger data of Tandon arXiv:2608.30273 from the stripped arXiv HTML text.

Run with the pinned interpreter:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      extract_paper_rules.py

Input:  source/tandon_text.txt (stripped HTML text stored beside this script).
Output: paper_rules.json
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "source", "tandon_text.txt")
OUT = os.path.join(HERE, "paper_rules.json")

LABELS = ["B", "N", "A", "D", "O", "H", "V"]

# Definition 4: lambda perp mu, transcribed from the paper's table.
PERP = {
    "B": {"O", "H", "V"},
    "N": {"A", "D", "O", "H", "V"},
    "A": {"N", "D", "H"},
    "D": {"N", "A", "V"},
    "O": {"B", "N"},
    "H": {"B", "N", "A"},
    "V": {"B", "N", "D"},
}
# sanity: symmetry and irreflexivity
for x in LABELS:
    assert x not in PERP[x], x
    for y in PERP[x]:
        assert x in PERP[y], (x, y)


def strip_dollar_tuples(chunk):
    """Return all tuples like (B,B,B) in a text chunk."""
    out = []
    for m in re.finditer(r"\(([BNADOHV](?:\s*,\s*[BNADOHV])*)\)", chunk):
        out.append(tuple(x.strip() for x in m.group(1).split(",")))
    return out


def parse_appendix_a(text):
    a_start = text.index("Appendix A BPZ Combining Rules and Terminal Codes", text.index("References"))
    b_start = text.index("Appendix B Finite Certificates", a_start)
    sec = text[a_start:b_start]
    lines = sec.splitlines()

    combining = {}
    terminal = {}
    i = 0
    while i < len(lines):
        line = lines[i]
        m = re.search(r"The rule \$S_\{(\d+)([a-z])\}\$ \((\d+) words\)", line)
        if m:
            arity, letter, expected = int(m.group(1)), m.group(2), int(m.group(3))
            name = f"S_{arity}{letter}"
            comp = {}
            i += 1
            # advance to the first T_ row
            while i < len(lines) and not re.search(r"\$T_\{?([BNADOHV])\}?\^", lines[i]):
                i += 1
            while i < len(lines):
                mm = re.search(r"\$T_\{?([BNADOHV])\}?\^\{\(", lines[i]) or re.search(r"\$T_\{?([BNADOHV])\}?\^", lines[i])
                if not mm:
                    break
                lab = mm.group(1)
                chunk = [lines[i]]
                i += 1
                while i < len(lines) and not re.search(r"\$T_\{?([BNADOHV])\}?\^", lines[i]) and not re.search(r"The rule \$S_|The terminal code \$K_|A\.\d", lines[i]):
                    chunk.append(lines[i])
                    i += 1
                comp[lab] = strip_dollar_tuples("\n".join(chunk))
            combining[name] = {"arity": arity, "expected_total_words": expected, "components": comp}
            continue
        m = re.search(r"The terminal code \$K_\{(\d+)([a-z])\}\$ \((\d+) words\)", line)
        if m:
            arity, letter, expected = int(m.group(1)), m.group(2), int(m.group(3))
            name = f"K_{arity}{letter}"
            chunk = []
            i += 1
            while i < len(lines) and not re.search(r"The rule \$S_|The terminal code \$K_|A\.\d", lines[i]):
                chunk.append(lines[i])
                i += 1
            terminal[name] = {"arity": arity, "expected_total_words": expected,
                              "words": strip_dollar_tuples("\n".join(chunk))}
            continue
        i += 1
    return combining, terminal


def parse_exchanges(text):
    """Parse the eight enc exchange pairs of B.1."""
    b_app = text.index("Appendix B Finite Certificates", text.index("References"))
    i = text.index("B.1 The eight exchanges defining", b_app)
    j = text.index("B.2 Certificate ledger", i)
    chunk = text[i:j]
    # collapsed form: $(3660,6494)$ \longrightarrow $(6110,4092),$ etc.
    pairs = re.findall(r"\$\((\d+),(\d+)\)\$\s*\n?\s*\$\\longrightarrow\((\d+),(\d+)\),\$", chunk)
    if not pairs:
        # fallback: find all ordered pairs of parenthesised integer pairs around longrightarrow
        flat = re.sub(r"[\s$\\]+", "", chunk)
        # easier: locate every "(a,b)" token then check neighbour tokens
        toks = re.findall(r"\((\d+),(\d+)\)", chunk)
        vals = [(int(a), int(b)) for a, b in toks]
        pairs = []
        for k in range(0, len(vals) - 1, 2):
            pairs.append((vals[k][0], vals[k][1], vals[k + 1][0], vals[k + 1][1]))
    out = []
    for a, b, c, d in pairs:
        out.append({"remove_encoded": [int(a), int(b)], "insert_encoded": [int(c), int(d)]})
    return out


def main():
    with open(SRC, encoding="utf-8") as fh:
        text = fh.read()
    combining, terminal = parse_appendix_a(text)
    exchanges = parse_exchanges(text)

    # Structural assertions on the extracted rule library.
    expected_combining = {"S_2a": 20, "S_2b": 17, "S_3a": 58, "S_3b": 45, "S_3c": 48,
                          "S_3d": 46, "S_3e": 53, "S_3f": 47, "S_3g": 47, "S_3h": 45}
    expected_terminal = {"K_3a": 19, "K_4a": 49, "K_4b": 57}
    assert set(combining) == set(expected_combining), sorted(combining)
    assert set(terminal) == set(expected_terminal), sorted(terminal)

    for name, expected in expected_combining.items():
        comp = combining[name]["components"]
        assert set(comp) == set(LABELS), (name, sorted(comp))
        total = sum(len(v) for v in comp.values())
        assert total == expected, (name, total, expected)
        combining[name]["parsed_total_words"] = total
        # arity check of every tuple
        for lab in LABELS:
            for t in comp[lab]:
                assert len(t) == combining[name]["arity"], (name, lab, t)
    for name, expected in expected_terminal.items():
        words = terminal[name]["words"]
        assert len(words) == expected, (name, len(words), expected)
        terminal[name]["parsed_total_words"] = len(words)
        for t in words:
            assert len(t) == terminal[name]["arity"], (name, t)

    assert len(exchanges) == 8, exchanges

    data = {
        "source": {
            "arxiv": "2608.30273",
            "title": "Strengthening Recursive Constructions for Zero-Error Shannon Capacity",
            "author": "Ravi Tandon (2026)",
            "url_abs": "https://arxiv.org/abs/2608.30273",
            "url_pdf": "https://arxiv.org/pdf/2608.30273",
            "url_html": "https://arxiv.org/html/2608.30273",
            "pdf_sha256": "34a3fea25dba49705abec26e34a80fcc29adf412d90e6d22fbeee42f4f5bac11",
            "html_sha256": "763578723301d2f5662c9741bcde0bf0e02d60260603276fa8669a7815a02ba2",
            "stripped_text_sha256": "0568b4656b4caf1c06dee2d9f6442b644d99e26b15d751c73cdef2dabe0814de",
            "sections_used": ["2.4.1", "3", "3.1", "4.1", "4.2", "Appendix A", "Appendix B"],
        },
        "label_separation_definition4": {k: sorted(v) for k, v in PERP.items()},
        "combining_rules": combining,
        "terminal_codes": terminal,
        "exchanges_B1": exchanges,
        "formulas": {
            "gao": {
                "a": "(aL-tL)*(aR-tR)+tL*sR+sL*tR",
                "t": "tL*oR+oL*tR",
                "s": "sL*sR",
                "o": "oL*oR+(hL+vL)*(hR+vR)",
                "h": "hL*oR+oL*vR",
                "v": "vL*oR+oL*hR",
            },
            "het": {
                "a": "aLR (unchanged Gao)",
                "t": "tLR (unchanged Gao)",
                "s": "j0*oR + jH*hR + jV*vR",
                "o": "o0*oR + qH*hR + qV*vR",
                "h": "h0*oR + (jV-qV)*vR",
                "v": "v0*oR + (jH-qH)*hR",
            },
            "phi_to_bpz": "(a-t, o, v, h, t, t, t) in order (B,N,A,D,O,H,V)",
            "orientation_reverse": "(a,t,s,o,h,v) -> (a,t,s,o,v,h)",
        },
    }
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=1, sort_keys=True)
    print("wrote", OUT)
    print("combining rule word counts:", {k: v["parsed_total_words"] for k, v in sorted(combining.items())})
    print("terminal code word counts:", {k: v["parsed_total_words"] for k, v in sorted(terminal.items())})
    print("exchanges parsed:", len(exchanges))
    for e in exchanges:
        print("  ", e["remove_encoded"], "->", e["insert_encoded"])


if __name__ == "__main__":
    main()
