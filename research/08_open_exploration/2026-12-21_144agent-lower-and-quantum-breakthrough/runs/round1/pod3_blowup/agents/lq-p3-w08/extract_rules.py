#!/usr/bin/env python3
"""Extract the BPZ combining rules and terminal codes from Appendix A of
Tandon, "Strengthening Recursive Constructions for Zero-Error Shannon
Capacity", arXiv:2608.30273v1.

Output: bpz_rules.json in the directory of this script.

Only tables explicitly present in Appendix A are transcribed.  The HTML paper
is converted to text with the Python standard library (no external tools).
"""
from __future__ import annotations

import hashlib
import html
import json
import os
import re
import urllib.request
from html.parser import HTMLParser
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER_URL = "https://arxiv.org/html/2608.30273v1"
HTML_PATH = Path("/tmp/tandon.html")
TEXT_PATH = Path("/tmp/tandon.txt")

LABELS = ["B", "N", "A", "D", "O", "H", "V"]
# Definition 4 of the paper: for each label, the labels separated from it.
SEPARATION = {
    "B": ["O", "H", "V"],
    "N": ["A", "D", "O", "H", "V"],
    "A": ["N", "D", "H"],
    "D": ["N", "A", "V"],
    "O": ["B", "N"],
    "H": ["B", "N", "A"],
    "V": ["B", "N", "D"],
}
EXPECTED_COUNTS = {
    "S2a": 20,
    "S2b": 17,
    "S3a": 58,
    "S3b": 45,
    "S3c": 48,
    "S3d": 46,
    "S3e": 53,
    "S3f": 47,
    "S3g": 47,
    "S3h": 45,
    "K3a": 19,
    "K4a": 49,
    "K4b": 57,
}


class TextExtractor(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.out = []
        self.skip = 0

    def handle_starttag(self, tag, attrs):
        if tag in ("script", "style"):
            self.skip += 1
        if tag in ("p", "div", "br", "li", "tr", "h1", "h2", "h3", "h4",
                   "h5", "h6", "table", "section", "article"):
            self.out.append("\n")
        if tag in ("td", "th"):
            self.out.append(" | ")
        if tag == "math":
            if "alttext" in dict(attrs):
                self.out.append("$" + dict(attrs)["alttext"] + "$")

    def handle_endtag(self, tag):
        if tag in ("script", "style"):
            self.skip = max(0, self.skip - 1)
        if tag in ("p", "div", "li", "tr", "h1", "h2", "h3", "h4",
                   "h5", "h6", "table", "section", "article"):
            self.out.append("\n")

    def handle_data(self, data):
        if not self.skip:
            self.out.append(data)


def strip_html(src: str) -> str:
    parser = TextExtractor()
    parser.feed(src)
    text = html.unescape("".join(parser.out))
    text = re.sub(r"[ \t]+", " ", text)
    text = re.sub(r"\n[ \t]*\n+", "\n\n", text)
    return text


def ensure_text() -> tuple[str, str, str]:
    """Return (text, html_sha256, text_sha256), fetching only if missing."""
    html_sha = "not-present"
    text_sha = "not-present"
    if HTML_PATH.exists():
        with HTML_PATH.open("rb") as f:
            html_sha = hashlib.sha256(f.read()).hexdigest()
    elif not TEXT_PATH.exists():
        with urllib.request.urlopen(PAPER_URL, timeout=60) as resp:
            raw = resp.read()
        HTML_PATH.write_bytes(raw)
        html_sha = hashlib.sha256(raw).hexdigest()
    if TEXT_PATH.exists():
        with TEXT_PATH.open("r", encoding="utf-8") as f:
            text = f.read()
    else:
        with HTML_PATH.open("r", encoding="utf-8", errors="replace") as f:
            text = strip_html(f.read())
        TEXT_PATH.write_text(text, encoding="utf-8")
    with TEXT_PATH.open("rb") as f:
        text_sha = hashlib.sha256(f.read()).hexdigest()
    return text, html_sha, text_sha


def tuples_from_math(text: str) -> list[tuple[str, ...]]:
    """Extract ordered label tuples from LaTeX math spans.

    A tuple such as $(B,B)$ or $(B,H,A)$ appears inside a $...$ span; the
    rendered duplicate notation outside $...$ is ignored.
    """
    out: list[tuple[str, ...]] = []
    for span in re.findall(r"\$([^$]*)\$", text):
        for m in re.finditer(r"\(([A-Z](?:,[A-Z])+)\)", span):
            out.append(tuple(m.group(1).split(",")))
    return out


def main() -> None:
    text, html_sha, text_sha = ensure_text()
    a = text.index("Appendix A BPZ Combining Rules and Terminal Codes")
    b = text.index("Appendix B Finite Certificates and Exact Arithmetic")
    sec = text[a:b]

    heading_re = re.compile(
        r"A\.\d(?:\.\d)? The (rule|terminal code) "
        r"\$([A-Za-z0-9_{}]+)\$[^\n]*?\((\d+) words\)"
    )
    headings = []
    for m in heading_re.finditer(sec):
        name = m.group(2).replace("S_{", "S").replace("K_{", "K").replace("}", "")
        headings.append((m.start(), m.group(1), name, int(m.group(3))))
    assert len(headings) == 13, [h[:3] for h in headings]

    rules = {}
    terminal_codes = {}
    errors = []
    for i, (start, kind, name, nwords) in enumerate(headings):
        end = headings[i + 1][0] if i + 1 < len(headings) else len(sec)
        body = sec[start:end]
        if kind == "rule":
            markers = [
                (m.start(), m.group(1), m.end())
                for m in re.finditer(
                    r"\$T_\{([A-Z])\}\^\{\([A-Za-z0-9]+\)\}\$", body
                )
            ]
            if [m[1] for m in markers] != LABELS:
                errors.append(("label_order", name, [m[1] for m in markers]))
            components = {}
            for j, (_st, lab, en) in enumerate(markers):
                e = markers[j + 1][0] if j + 1 < len(markers) else len(body)
                components[lab] = [list(t) for t in tuples_from_math(body[en:e])]
            total = sum(len(v) for v in components.values())
            arities = {len(t) for v in components.values() for t in v}
            if total != nwords or total != EXPECTED_COUNTS[name]:
                errors.append(("count", name, total, nwords, EXPECTED_COUNTS[name]))
            if len(arities) != 1:
                errors.append(("arity", name, sorted(arities)))
            arity = next(iter(arities)) if arities else None
            rules[name] = {
                "arity": arity,
                "total_words": total,
                "components": components,
            }
        else:
            words = [list(t) for t in tuples_from_math(body)]
            arities = {len(t) for t in words}
            if len(words) != nwords or len(words) != EXPECTED_COUNTS[name]:
                errors.append(("count", name, len(words), nwords,
                               EXPECTED_COUNTS[name]))
            if len(arities) != 1:
                errors.append(("arity", name, sorted(arities)))
            arity = next(iter(arities)) if arities else None
            terminal_codes[name] = {
                "arity": arity,
                "total_words": len(words),
                "words": words,
            }

    if errors:
        raise SystemExit(f"Extraction errors: {errors}")

    payload = {
        "meta": {
            "title": "Strengthening Recursive Constructions for Zero-Error Shannon Capacity",
            "author": "Ravi Tandon",
            "arxiv": "2608.30273v1",
            "source_url": PAPER_URL,
            "source_section": "Appendix A (BPZ Combining Rules and Terminal Codes), Sections A.1-A.3",
            "paper_text_sha256": text_sha,
            "paper_html_sha256": html_sha,
            "labels": LABELS,
            "label_order_for_cardinality_vector": LABELS,
            "separation": SEPARATION,
            "expected_word_counts": EXPECTED_COUNTS,
            "transcription_note": (
                "Transcribed from the paper text, which states it transcribes "
                "ShannonBounds/Substitutions.lean and TerminalCodes.lean at "
                "commit aa21eeb12b75b0413d3fa9fb4208b5d0bf2c4d65 of the BPZ "
                "Lean repository.  Tuple order is preserved exactly as listed."
            ),
            "extracted_by": "lq-p3-w08",
        },
        "combining_rules": rules,
        "terminal_codes": terminal_codes,
    }
    out = HERE / "bpz_rules.json"
    with out.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=1)
        f.write("\n")
    print("wrote", out)
    print("combining_rules:", {k: v["total_words"] for k, v in rules.items()})
    print("terminal_codes:", {k: v["total_words"] for k, v in terminal_codes.items()})


if __name__ == "__main__":
    main()
