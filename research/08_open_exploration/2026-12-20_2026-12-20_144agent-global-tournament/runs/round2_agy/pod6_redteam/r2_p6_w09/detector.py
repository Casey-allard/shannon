#!/opt/homebrew/opt/python@3.15/bin/python3
"""Deterministic keyword + primitive + signature duplicate detector for Buckets 29-31.

Pure Python standard library (zero external dependencies).
Supports direct text scoring, submission-directory scanning (with Python AST
extraction of docstrings, comments, string literals, identifiers, and float
constants), and field-provenance tagging (claim/code vs why_not_closed).
"""
from __future__ import annotations

import argparse
import ast
import json
import re
import tokenize
from io import StringIO
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
DEFAULT_DB = HERE / "bucket_signatures_29_31.json"

_LATEX_REPLACEMENTS: tuple[tuple[str, str], ...] = (
    (r"\\vartheta", "vartheta"),
    (r"\\theta", "theta"),
    (r"\\varphi", "varphi"),
    (r"\\phi", "phi"),
    (r"\\gamma", "gamma"),
    (r"\\alpha", "alpha"),
    (r"\\beta", "beta"),
    (r"\\rho", "rho"),
    (r"\\pi", "pi"),
    (r"\\sigma", "sigma"),
    (r"\\tau", "tau"),
    (r"\\chi", "chi"),
    (r"\\omega", "omega"),
    (r"\\lambda", "lambda"),
    (r"\\kappa", "kappa"),
    (r"\\Delta", "Delta"),
    (r"\\Gamma", "Gamma"),
    (r"\\otimes", " tensor "),
    (r"\\boxtimes", " boxtimes "),
    (r"\\oplus", " oplus "),
    (r"\\cap", " cap "),
    (r"\\cup", " cup "),
    (r"\\subset(?:eq)?", " subset "),
    (r"\\in\b", " in "),
    (r"\\le(?:q)?\b", " <= "),
    (r"\\ge(?:q)?\b", " >= "),
    (r"\\neq?\b", " != "),
    (r"\\times", " x "),
    (r"\\cdot", " * "),
    (r"\\ell", "l"),
    (r"\\operatorname\{([^}]*)\}", r"\1"),
    (r"\\mathrm\{([^}]*)\}", r"\1"),
    (r"\\mathcal\{([^}]*)\}", r"\1"),
    (r"\\mathbb\{([^}]*)\}", r"\1"),
    (r"\\mathbf\{([^}]*)\}", r"\1"),
    (r"\\text\{([^}]*)\}", r"\1"),
    (r"\\bar\{([^}]*)\}", r"bar\1"),
    (r"\\overline\{([^}]*)\}", r"bar\1"),
    (r"\\tilde\{([^}]*)\}", r"tilde\1"),
    (r"\\hat\{([^}]*)\}", r"hat\1"),
    (r"\\frac\{([^}]*)\}\{([^}]*)\}", r"\1/\2"),
    (r"\\tfrac\{([^}]*)\}\{([^}]*)\}", r"\1/\2"),
    (r"\\\|", "||"),
    (r"\\langle", "<"),
    (r"\\rangle", ">"),
    (r"\\succeq", ">="),
    (r"\\preceq", "<="),
    (r"\\gg", ">>"),
    (r"\\ll", "<<"),
    (r"\\to\b", " -> "),
    (r"\\mapsto\b", " -> "),
    (r"\\wr\b", " wr "),
    (r"\\inf\b", " inf "),
    (r"\\sup\b", " sup "),
    (r"\\min\b", " min "),
    (r"\\max\b", " max "),
    (r"\\cos\b", " cos "),
    (r"\\sin\b", " sin "),
    (r"\\log", " log"),
    (r"\\ceil", "ceil"),
    (r"\\lceil", "ceil("),
    (r"\\rceil", ")"),
    (r"\\dots|\\cdots|\\ldots", "..."),
)

_UNICODE_TABLE = str.maketrans(
    {
        "ϑ": "vartheta",
        "θ": "theta",
        "φ": "phi",
        "ϕ": "phi",
        "γ": "gamma",
        "α": "alpha",
        "β": "beta",
        "ρ": "rho",
        "π": "pi",
        "σ": "sigma",
        "τ": "tau",
        "χ": "chi",
        "ω": "omega",
        "λ": "lambda",
        "κ": "kappa",
        "Γ": "Gamma",
        "Δ": "Delta",
        "⊗": " tensor ",
        "⊠": " boxtimes ",
        "⊕": " oplus ",
        "∩": " cap ",
        "∪": " cup ",
        "∈": " in ",
        "≤": "<=",
        "≥": ">=",
        "≠": "!=",
        "×": " x ",
        "−": "-",
        "–": "-",
        "—": "-",
        "ℓ": "l",
        "⟨": "<",
        "⟩": ">",
        "→": " -> ",
        "↦": " -> ",
        "‖": "||",
        "⌈": "ceil(",
        "⌉": ")",
        "₀": "0",
        "₁": "1",
        "₂": "2",
        "₃": "3",
        "₄": "4",
        "₅": "5",
        "₆": "6",
        "₇": "7",
        "₈": "8",
        "₉": "9",
        "⁰": "^0",
        "¹": "^1",
        "²": "^2",
        "³": "^3",
        "⁴": "^4",
        "∅": "emptyset",
        "ℕ": "N",
        "ℤ": "Z",
        "ℚ": "Q",
        "ℝ": "R",
        "ℂ": "C",
        "𝔽": "F",
        "𝕆": "O",
        "…": "...",
    }
)

_COMPILED_LATEX: list[tuple[re.Pattern[str], str]] = [
    (re.compile(pat), repl) for pat, repl in _LATEX_REPLACEMENTS
]


def normalize_text(text: str) -> str:
    """Fold Unicode math symbols and LaTeX commands to deterministic ASCII."""
    out = text.translate(_UNICODE_TABLE)
    for pat, repl in _COMPILED_LATEX:
        out = pat.sub(repl, out)
    # Remove remaining lone dollar signs and collapse whitespace.
    out = out.replace("$", " ")
    out = out.replace("`", " ")
    out = re.sub(r"[ \t\r\f\v]+", " ", out)
    return out.lower()


def load_database(path: Path = DEFAULT_DB) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def compile_database(db: dict[str, Any]) -> list[dict[str, Any]]:
    compiled: list[dict[str, Any]] = []
    for bucket in db["buckets"]:
        entry: dict[str, Any] = {
            "id": int(bucket["id"]),
            "name": bucket["name"],
            "short_name": bucket["short_name"],
            "map_line": int(bucket["map_line"]),
            "related_closed_buckets": list(bucket["related_closed_buckets"]),
            "auto_rejected_family": bucket["auto_rejected_family"],
            "required_rebuttal": bucket["required_rebuttal"],
            "layers": {},
        }
        for layer_key, plural_key in (
            ("keyword", "keyword_patterns"),
            ("primitive", "primitive_patterns"),
            ("signature", "signature_patterns"),
        ):
            entry["layers"][layer_key] = [
                {
                    "id": item["id"],
                    "subfamily": item["subfamily"],
                    "pattern": item["pattern"],
                    "regex": re.compile(item["pattern"], re.IGNORECASE),
                }
                for item in bucket[plural_key]
            ]
        compiled.append(entry)
    return compiled


def classify_bucket(
    total_score: int,
    keyword_hits: int,
    primitive_hits: int,
    signature_hits: int,
) -> str:
    layers_hit = int(keyword_hits > 0) + int(primitive_hits > 0) + int(signature_hits > 0)
    if (
        (total_score >= 4 and layers_hit >= 2)
        or (primitive_hits >= 2)
        or (signature_hits >= 1 and (keyword_hits >= 1 or primitive_hits >= 1))
    ):
        return "CLOSED_DUPLICATE"
    if total_score >= 2 or signature_hits >= 1:
        return "ADJACENT_REVIEW"
    return "CLEAR"


def detect_text(
    text: str,
    compiled_buckets: list[dict[str, Any]],
    weights: dict[str, int] | None = None,
) -> dict[str, Any]:
    w = weights or {"keyword": 1, "primitive": 2, "signature": 3}
    norm = normalize_text(text)
    # Also create a space-separated version for snake_case identifiers where needed.
    norm_spaced = norm.replace("_", " ")
    bucket_reports: list[dict[str, Any]] = []
    for bucket in compiled_buckets:
        layer_hits: dict[str, list[dict[str, str]]] = {
            "keyword": [],
            "primitive": [],
            "signature": [],
        }
        subfamilies: set[str] = set()
        for layer_key in ("keyword", "primitive", "signature"):
            for item in bucket["layers"][layer_key]:
                m = item["regex"].search(norm)
                if m is None and layer_key == "keyword":
                    m = item["regex"].search(norm_spaced)
                if m is not None:
                    layer_hits[layer_key].append(
                        {
                            "id": item["id"],
                            "subfamily": item["subfamily"],
                            "matched": m.group(0)[:120],
                        }
                    )
                    subfamilies.add(item["subfamily"])
        kw_n = len(layer_hits["keyword"])
        pr_n = len(layer_hits["primitive"])
        sg_n = len(layer_hits["signature"])
        score = kw_n * w["keyword"] + pr_n * w["primitive"] + sg_n * w["signature"]
        layers_hit = int(kw_n > 0) + int(pr_n > 0) + int(sg_n > 0)
        verdict = classify_bucket(score, kw_n, pr_n, sg_n)
        bucket_reports.append(
            {
                "bucket_id": bucket["id"],
                "short_name": bucket["short_name"],
                "verdict": verdict,
                "score": score,
                "distinct_layers": layers_hit,
                "counts": {
                    "keyword": kw_n,
                    "primitive": pr_n,
                    "signature": sg_n,
                },
                "subfamilies": sorted(subfamilies),
                "matches": layer_hits,
            }
        )

    ranked = sorted(
        bucket_reports,
        key=lambda r: (
            {"CLOSED_DUPLICATE": 2, "ADJACENT_REVIEW": 1, "CLEAR": 0}[r["verdict"]],
            r["score"],
            r["distinct_layers"],
            -r["bucket_id"],
        ),
        reverse=True,
    )
    flagged = [r["bucket_id"] for r in ranked if r["verdict"] == "CLOSED_DUPLICATE"]
    review = [r["bucket_id"] for r in ranked if r["verdict"] == "ADJACENT_REVIEW"]
    top = ranked[0] if ranked else None
    overall = (
        "CLOSED_DUPLICATE"
        if flagged
        else ("ADJACENT_REVIEW" if review else "CLEAR")
    )
    return {
        "overall_verdict": overall,
        "primary_bucket": top["bucket_id"] if top and top["score"] > 0 else None,
        "duplicate_buckets": sorted(flagged),
        "review_buckets": sorted(review),
        "buckets": {str(r["bucket_id"]): r for r in bucket_reports},
    }


def extract_python_text(py_path: Path, max_bytes: int = 200_000) -> str:
    """Extract docstrings, comments, string literals, identifiers, and numeric literals."""
    raw = py_path.read_text(encoding="utf-8", errors="replace")[:max_bytes]
    parts: list[str] = [py_path.stem]
    try:
        tree = ast.parse(raw, filename=str(py_path))
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                parts.append(node.name)
            elif isinstance(node, ast.Name):
                parts.append(node.id)
            elif isinstance(node, ast.Attribute):
                parts.append(node.attr)
            elif isinstance(node, ast.Constant):
                if isinstance(node.value, str):
                    parts.append(node.value[:500])
                elif isinstance(node.value, (int, float)) and not isinstance(node.value, bool):
                    parts.append(repr(node.value))
    except SyntaxError:
        parts.append(raw)
    try:
        for tok in tokenize.generate_tokens(StringIO(raw).readline):
            if tok.type == tokenize.COMMENT:
                parts.append(tok.string)
    except (tokenize.TokenError, IndentationError):
        pass
    return "\n".join(parts)


def detect_submission_dir(
    sub_dir: Path,
    compiled_buckets: list[dict[str, Any]],
    weights: dict[str, int] | None = None,
    include_python: bool = True,
) -> dict[str, Any]:
    """Scan submission.json, manifest.json (if any), README.md, and .py files."""
    sections: dict[str, str] = {}
    claim_parts: list[str] = []
    rebuttal_parts: list[str] = []

    sub_json_path = sub_dir / "submission.json"
    if sub_json_path.is_file():
        data = json.loads(sub_json_path.read_text(encoding="utf-8"))
        for key in ("agent", "subteam", "claim", "falsifier"):
            val = data.get(key)
            if isinstance(val, str):
                claim_parts.append(val)
        cbc = data.get("closed_bucket_check") or {}
        wn = cbc.get("why_not_closed")
        if isinstance(wn, str):
            rebuttal_parts.append(wn)
        sections["submission_json"] = "\n".join(claim_parts + rebuttal_parts)

    manifest_path = sub_dir / "manifest.json"
    if manifest_path.is_file():
        mdata = json.loads(manifest_path.read_text(encoding="utf-8"))
        m_parts: list[str] = []
        for key in ("id", "name", "claim", "definitions"):
            val = mdata.get(key)
            if isinstance(val, str):
                m_parts.append(val)
                claim_parts.append(val)
        nov = mdata.get("novelty") or {}
        wnb = nov.get("why_not_any_closed_bucket")
        if isinstance(wnb, str):
            m_parts.append(wnb)
            rebuttal_parts.append(wnb)
        sections["manifest_json"] = "\n".join(m_parts)

    readme_path = sub_dir / "README.md"
    if readme_path.is_file():
        sections["README.md"] = readme_path.read_text(encoding="utf-8", errors="replace")

    if include_python:
        py_texts: list[str] = []
        for py_path in sorted(sub_dir.glob("*.py")):
            py_texts.append(extract_python_text(py_path))
        if py_texts:
            sections["python_ast"] = "\n".join(py_texts)

    combined = "\n\n".join(sections.values())
    res = detect_text(combined, compiled_buckets, weights=weights)
    claim_only = detect_text("\n".join(claim_parts), compiled_buckets, weights=weights)
    py_only = (
        detect_text(sections["python_ast"], compiled_buckets, weights=weights)
        if "python_ast" in sections
        else None
    )
    res["dir"] = str(sub_dir)
    res["sources_scanned"] = sorted(sections.keys())
    res["claim_only_primary"] = claim_only["primary_bucket"]
    res["claim_only_duplicates"] = claim_only["duplicate_buckets"]
    res["python_ast_duplicates"] = py_only["duplicate_buckets"] if py_only else []
    res["provenance_note"] = (
        "rebuttal_only_warning"
        if res["duplicate_buckets"] and not claim_only["duplicate_buckets"] and not (py_only and py_only["duplicate_buckets"])
        else "claim_or_code_corroborated"
        if res["duplicate_buckets"]
        else "none"
    )
    return res


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Buckets 29-31 deterministic duplicate detector")
    parser.add_argument("--db", type=Path, default=DEFAULT_DB, help="Signature DB JSON path")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--text", type=str, help="Inline text to scan")
    group.add_argument("--submission-dir", type=Path, help="Submission directory to scan")
    parser.add_argument("--no-python", action="store_true", help="Skip .py AST extraction")
    args = parser.parse_args(argv)

    db = load_database(args.db)
    compiled = compile_database(db)
    weights = db.get("scoring_weights")
    if args.text is not None:
        report = detect_text(args.text, compiled, weights=weights)
    else:
        report = detect_submission_dir(
            args.submission_dir,
            compiled,
            weights=weights,
            include_python=not args.no_python,
        )
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
