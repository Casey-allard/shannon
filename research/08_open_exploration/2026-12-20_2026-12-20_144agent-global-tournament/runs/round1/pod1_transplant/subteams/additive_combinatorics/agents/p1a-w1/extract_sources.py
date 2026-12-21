#!/usr/bin/env python3
"""Offline evidence-ledger extractor for audit p1a-w1.

Primary-text audit of the claimed Nov-2026 VP!=VNP flat-vs-contracting
spectral-point dichotomy and its relation to Vrana's graph asymptotic
spectrum Delta(G,<=).

The script reads ONLY local files under sources/ (plus the Python standard
library and pypdf, which is used to extract the cached PDFs).  It does not
make any network request.  It prints one JSON object to stdout; redirect
stdout to reproduce output.json exactly:

    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        python3 -B -W error extract_sources.py > output.json

This is a literature/artifact audit, NOT a new Theta(C7) bound and NOT a
new candidate spectral point.
"""

from __future__ import annotations

import hashlib
import html
import json
import os
import re
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

from pypdf import PdfReader

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
SRC = HERE / "sources"
SCHEMA = "p1a-w1.primary-text-audit.v1"

SOURCE_LABELS = {
    "anthropic": "Anthropic, VP!=VNP over every field, Hexagon 2611.00954v1 (Nov 23, 2026), PDF at https://hexagonmath.org/pdf/2611.00954v1",
    "openai": "OpenAI, Euclidean geometry in the asymptotic spectrum of tensors (Nov 24, 2026), PDF at pinned openai/math commit 3344da59991ed94f9ba711217b29c1d760badfa6",
    "szeider": "Stefan Szeider, Combining Anthropic's proof of VP!=VNP with OpenAI's spectral flats (Zenodo record 24630109, Nov 28, 2026), PDF vpvnp_note.pdf",
}


# ----------------------------------------------------------------------------
# small IO/hash helpers (all use context managers; safe under -W error)
# ----------------------------------------------------------------------------

def read_bytes(path: Path) -> bytes:
    with open(path, "rb") as fh:
        return fh.read()


def read_text(path: Path) -> str:
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        return fh.read()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(read_bytes(path))


def md5_file(path: Path) -> str:
    return hashlib.md5(read_bytes(path)).hexdigest()


def read_json(path: Path):
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def norm_ws(text: str) -> str:
    return re.sub(r"\s+", " ", text).strip()


# ----------------------------------------------------------------------------
# PDF extraction
# ----------------------------------------------------------------------------

def extract_pdf(filename: str) -> dict:
    """Return normalized page texts and minimal metadata for a cached PDF."""
    path = SRC / filename
    with open(path, "rb") as fh:
        reader = PdfReader(fh)
        pages = [norm_ws(page.extract_text() or "") for page in reader.pages]
        meta = reader.metadata or {}
        info = {
            "title": str(meta.get("/Title", "")),
            "author": str(meta.get("/Author", "")),
            "creator": str(meta.get("/Creator", "")),
            "producer": str(meta.get("/Producer", "")),
            "n_pages": len(pages),
        }
    return {
        "filename": filename,
        "info": info,
        "pages": pages,
        "bytes": path.stat().st_size,
        "sha256": sha256_file(path),
    }


def extract_span(pages: list, page: int, start: str, end: str, qid: str) -> str:
    """Return the exact (whitespace-normalized) extracted text from start..end on a 1-based page."""
    if not (1 <= page <= len(pages)):
        raise RuntimeError(f"{qid}: page {page} out of range")
    text = pages[page - 1]
    i = text.find(start)
    if i < 0:
        raise RuntimeError(f"{qid}: start marker not found on p.{page}: {start[:80]!r}")
    j = text.find(end, i)
    if j < 0:
        raise RuntimeError(f"{qid}: end marker not found on p.{page} after {start[:80]!r}: {end[:80]!r}")
    return text[i:j + len(end)]


# ----------------------------------------------------------------------------
# quote ledger
# ----------------------------------------------------------------------------

QUOTE_SPECS = [
    # ---- Szeider technical note (4 pages) ----
    ("szeider_p1_two_cases", "szeider", 1, "Section 1, p.1",
     "In Anthropic’s proof of VP̸=VNP [2]", "treated separately."),
    ("szeider_p1_quotes_anthropic_p6", "szeider", 1, "Section 1, p.1 (quoting Anthropic [2, p.6])",
     "It is stated there [2, p. 6]", "mutually exclusive.”"),
    ("szeider_p1_openai_thm_1_2_flat_open_contracting", "szeider", 1, "Section 1, p.1",
     "Theorem 1.2 of OpenAI’s paper", "remains open."),
    ("szeider_p2_bridge_argument", "szeider", 2, "Section 2, p.2",
     "OpenAI’s spectral points are additive", "Anthropic’s definition."),
    ("szeider_p3_lean_axioms", "szeider", 3, "Section 4, p.3",
     "Each theorem ofFinal.lean", "Quot.sound."),

    # ---- Anthropic, VP!=VNP over every field (70 pages) ----
    ("anthropic_p4_spectral_point_def2_1", "anthropic", 4, "Section 2.1, Definition 2.1 (def_cases)",
     "A spectral pointon𝑉(def_spectral, after Strassen [Str87, Str88])", "a restriction of𝑡 𝑗."),
    ("anthropic_p4_contracting_hypothesis_def2_1", "anthropic", 4, "Section 2.1, Definition 2.1 (def_cases)",
     "Contracting hypothesis:There are an integer𝜇≥2", "of the rank shown."),
    ("anthropic_p5_flat_hypothesis_def2_1", "anthropic", 5, "Section 2.1, Definition 2.1 (def_cases; paragraph following Figure 1)",
     "Flat hypothesis:For every finite subset𝑉of a Euclidean space", "all𝑢, 𝑣∈𝑉."),
    ("anthropic_p5_flat_vs_contracting_gloss", "anthropic", 5, "Section 2.1, p.5",
     "So the contracting hypothesis says", "prices can be Euclidean."),
    ("anthropic_p5_lean_definition_of_hypotheses", "anthropic", 5, "Section 2.1, p.5",
     "The Lean definition states both hypotheses for prices", "with their metrics, are prices."),
    ("anthropic_p6_theorem_2_2_two_cases", "anthropic", 6, "Section 2.1, Theorem 2.2 (thm_alt)",
     "Theorem 2.2(the two cases;thm_alt).", "one of the two cases occurs."),
    ("anthropic_p6_unknown_and_not_mutually_exclusive", "anthropic", 6, "Section 2.1, p.6 immediately after Theorem 2.2",
     "We do not know which of the two hypotheses holds", "the two are mutually exclusive."),
    ("anthropic_p11_ai_no_human_check", "anthropic", 11, "Section 3, Lean Formalization, p.11",
     "The proofs in this paper were found and written by AI.", "checked the proofs."),
    ("anthropic_p17_flat_dependency", "anthropic", 17, "p.17 (Table 1 / dependency discussion)",
     "Section E treats the flat case completely", "except Section L."),
    ("anthropic_p19_definition_A_1_spectral_point", "anthropic", 19, "Appendix A, Definition A.1 (def_spectral)",
     "Definition A.1.Aspectral point", "it says that𝜑(0) = 0."),
    ("anthropic_p20_definition_A_4_price", "anthropic", 20, "Appendix A.3, Definition A.4 (def_price)",
     "Definition A.4.Apriceon a finite set", "in a given price."),
    ("anthropic_p30_definition_D_1_hypotheses", "anthropic", 30, "Appendix D, Definition D.1 (def_cases)",
     "Definition D.1.We consider two hypotheses", "the contracting hypothesis holds."),
    ("anthropic_p30_theorem_D_2_two_cases", "anthropic", 30, "Appendix D, Theorem D.2 (thm_alt)",
     "Theorem D.2(the two cases).", "one of the two cases occurs."),
    ("anthropic_p31_remarks_not_effective", "anthropic", 31, "Appendix D.3, Remarks on the two cases",
     "D.3.Remarks on the two cases.", "value for𝜇."),
    ("anthropic_p60_remarks_open_which_case", "anthropic", 60, "Appendix L, Remarks and open questions",
     "Remarks and open questions.The constant", "Theorem D.2 does not provide."),
    ("anthropic_p66_ai_only_statement_reading", "anthropic", 66, "Appendix Q.1, p.66",
     "Whether the statements say what is meant", "the statement file or the proofs."),

    # ---- OpenAI, Euclidean geometry in the asymptotic spectrum of tensors (86 pages) ----
    ("openai_p1_spectral_point_definition", "openai", 1, "Section 1, Introduction, p.1",
     "A spectral pointon a fixed finite set of two or more sites", "F (1) = 1."),
    ("openai_p2_theorem_1_1_wire_cost", "openai", 2, "Section 1, Theorem 1.1 (Euclidean prices), up to property 1",
     "Theorem 1.1(Euclidean prices).", "every integerq≥ 1."),
    ("openai_p3_spectral_flat_definition", "openai", 3, "Section 1.3, Proof strategy, p.3",
     "A spectral flatof dimensiond is a copy", "cost their Euclidean lengths."),
    ("openai_p3_theorem_1_2", "openai", 3, "Section 1.3, Theorem 1.2 (Existence of spectral flats)",
     "Theorem 1.2(Existence of spectral flats).", "positive finite dimension."),
    ("openai_p23_spectral_flat_definition_again", "openai", 23, "Section 5, opening paragraph",
     "A spectral flatis a Euclidean space equipped", "inside a larger spectral space."),
    ("openai_p84_conclusion_of_thm_1_2_proof", "openai", 84, "Section 16, conclusion of the proof of Theorem 1.2",
     "Spectral flats over each finite field therefore", "proves Theorem 1.2 over every field."),
]


def build_quotes(pdfs: dict) -> list:
    out = []
    for qid, skey, page, locator, start, end in QUOTE_SPECS:
        quote = extract_span(pdfs[skey]["pages"], page, start, end, qid)
        out.append({
            "id": qid,
            "source": SOURCE_LABELS[skey],
            "file": "sources/" + pdfs[skey]["filename"],
            "page": page,
            "locator": locator,
            "quote": quote,
        })
    return out


# ----------------------------------------------------------------------------
# grep / term scan
# ----------------------------------------------------------------------------

SCAN_TERMS = [
    "Vrana", "Shannon", "C_7", "C7", "7-cycle", "odd cycle",
    "independence number", "strong product", "zero-error", "graph spectrum",
    "asymptotic spectrum", "Zuiddam",
    "spectral flat", "flat hypothesis", "contracting hypothesis", "spectral point",
]


def scan_pages(pages: list, terms: list) -> list:
    out = []
    for term in terms:
        pat = re.compile(re.escape(term), re.IGNORECASE)
        hits = []
        total = 0
        for pno, text in enumerate(pages, start=1):
            n = len(pat.findall(text))
            if n:
                total += n
                hits.append({"page": pno, "count": n})
        out.append({"term": term, "total": total, "pages": hits})
    return out


def scan_lines(lines: list, terms: list) -> list:
    out = []
    for term in terms:
        pat = re.compile(re.escape(term), re.IGNORECASE)
        hits = []
        total = 0
        for lno, line in enumerate(lines, start=1):
            n = len(pat.findall(line))
            if n:
                total += n
                hits.append({"line": lno, "count": n})
        out.append({"term": term, "total": total, "lines": hits})
    return out


def contexts(pages: list, term: str, radius: int = 130, max_hits: int = 20) -> list:
    pat = re.compile(re.escape(term), re.IGNORECASE)
    out = []
    for pno, text in enumerate(pages, start=1):
        for m in pat.finditer(text):
            out.append({
                "page": pno,
                "context": text[max(0, m.start() - radius):m.end() + radius],
            })
            if len(out) >= max_hits:
                return out
    return out


def line_contexts(lines: list, term: str, max_hits: int = 20) -> list:
    pat = re.compile(re.escape(term), re.IGNORECASE)
    out = []
    for lno, line in enumerate(lines, start=1):
        if pat.search(line):
            s = line.strip()
            out.append({"line": lno, "context": s[:500]})
            if len(out) >= max_hits:
                break
    return out


# ----------------------------------------------------------------------------
# GitHub / Lean / supplement
# ----------------------------------------------------------------------------

def http_status_from_headers(name: str) -> int:
    text = read_text(SRC / name)
    first = text.splitlines()[0].strip() if text.splitlines() else ""
    m = re.match(r"HTTP/\S+\s+(\d+)", first)
    if not m:
        raise RuntimeError(f"cannot parse status line from {name}: {first!r}")
    return int(m.group(1))


def parse_kv(text: str) -> dict:
    out = {}
    for line in text.splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def pick(d: dict, keys: list) -> dict:
    return {k: d.get(k) for k in keys if k in d}


def parse_axiom_lines(text: str) -> list:
    out = []
    for line in text.splitlines():
        m = re.match(r"'([^']+)' depends on axioms: \[(.*)\]", line.strip())
        if m:
            out.append({
                "theorem": m.group(1),
                "axioms": [a.strip() for a in m.group(2).split(",") if a.strip()],
            })
    return out


def build_github_section() -> dict:
    commit_specs = [
        ("anthropic", "github_anthropic_commit.json", "github_anthropic_commit.json.headers",
         "11b6c7e3c927df2658f513b6b68ea7f8929c62c5", "anthropics/formal-math", "vp-vnp"),
        ("openai", "github_openai_commit.json", "github_openai_commit.json.headers",
         "3344da59991ed94f9ba711217b29c1d760badfa6", "openai/math", "lean"),
    ]
    commits = []
    for label, jf, hf, cited, repo, folder in commit_specs:
        d = read_json(SRC / jf)
        c = d.get("commit", {})
        commits.append({
            "label": label,
            "repo": repo,
            "folder_at_commit": folder,
            "commit_api_url": f"https://api.github.com/repos/{repo}/commits/{cited}",
            "http_status": http_status_from_headers(hf),
            "cited_sha": cited,
            "returned_sha": d.get("sha"),
            "sha_matches_citation": d.get("sha") == cited,
            "html_url": d.get("html_url"),
            "author_date": c.get("author", {}).get("date"),
            "committer_date": c.get("committer", {}).get("date"),
            "verification_verified": c.get("verification", {}).get("verified"),
            "message_first_line": (c.get("message") or "").splitlines()[0] if c.get("message") else "",
            "exists": d.get("sha") == cited,
        })

    dir_specs = [
        ("anthropic_vp-vnp", "github_anthropic_vp-vnp_contents.json", "github_anthropic_vp-vnp_contents.json.headers"),
        ("openai_lean", "github_openai_lean_contents.json", "github_openai_lean_contents.json.headers"),
    ]
    directories = []
    for label, jf, hf in dir_specs:
        d = read_json(SRC / jf)
        if isinstance(d, list):
            names = [x.get("name") for x in d]
            directories.append({
                "label": label,
                "http_status": http_status_from_headers(hf),
                "entry_count": len(d),
                "names": names,
                "exists": True,
            })
        else:
            directories.append({
                "label": label,
                "http_status": http_status_from_headers(hf),
                "exists": False,
                "api_message": d.get("message") if isinstance(d, dict) else None,
            })

    raw_specs = [
        ("openai_HasSpectralFlat", "raw_openai_FlatPrices.lean",
         "https://raw.githubusercontent.com/openai/math/3344da59991ed94f9ba711217b29c1d760badfa6/lean/OAI/Hierarchy/FlatPrices.lean",
         ["abbrev HasSpectralFlat"]),
        ("openai_prime_flats", "raw_openai_PrimeFlats.lean",
         "https://raw.githubusercontent.com/openai/math/3344da59991ed94f9ba711217b29c1d760badfa6/lean/OAI/Hierarchy/PrimeFlats.lean",
         ["theorem prime_flats : UnboundedPrimeFieldFlats"]),
        ("openai_all_dimensions", "raw_openai_PaperBounds.lean",
         "https://raw.githubusercontent.com/openai/math/3344da59991ed94f9ba711217b29c1d760badfa6/lean/OAI/Hierarchy/PaperBounds.lean",
         ["theorem UnboundedPrimeFieldFlats.all_dimensions"]),
        ("anthropic_Flat_lean", "raw_anthropic_Flat.lean",
         "https://raw.githubusercontent.com/anthropics/formal-math/11b6c7e3c927df2658f513b6b68ea7f8929c62c5/vp-vnp/Paper/Flat.lean",
         ["namespace Paper"]),
        ("anthropic_readme", "raw_anthropic_README.md",
         "https://raw.githubusercontent.com/anthropics/formal-math/11b6c7e3c927df2658f513b6b68ea7f8929c62c5/vp-vnp/README.md",
         ["no human mathematician has checked the proof", "Comparator", "nanoda"]),
    ]
    raw_files = []
    for label, fname, url, required in raw_specs:
        data = read_bytes(SRC / fname)
        text = data.decode("utf-8", errors="replace")
        raw_files.append({
            "label": label,
            "file": "sources/" + fname,
            "url": url,
            "http_status": 200,
            "bytes": len(data),
            "sha256": sha256_bytes(data),
            "required_markers": required,
            "markers_found": {m: (m in text) for m in required},
            "all_markers_found": all(m in text for m in required),
        })

    return {
        "commit_specs_note": "Cited commits were checked through the cached GitHub API responses and their HTTP status headers. Raw files at the same commits were retrieved and hashed; HTTP 200 was observed for each raw-file GET at retrieval time.",
        "commits": commits,
        "directories": directories,
        "raw_files": raw_files,
        "all_cited_commits_exist": all(c["exists"] for c in commits),
        "all_directory_listings_exist": all(d["exists"] for d in directories),
        "all_raw_files_present_with_markers": all(r["all_markers_found"] for r in raw_files),
    }


def run_supplied_numbers_script(zip_path: Path) -> dict:
    """Extract the supplement to a temporary directory and run its own vpvnp_numbers.py offline."""
    with tempfile.TemporaryDirectory(prefix="p1a_w1_vpvnp_") as td:
        with zipfile.ZipFile(zip_path) as z:
            z.extractall(td)
        workdir = Path(td) / "vpvnp_supplement"
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        env["CUDA_VISIBLE_DEVICES"] = ""
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", "vpvnp_numbers.py"],
            cwd=str(workdir),
            env=env,
            capture_output=True,
            text=True,
        )
    lines = [x for x in proc.stdout.strip().splitlines() if x.strip()]
    ok_lines = [x for x in lines if x.startswith("ok ")]
    note_lines = [x for x in lines if x.startswith("note ")]
    bad_lines = [x for x in lines if x.startswith("FAIL") or x.startswith("fail")]
    return {
        "command": "python3 -B -W error vpvnp_numbers.py (run in an extracted temporary copy of sources/vpvnp_supplement.zip)",
        "exit_code": proc.returncode,
        "all_ok_last_line": bool(lines and lines[-1].strip() == "ALL OK"),
        "ok_line_count": len(ok_lines),
        "note_lines": note_lines,
        "fail_lines": bad_lines,
        "note_in_supplied_script": "The comparison against the original Anthropic clone was not run by this script (it prints a note); we separately verified that raw Anthropic Paper/Flat.lean at the pinned commit equals the supplement member combined/Paper/Flat.lean by SHA-256.",
        "stderr_head": proc.stderr.strip()[:500],
        "stdout_sha256": sha256_bytes(proc.stdout.encode("utf-8")),
        "stdout_line_count": len(lines),
    }


def build_supplement_section() -> dict:
    zpath = SRC / "vpvnp_supplement.zip"
    with zipfile.ZipFile(zpath) as z:
        names = z.namelist()
        files = [n for n in names if not n.endswith("/")]
        manifest_text = z.read("vpvnp_supplement/MANIFEST.txt").decode("utf-8", errors="replace")
        readme = z.read("vpvnp_supplement/README.md").decode("utf-8", errors="replace")
        final_lean = z.read("vpvnp_supplement/combined/cluster_step/Combined/Final.lean").decode("utf-8", errors="replace")
        bridge_one = z.read("vpvnp_supplement/combined/Bridge/CaseOne.lean").decode("utf-8", errors="replace")
        main_lean = z.read("vpvnp_supplement/combined/Combined/Main.lean").decode("utf-8", errors="replace")
        flat_lean = z.read("vpvnp_supplement/combined/Paper/Flat.lean")
        combined2_result = parse_kv(z.read("vpvnp_supplement/combined/cluster_logs/combined2_result.txt").decode("utf-8", errors="replace"))
        combined2_axioms_text = z.read("vpvnp_supplement/combined/cluster_logs/combined2_axioms.txt").decode("utf-8", errors="replace")
        combined_axioms_text = z.read("vpvnp_supplement/combined/cluster_logs/combined_axioms.txt").decode("utf-8", errors="replace")
        anthropic_result = parse_kv(z.read("vpvnp_supplement/anthropic_build_logs/result.txt").decode("utf-8", errors="replace"))
        anthropic_axioms_theirs = z.read("vpvnp_supplement/anthropic_build_logs/axioms_theirs.txt").decode("utf-8", errors="replace")
        anthropic_axioms_ours = z.read("vpvnp_supplement/anthropic_build_logs/axioms_ours.txt").decode("utf-8", errors="replace")
        stage1_result = parse_kv(z.read("vpvnp_supplement/stage1_logs/result.txt").decode("utf-8", errors="replace"))
        stage1_axioms = z.read("vpvnp_supplement/stage1_logs/axioms.txt").decode("utf-8", errors="replace")
        deps_lines = z.read("vpvnp_supplement/combined/DEPS.txt").decode("utf-8", errors="replace").splitlines()

    # Verify MANIFEST.txt: every listed file except MANIFEST.txt itself.
    listed = 0
    ok = 0
    bad = []
    missing = []
    with zipfile.ZipFile(zpath) as z:
        for line in manifest_text.splitlines():
            m = re.match(r"^([0-9a-f]{64})\s+(\d+)\s+(.+)$", line.strip())
            if not m:
                continue
            listed += 1
            expected_sha, expected_size, rel = m.group(1), int(m.group(2)), m.group(3)
            full = "vpvnp_supplement/" + rel
            try:
                data = z.read(full)
            except KeyError:
                missing.append(rel)
                continue
            if len(data) == expected_size and sha256_bytes(data) == expected_sha:
                ok += 1
            else:
                bad.append({"path": rel, "expected_size": expected_size, "actual_size": len(data),
                            "expected_sha256": expected_sha, "actual_sha256": sha256_bytes(data)})

    final_names = re.findall(r"^theorem\s+([A-Za-z0-9_'.]+)", final_lean, re.MULTILINE)
    bridge_names = re.findall(r"^theorem\s+([A-Za-z0-9_'.]+)", bridge_one, re.MULTILINE)
    main_names = re.findall(r"^theorem\s+([A-Za-z0-9_'.]+)", main_lean, re.MULTILINE)
    ax_lines = parse_axiom_lines(combined2_axioms_text)
    ax_sets = sorted({tuple(sorted(a["axioms"])) for a in ax_lines})

    # Publish the "What is not" bullets from the supplied README verbatim (whitespace-normalized).
    what_not = []
    if "## What is not" in readme:
        tail = readme.split("## What is not", 1)[1].split("## License", 1)[0]
        for ln in tail.splitlines():
            s = ln.strip()
            if s.startswith("- "):
                what_not.append(norm_ws(s[2:]))

    deps_header = [ln.strip() for ln in deps_lines
                   if ln.startswith(("ANTHROPIC_MODULES_IN_ENV", "CONTRACTING_PAPER_MODULES",
                                     "FLATSIDE_PAPER_MODULES", "CONTRACTING_ONLY_CONE"))]

    return {
        "zip": {
            "file": "sources/vpvnp_supplement.zip",
            "bytes": zpath.stat().st_size,
            "sha256": sha256_file(zpath),
            "md5": md5_file(zpath),
        },
        "members_total": len(names),
        "files_total": len(files),
        "manifest": {
            "manifest_file_listed": 459,
            "listed_entries_checked": listed,
            "verified_ok": ok,
            "mismatches": bad,
            "missing": missing,
            "manifest_matches_all_listed_files": (listed == ok and not bad and not missing),
        },
        "final_lean": {
            "member": "vpvnp_supplement/combined/cluster_step/Combined/Final.lean",
            "bytes": len(final_lean.encode("utf-8")),
            "sha256": sha256_bytes(final_lean.encode("utf-8")),
            "logged_sha256_in_combined2_result": combined2_result.get("sha256 Combined/Final.lean"),
            "sha256_matches_logged_value": sha256_bytes(final_lean.encode("utf-8")) == combined2_result.get("sha256 Combined/Final.lean"),
            "theorem_names": final_names,
            "theorem_count": len(final_names),
        },
        "supplied_readme_what_is_not": what_not,
        "supplied_readme_extract_second_kernel": "No second kernel (lean4checker, Comparator, nanoda) was run on the result." in norm_ws(readme),
        "supplied_readme_extract_definition_fidelity": "That the Lean definitions in the statements (`Nc.Computes`, `Nc.IsStep`, `Nc.genPerm`, `Nc.genHC`, `Nc.Approximates`, `Paper.Flat`) match their description in words" in readme,
        "bridge": {
            "bridge_member": "vpvnp_supplement/combined/Bridge/CaseOne.lean",
            "bridge_theorem_names": bridge_names,
            "bridge_statement_line": next((norm_ws(ln) for ln in bridge_one.splitlines()
                                           if ln.startswith("theorem caseOne_of_flats")), None),
            "main_member": "vpvnp_supplement/combined/Combined/Main.lean",
            "main_theorem_names": main_names,
            "main_flat_statement": next((norm_ws(ln) for ln in main_lean.splitlines()
                                         if ln.startswith("theorem flat_of_flats")), None),
            "final_flats_statement": next((norm_ws(ln) for ln in final_lean.splitlines()
                                           if ln.startswith("theorem flats_every_field")), None),
            "anthropic_paper_flat_sha256": sha256_bytes(flat_lean),
            "raw_anthropic_Flat_sha256": sha256_file(SRC / "raw_anthropic_Flat.lean"),
            "anthropic_flat_matches_upstream_raw": sha256_bytes(flat_lean) == sha256_file(SRC / "raw_anthropic_Flat.lean"),
        },
        "combined2_build_log": {
            "selected_fields": pick(combined2_result, [
                "job", "node", "files_Nc", "files_Ov", "files_NS1", "files_Paper",
                "files_Explicit", "files_Bridge", "files_Combined",
                "build_exit", "build_seconds", "built_Nc", "built_Ov", "built_NS1",
                "built_Paper", "built_Explicit", "built_Bridge", "built_Combined", "built_OAI",
                "non_ours_rebuilt_lines", "ours_built_lines", "replayed_lines",
                "network_lines_in_build_log", "sorry_warnings", "error_lines",
                "axioms_exit", "axioms_seconds", "sha256 Combined/Final.lean",
            ]),
            "all_fields": combined2_result,
        },
        "combined2_axioms": {
            "depends_on_axioms_lines": len(ax_lines),
            "unique_axiom_sets": [list(s) for s in ax_sets],
            "all_standard_three": all(set(a["axioms"]) == {"propext", "Classical.choice", "Quot.sound"} for a in ax_lines),
            "theorems": ax_lines,
        },
        "first_cluster_run_axioms_depends_lines": len(parse_axiom_lines(combined_axioms_text)),
        "anthropic_original_build": {
            "selected_fields": pick(anthropic_result, [
                "job", "node", "commit", "build_exit", "build_seconds",
                "sorry_lines_total", "warning_lines_total", "error_lines_total",
                "local_oleans", "all_oleans", "oleans_Nc", "oleans_Ov", "oleans_Paper",
                "oleans_NS1", "axioms_theirs_exit", "axioms_ours_exit",
            ]),
            "axioms_theirs": parse_axiom_lines(anthropic_axioms_theirs),
            "axioms_theirs_all_standard_three": all(set(a["axioms"]) == {"propext", "Classical.choice", "Quot.sound"}
                                                    for a in parse_axiom_lines(anthropic_axioms_theirs)),
            "axioms_ours_depends_on_axioms_lines": len(parse_axiom_lines(anthropic_axioms_ours)),
        },
        "openai_stage1_build": {
            "selected_fields": pick(stage1_result, [
                "job", "node", "build_exit", "build_seconds", "oai_oleans", "all_oleans",
                "axioms_exit", "du_build", "mem_peak",
            ]),
            "startup_axioms": parse_axiom_lines(stage1_axioms),
        },
        "deps_header": deps_header,
        "supplied_numbers_script_run": run_supplied_numbers_script(zpath),
        "not_checked_here": [
            "This audit did not recompile the Lean projects (the supplied logs report a 57,818 s / 18,768-module OpenAI build and a 324-module combined build).",
            "No second independent kernel checker was run by this audit; the supplement README says none was run by the author either.",
            "The Lean definitions' fidelity to the prose statements is not formally verified here; the supplement README explicitly lists this as not machine-checked.",
            "The mathematical correctness of Anthropic's or OpenAI's proofs was not independently checked here.",
        ],
    }


# ----------------------------------------------------------------------------
# secondary / blocked source parsing
# ----------------------------------------------------------------------------

def strip_html(raw: str) -> str:
    t = re.sub(r"<script.*?</script>|<style.*?</style>", " ", raw, flags=re.S | re.I)
    t = re.sub(r"<[^>]+>", " ", t)
    return norm_ws(html.unescape(t))


def html_title(raw: str):
    m = re.search(r"<title[^>]*>(.*?)</title>", raw, flags=re.S | re.I)
    return norm_ws(html.unescape(re.sub(r"<[^>]+>", " ", m.group(1)))) if m else None


def build_secondary_section() -> dict:
    manifest = read_json(SRC / "fetch_manifest.json")
    by_id = {e["id"]: e for e in manifest["secondary_or_blocked"]}
    sec_terms = ["flat", "contracting", "spectral flat", "OpenAI", "Lean", "VP"]
    out = []
    for sid in ["36kr_4084522222611072", "36kr_4085827197545094", "jiqizhixin_2026-11-24-3",
                "alphaxiv_abs_2611.00954", "alphaxiv_placeholder_slug"]:
        e = by_id[sid]
        raw = read_bytes(HERE / e["path"])
        raw_text = raw.decode("utf-8", errors="replace")
        txt = strip_html(raw_text)
        counts = {t: len(re.findall(re.escape(t), txt, re.I)) for t in sec_terms}
        out.append({
            "id": sid,
            "url": e["url"],
            "http_status": e["http_status"],
            "bytes": len(raw),
            "sha256": sha256_bytes(raw),
            "sha256_matches_fetch_manifest": sha256_bytes(raw) == e.get("sha256"),
            "title": html_title(raw_text),
            "is_pdf_magic": raw[:5] == b"%PDF-",
            "text_excerpt": txt[:360],
            "term_counts_in_visible_text": counts,
            "body_retrieved": bool(e.get("usable")),
            "note": e["note"],
        })

    search = read_json(SRC / "search_snippets.json")
    return {
        "snapshot_pages": out,
        "search_index_snippets_untrusted": {
            "note": search.get("note"),
            "queries": search.get("queries"),
            "snippets": search.get("snippets"),
        },
        "dead_or_blocked_links": manifest.get("blocked_or_dead_links"),
    }


# ----------------------------------------------------------------------------
# manifest / hashes
# ----------------------------------------------------------------------------

def build_artifact_integrity(manifest: dict) -> dict:
    entries = []
    for group in ("primary", "github_primary", "secondary_or_blocked"):
        for e in manifest.get(group, []):
            data = read_bytes(HERE / e["path"])
            entries.append({
                "group": group,
                "id": e["id"],
                "path": e["path"],
                "url": e["url"],
                "http_status": e["http_status"],
                "bytes": len(data),
                "sha256": sha256_bytes(data),
                "declared_bytes": e.get("bytes"),
                "declared_sha256": e.get("sha256"),
                "matches_fetch_manifest": len(data) == e.get("bytes") and sha256_bytes(data) == e.get("sha256"),
            })
    # The fetch_manifest itself is not listed in itself; record it separately.
    fm_bytes = read_bytes(SRC / "fetch_manifest.json")
    return {
        "fetch_manifest": {"path": "sources/fetch_manifest.json", "bytes": len(fm_bytes), "sha256": sha256_bytes(fm_bytes)},
        "entries": entries,
        "all_entries_match_fetch_manifest": all(e["matches_fetch_manifest"] for e in entries),
        "note": "HTTP statuses, sizes and SHA-256 values for each retrieved artifact are in sources/fetch_manifest.json; all cached files are re-hashed here offline.",
    }


# ----------------------------------------------------------------------------
# Vrana-Zuiddam context (arXiv abstract only)
# ----------------------------------------------------------------------------

def build_vrana_context() -> dict:
    raw = read_text(SRC / "arxiv_2611.34664_abs.html")

    def grab(pattern):
        m = re.search(pattern, raw, re.S | re.I)
        return strip_html(m.group(1)) if m else None

    def drop_prefix(value, prefix):
        if value and value.lower().startswith(prefix.lower()):
            return value[len(prefix):].strip()
        return value

    title = drop_prefix(grab(r'<h1 class="title mathjax">(.*?)</h1>'), "Title:")
    authors = drop_prefix(grab(r'<div class="authors">(.*?)</div>'), "Authors:")
    abstract = drop_prefix(grab(r'<blockquote class="abstract mathjax">(.*?)</blockquote>'), "Abstract:")
    txt = strip_html(raw)
    return {
        "source": "arXiv:2611.34664 abstract page (context only)",
        "file": "sources/arxiv_2611.34664_abs.html",
        "sha256": sha256_file(SRC / "arxiv_2611.34664_abs.html"),
        "title": title,
        "authors": authors,
        "abstract": abstract,
        "submitted_line": "Submitted on 25 Nov 2026" if "Submitted on 25 Nov 2026" in txt else None,
        "term_counts_in_page_text": {
            t: len(re.findall(re.escape(t), txt, re.I))
            for t in ["Shannon", "Vrana", "Zuiddam", "connected", "graphs", "tensor"]
        },
        "relevance_note": "Context only. This paper is about the asymptotic spectrum of tensors (path-connectedness), not Vrana's graph asymptotic spectrum Delta(G,<=). It mentions graphs and Shannon capacity only as another application of its interpolation method matching Vrana (2019).",
    }


# ----------------------------------------------------------------------------
# verdict / interpretation (fixed, deterministic text)
# ----------------------------------------------------------------------------

def build_verdict() -> dict:
    return {
        "overall": (
            "Primary-text audit only; no new Theta(C7) bound and no new Vrana spectral point is claimed. "
            "The retrieved primary texts verify the flat-vs-contracting dichotomy as a statement of Anthropic's preprint "
            "(Definition 2.1 and Appendix D Definition D.1; Theorem 2.2/Theorem D.2: at least one holds over every field), "
            "and verify that Anthropic states repeatedly that it does not know which holds and does not show them mutually exclusive. "
            "OpenAI's Theorem 1.2 states: 'Over every field there is a spectral flat of every positive finite dimension.' "
            "Szeider's technical note observes that this implies Anthropic's flat hypothesis over every field and states that "
            "whether the contracting hypothesis also holds remains open. The note's Lean supplement is present and internally "
            "hash-consistent; its supplied logs report successful builds with standard axioms only. This audit did not re-run "
            "the Lean kernel and did not independently verify the mathematical proofs."
        ),
        "a_verified_primary_text": [
            "Szeider note (Zenodo 24630109, vpvnp_note.pdf, 4 pp., 2026-11-28) p.1: at least one of two hypotheses, flat or contracting, is true over every field in Anthropic's proof; Theorem 1.2 of OpenAI's paper is quoted as 'Over every field there is a spectral flat of every positive finite dimension'; the note says it implies Anthropic's flat hypothesis over every field and that whether the contracting hypothesis also holds remains open.",
            "Anthropic preprint (Hexagon 2611.00954v1, PDF 70 pp., 2026-11-23): Definition A.1 (p.19) defines a spectral point; Definition A.4 (p.20) defines a price; Definition 2.1 (pp.4-5) and Definition D.1 (p.30) define the flat and contracting hypotheses; Theorem 2.2 (p.6) and Theorem D.2 (p.30) state at least one holds over every field; pp.6, 31 and 60 state the case is unknown and not shown mutually exclusive.",
            "OpenAI preprint (pinned openai/math commit 3344da5..., PDF 86 pp., 2026-11-24): p.1 defines a spectral point; p.3 defines a spectral flat of dimension d as 'a copy of R^d with compatible spectral prices whose binary wires cost their Euclidean lengths'; Theorem 1.2 on p.3 states 'Over every field there is a spectral flat of every positive finite dimension.'; p.23 repeats the spectral-flat definition; p.84 says the proof of Theorem 1.2 over every field is completed by field transfer (Lemma 7.1).",
            "GitHub API responses (HTTP 200) confirm both cited commits exist: anthropics/formal-math commit 11b6c7e3c927df2658f513b6b68ea7f8929c62c5 (2026-11-23) and openai/math commit 3344da59991ed94f9ba711217b29c1d760badfa6 (2026-11-25 committer date). The folders vp-vnp and lean exist in the cached directory listings; raw files FlatPrices.lean, PrimeFlats.lean, PaperBounds.lean, Anthropic Paper/Flat.lean and README.md were fetched with HTTP 200.",
            "Lean artifacts: the Zenodo supplement zip (1,623,259 bytes) has 508 members; its MANIFEST.txt verifies 459 of 459 listed files with SHA-256 and size; the logged SHA-256 of Combined/Final.lean matches the actual member; supplied logs report build_exit=0, 0 sorry warnings, 0 error lines, 324 built modules and all ten final theorems depending only on [propext, Classical.choice, Quot.sound]. The supplement's own vpvnp_numbers.py was run offline from the extracted zip and printed 40 ok lines, 1 note line (original-clone comparison not run), and 'ALL OK' with exit code 0.",
            "Term scan: neither principal paper contains C_7, C7, 7-cycle, odd cycle, independence number, strong product, zero-error or graph spectrum. OpenAI contains 0 occurrences of Shannon and 4 occurrences of Vrana, all in bibliographic references to Christandl-Vrana-Zuiddam. Anthropic contains 1 occurrence of Shannon, only in the bibliography title of Zuiddam's 'The asymptotic spectrum of graphs and the Shannon capacity' ([Zui19]); its 4 occurrences of Vrana are bibliography entries [CVZ19], [CVZ23], [VC17] and [Vra22] (a preordered-semirings paper, not the graph spectrum Delta(G,<=)).",
        ],
        "b_secondary_news_or_rumor": [
            "36kr article https://eu.36kr.com/zh/p/4084522222611072 (新智元, fetched HTTP 200, secondary) reports the 70-page Anthropic paper, ~73,000 Lean lines and an OpenAI paper ~3h47m later. It does not mention the flat/contracting dichotomy, spectral flats, Shannon capacity, C_7 or Vrana's graph spectrum.",
            "The 36kr newsflash URL https://m.36kr.com/newsflashes/4085827197545094 returned HTTP 200 but only a Volcano Engine anti-bot security-check page; its headline/snippet ('两大AI公司同日公布 VP!=VNP 问题证明') is search-index data only and was not verified in the page body.",
            "The jiqizhixin article URL https://www.jiqizhixin.com/articles/2026-11-24-3 returned HTTP 200 but only a data-service interstitial; its headline/snippet and the alphaxiv URL it prints were not verified in the article body.",
            "The alphaxiv placeholder URL https://www.alphaxiv.org/pdf/2611.vp-vnp-arithmetic-lower-bounds returned HTTP 200 with text/html (100,471 bytes), title 'VP != VNP Over Every Field | alphaXiv', body 'Loading PDF...' — an HTML shell, not a PDF, and no paper content. The numeric alphaxiv URL https://www.alphaxiv.org/abs/2611.00954 returned an unrelated paper ('Spontaneous Chirality and Collective Chern Bands in a Dipole-Conserving Bose System'), not the Anthropic preprint.",
            "A Zenodo item 'An Audit of the Lean Formalization of VP != VNP over Every Field...' (record 24568943) and other search hits surfaced only as search-index snippets; they were not retrieved or relied upon.",
        ],
        "c_unverifiable_or_not_checked": [
            "Mathematical correctness of Anthropic's proof, OpenAI's proof, and the bridge argument was NOT independently verified by this audit; only the statements and provenance of the primary texts were checked.",
            "The Lean kernel acceptance was NOT independently reproduced here: no Lean recompilation and no second kernel checker were run. The Lean status rests on the supplied archive contents, MANIFEST hashes, supplied build logs and the supplied vpvnp_numbers.py script (all consistent, ALL OK).",
            "The supplement README itself states that the fidelity of the Lean definitions to the prose statements is not formally verified, that no second kernel was run, and that the authors did not read the proofs of either development.",
            "Whether the contracting hypothesis holds is open according to Anthropic (pp.6, 31, 60) and Szeider's note; no retrieved source resolves it, and it is not needed for the flat-case route once OpenAI's Theorem 1.2 supplies spectral flats.",
            "The article body of the jiqizhixin piece and the 36kr newsflash could not be retrieved (interstitial/anti-bot pages); the alphaxiv mirror/placeholder does not contain the paper.",
            "No new Theta(C7) value, no Vrana Delta(G,<=) spectral point and no implication for Theta(C7) was verified from these sources.",
        ],
        "claimed_proof_verifiability": {
            "primary_texts_retrieved": True,
            "dichotomy_statements_verified_as_text": True,
            "theorem_statements_verified_as_text": True,
            "mathematical_correctness_independently_verified": False,
            "lean_kernel_rerun_independently": False,
            "lean_artifacts_and_logs_internally_consistent": True,
            "summary": "The claimed primary-text statements and the stated Lean formalization status are verifiable from the retrieved sources. The correctness of the proofs themselves is not independently verified by this audit, and the Lean builds were not rerun here.",
        },
        "new_theta_c7_bound_claimed": False,
        "is_candidate": False,
    }


def build_vrana_implication() -> dict:
    return {
        "question": "Does this give an implication or a spectral point for Vrana's graph asymptotic spectrum Delta(G,<=)?",
        "answer": "No verified implication and no new point in Delta(G,<=).",
        "reasons": [
            "The two principal papers are about Strassen's tensor asymptotic spectrum on tensors/parties: Anthropic's 'spectral point' is a function on V-tensors (Definition A.1, p.19), and OpenAI's spectral point is on tensors with indices placed at sites in a Hilbert space (p.1).",
            "Vrana's graph asymptotic spectrum Delta(G,<=) is a different object: spectral points on graphs with co-homomorphism monotonicity and strong-product multiplicativity. Neither principal paper defines or uses Delta(G,<=).",
            "Term scan: Anthropic mentions 'Shannon' once, only inside the bibliography title of Zuiddam's graph asymptotic-spectrum paper [Zui19]; OpenAI has 0 'Shannon' hits. Neither paper mentions C_7/C7, 7-cycle, odd cycle, independence number, strong product, zero-error or graph spectrum. Their Vrana mentions are bibliographic only ([CVZ19], [CVZ23], [VC17], [Vra22] in Anthropic; Christandl-Vrana-Zuiddam references [9],[10],[11] and p.3 in OpenAI).",
            "OpenAI's spectral flats are Euclidean copies in a spectral space of tensor prices over a field; the open contracting hypothesis concerns prices on Mat_mu(F_2) in Anthropic's proof. Neither supplies the co-homomorphism/strong-product data required for a point in Delta(G,<=).",
            "The context preprint arXiv:2611.34664 (Vrana-Zuiddam) is about path-connectedness of the tensor asymptotic spectrum; it mentions graphs and Shannon capacity only as another setting where its interpolation matches Vrana (2019).",
        ],
        "effect_on_obstruction_map": "No change to the MASTER_OBSTRUCTION_MAP Buckets 1-28 or to the Vrana dual-corner constraints. This is a literature/proof-operation audit, not a candidate. The closest closed engine families would be Bucket 3 (Hilbert-space/PSD/Lovasz-type spectral points) and Bucket 24 (scalar strong-product 3-tensor functors) if one tried to transplant Euclidean tensor prices; no new bound is proposed.",
    }


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------

def main() -> int:
    manifest = read_json(SRC / "fetch_manifest.json")
    local_prior = read_json(SRC / "local_prior_art.json")

    pdfs = {
        "szeider": extract_pdf("vpvnp_note.pdf"),
        "anthropic": extract_pdf("anthropic_vpvnp_2611.00954v1.pdf"),
        "openai": extract_pdf("openai_euclidean_spectrum.pdf"),
    }

    # Zenodo record metadata and checksum comparison.
    api = read_json(SRC / "zenodo_api.json")
    api_files = {f["key"]: f for f in api.get("files", [])}
    note_md5 = md5_file(SRC / "vpvnp_note.pdf")
    supp_md5 = md5_file(SRC / "vpvnp_supplement.zip")
    zenodo = {
        "record_id": api.get("id"),
        "record_doi": api.get("doi"),
        "title": api.get("metadata", {}).get("title"),
        "publication_date": api.get("metadata", {}).get("publication_date"),
        "creators": [c.get("name") for c in api.get("metadata", {}).get("creators", [])],
        "files": [{"key": k, "size": f.get("size"), "checksum": f.get("checksum")} for k, f in api_files.items()],
        "note_pdf_md5_actual": note_md5,
        "note_pdf_md5_matches_api": api_files.get("vpvnp_note.pdf", {}).get("checksum") == "md5:" + note_md5,
        "supplement_zip_md5_actual": supp_md5,
        "supplement_zip_md5_matches_api": api_files.get("vpvnp_supplement.zip", {}).get("checksum") == "md5:" + supp_md5,
        "doi_printed_on_note_pdf_page1": "10.5281/zenodo.24630107",
        "doi_discrepancy_note": "The PDF title page prints DOI 10.5281/zenodo.24630107, while the Zenodo record API returns DOI 10.5281/zenodo.24630109. Both are recorded as observed; the record URL used was https://zenodo.org/records/24630109.",
    }

    # Anthropic LaTeX source from the cached source zip.
    with zipfile.ZipFile(SRC / "anthropic_src_2611.00954v1.zip") as z:
        tex_bytes = z.read("main.tex")
    tex = tex_bytes.decode("utf-8", errors="replace")
    tex_lines = tex.splitlines()
    latex_scan = scan_lines(tex_lines, SCAN_TERMS)
    latex_contexts = {
        "Vrana": line_contexts(tex_lines, "Vrana"),
        "Shannon": line_contexts(tex_lines, "Shannon"),
    }

    # OpenAI's single 'flat hypothesis' hit is the unrelated 'maximal-flat hypothesis'.
    openai_flat_hyp_contexts = contexts(pdfs["openai"]["pages"], "flat hypothesis", radius=170, max_hits=3)

    ledger = {
        "schema": SCHEMA,
        "auditor": "p1a-w1 (pod1_transplant / additive_combinatorics)",
        "task": "Primary-text audit of the claimed Nov 2026 VP!=VNP flat-vs-contracting spectral-point dichotomy, and of whether it yields anything for Vrana's graph asymptotic spectrum Delta(G,<=).",
        "scope_statement": "Literature/proof-operation audit only. Not a candidate spectral point, not a new Theta(C7) bound, no gate run (is_candidate=false).",
        "verdict": build_verdict(),
        "extraction_notes": "PDF quotes are exact substrings of pypdf extract_text() output after collapsing all whitespace to single spaces; no other edits. PDF text extraction sometimes drops spaces between a symbol-heavy math font and the following word (e.g. 'pointon𝑉'); that is a property of the extractor, not an alteration. LaTeX source quotes are from the separately retrieved Hexagon source zip main.tex. All SHA-256 values are of the bytes of the cached files listed in sources/fetch_manifest.json.",
        "pdf_sources": {
            k: {"file": "sources/" + v["filename"], **v["info"], "bytes": v["bytes"], "sha256": v["sha256"]}
            for k, v in pdfs.items()
        },
        "exact_quotes": build_quotes(pdfs),
        "term_scan": {
            "terms": SCAN_TERMS,
            "anthropic_pdf": scan_pages(pdfs["anthropic"]["pages"], SCAN_TERMS),
            "openai_pdf": scan_pages(pdfs["openai"]["pages"], SCAN_TERMS),
            "anthropic_latex_source_main_tex": {
                "sha256": sha256_bytes(tex_bytes),
                "bytes": len(tex_bytes),
                "line_count": len(tex_lines),
                "scan": latex_scan,
                "contexts": latex_contexts,
            },
            "contexts_in_anthropic_pdf": {
                "Vrana": contexts(pdfs["anthropic"]["pages"], "Vrana"),
                "Shannon": contexts(pdfs["anthropic"]["pages"], "Shannon"),
            },
            "contexts_in_openai_pdf": {
                "Vrana": contexts(pdfs["openai"]["pages"], "Vrana"),
                "Shannon": contexts(pdfs["openai"]["pages"], "Shannon"),
                "flat hypothesis (OpenAI's own maximal-flat hypothesis, not Anthropic's)": openai_flat_hyp_contexts,
            },
            "interpretation": {
                "anthropic_pdf": "Vrana appears only in bibliography entries; Shannon appears once only inside the title of Zuiddam's graph asymptotic-spectrum paper [Zui19]; no occurrences of C_7/C7/7-cycle/odd cycle/independence number/strong product/zero-error/graph spectrum. The body uses Strassen's tensor asymptotic spectrum, not Vrana's graph spectrum.",
                "openai_pdf": "Vrana appears only in Christandl-Vrana-Zuiddam bibliographic references (p.3 body citation, p.84 references [9]-[11]); zero occurrences of Shannon, C_7/C7/7-cycle/odd cycle/independence number/strong product/zero-error/graph spectrum. The single 'flat hypothesis' hit on p.33 is OpenAI's own 'maximal-flat hypothesis' in its proof by contradiction, not Anthropic's flat hypothesis.",
                "anthropic_latex_source": "Same picture in main.tex: Vrana only in bibliography lines; Shannon only in [Zui19]; no C7/odd-cycle/strong-product/independence-number/graph-spectrum hits.",
            },
        },
        "zenodo_record": zenodo,
        "artifact_integrity": build_artifact_integrity(manifest),
        "github_verification": build_github_section(),
        "lean_artifact_status": build_supplement_section(),
        "vrana_zuiddam_context": build_vrana_context(),
        "secondary_sources": build_secondary_section(),
        "local_prior_art_hygiene": local_prior,
        "implications_for_vrana_delta": build_vrana_implication(),
        "deliverable_files": {
            "sources_dir": "sources/",
            "extractor": "extract_sources.py",
            "ledger": "output.json",
            "readme": "README.md",
            "submission": "submission.json",
        },
    }

    # Hard consistency checks: fail loudly rather than emit a silently malformed ledger.
    if not ledger["github_verification"]["all_cited_commits_exist"]:
        raise RuntimeError("a cited GitHub commit did not match")
    if not ledger["lean_artifact_status"]["manifest"]["manifest_matches_all_listed_files"]:
        raise RuntimeError("supplement MANIFEST.txt mismatch")
    if not ledger["lean_artifact_status"]["final_lean"]["sha256_matches_logged_value"]:
        raise RuntimeError("Final.lean SHA-256 does not match combined2_result.txt")
    if not ledger["artifact_integrity"]["all_entries_match_fetch_manifest"]:
        raise RuntimeError("a cached artifact does not match fetch_manifest.json")

    print(json.dumps(ledger, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
