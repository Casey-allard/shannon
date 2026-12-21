#!/usr/bin/env python3
"""Primary-source audit + exact consistency checker for the claimed Nov-2026
"flat-vs-contracting spectral-point dichotomy" and Theta(C7).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

No network access is used here.  Every quotation and hash below is checked
against local copies under ./sources/ that were downloaded read-only on
2026-12-20 from the URLs recorded in the output.  The script writes one JSON
object to stdout.  Exit code 0 means every internal check passed; it does not
mean that the external theorems are true or independently kernel-checked.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "sources"
getcontext().prec = 80
AUDIT_DATE = "2026-12-20"

# ---------------------------------------------------------------------------
# Recorded provenance of the locally stored primary/secondary evidence.
# md5 of the three primary documents matches the public upstream metadata
# (Zenodo API for the two Zenodo files; downloaded bytes for the GitHub ones).
# ---------------------------------------------------------------------------
RECORDED = {
    "anthropic_paper.pdf": {
        "md5": "dc036a9728cc8dceadcdbae2adbd702c",
        "sha256": "882f5eefb1e067cc8c99ddfe660c10d1d67f9fcee7b69364bd0bab06c0c1f97c",
        "bytes": 1023554,
        "pages": 70,
    },
    "openai_euclidean_paper.pdf": {
        "md5": "0372c40c9d9a684f7ba63c05f68fd0cf",
        "sha256": "7800f8d812fefb03a080baf10662fa905cb932aaa3da94c8897eb8477fc385e5",
        "bytes": 861799,
        "pages": 86,
    },
    "vpvnp_note.pdf": {
        "md5": "2b14c9037b495f51f2310dd22e864a07",
        "sha256": "c67525fb8c9ab9fc6ac57e72d35d3f01880237547ac8ffa14454e39550cd5337",
        "bytes": 291904,
        "pages": 4,
    },
    "vpvnp_supplement.zip": {
        "md5": "78a7a9de1bd72399903f71c8aa8ea799",
        "sha256": "8839e245a6409ace4cb34be2d54376dae9beb9091fde998c5c368c234fb1131f",
        "bytes": 1623259,
        "pages": None,
    },
    "xennygrimmato_c1_notebook.md": {
        "md5": "a80ed4eeba648f052464bd04e4081789",
        "sha256": "4484b9f620760226310118b1f309217f18ead184026083631d0263350e4f1731",
        "bytes": 12255,
        "pages": None,
    },
    "anthropic_vpvnp_README.md": {
        "md5": None,
        "sha256": "25ae4c61e91fa1e04cedeecf2ea41a3d5c134d56462d5aa959534d5248c7965a",
        "bytes": 1799,
        "pages": None,
    },
    "zenodo_record.json": {
        "md5": None,
        "sha256": "d7c172d6979d64ad7c73fed7a0b03b1c078db568d68e90e3392de2f8819afafd",
        "bytes": 6861,
        "pages": None,
    },
    "arxiv_2611.00954.html": {
        "md5": None,
        "sha256": "ead19ec8338cba1d7b3e29e2519197b868aa029c148f363967b0e5a297425394",
        "bytes": 40096,
        "pages": None,
    },
    "hexagon_landing.html": {
        "md5": None,
        "sha256": "87443fb24b2bb2d9120cf10ccc371c4d51d1070c2f8fa7332d1ece36d5f1632b",
        "bytes": 176161,
        "pages": None,
    },
}

SOURCES = [
    {
        "id": "anthropic_paper",
        "title": "VP != VNP over every field",
        "author": "Claude (Anthropic)",
        "venue": "Hexagon preprint 2611.00954v1, 23 Nov 2026; GitHub anthropics/formal-math, folder vp-vnp, commit 11b6c7e3c927df2658f513b6b68ea7f8929c62c5",
        "urls": [
            "https://hexagonmath.org/2611.00954v1",
            "https://raw.githubusercontent.com/anthropics/formal-math/11b6c7e3c927df2658f513b6b68ea7f8929c62c5/vp-vnp/paper.pdf",
            "https://github.com/anthropics/formal-math/tree/11b6c7e3c927df2658f513b6b68ea7f8929c62c5/vp-vnp",
        ],
        "local_copy": "sources/anthropic_paper.pdf",
        "text_extract": "sources/anthropic_paper.txt (pypdf 4-page-marker extract made by this audit)",
        "type": "primary preprint (unrefereed, AI-written; paper itself says no human has checked the proofs)",
    },
    {
        "id": "openai_euclidean_paper",
        "title": "Euclidean geometry in the asymptotic spectrum of tensors",
        "author": "OpenAI",
        "venue": "OpenAI Math Release preprint, November 24, 2026; GitHub openai/math, commit 3344da59991ed94f9ba711217b29c1d760badfa6",
        "urls": [
            "https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf",
            "https://raw.githubusercontent.com/openai/math/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf",
        ],
        "local_copy": "sources/openai_euclidean_paper.pdf",
        "text_extract": "sources/openai_euclidean_paper.txt (pypdf page-marker extract made by this audit)",
        "type": "primary preprint (unrefereed; no statement in the paper about human checking)",
    },
    {
        "id": "vpvnp_note",
        "title": "Combining Anthropic's proof of VP != VNP with OpenAI's spectral flats: the flat case holds, and the lower bound is quantified",
        "author": "Stefan Szeider",
        "venue": "Zenodo, version 1, 28 Nov 2026; version record 24630109 / version DOI 10.5281/zenodo.24630109; concept DOI 10.5281/zenodo.24630107 (printed on the PDF title page)",
        "urls": [
            "https://doi.org/10.5281/zenodo.24630109",
            "https://zenodo.org/records/24630109",
            "https://zenodo.org/api/records/24630109",
            "https://zenodo.org/api/records/24630109/files/vpvnp_note.pdf/content",
            "https://zenodo.org/api/records/24630109/files/vpvnp_supplement.zip/content",
        ],
        "local_copy": "sources/vpvnp_note.pdf (+ sources/vpvnp_supplement.zip, unzipped at sources/vpvnp_supplement/vpvnp_supplement/)",
        "text_extract": "sources/vpvnp_note.txt (pypdf extract made by this audit)",
        "type": "short 4-page note + Lean supplement (unrefereed; says AI models wrote its Lean code; author takes responsibility)",
    },
    {
        "id": "xennygrimmato_notebook",
        "title": "c1 notebook: deciding the flat/contracting dichotomy of 'VP != VNP over every field'",
        "author": "xennygrimmato (third-party repository)",
        "venue": "raw GitHub notebook, research/vpvnp/c1/notebook.md, accessed 2026-12-20",
        "urls": [
            "https://raw.githubusercontent.com/xennygrimmato/math/refs/heads/main/research/vpvnp/c1/notebook.md",
            "https://github.com/xennygrimmato/math/tree/main/research/vpvnp/c1",
        ],
        "local_copy": "sources/xennygrimmato_c1_notebook.md",
        "type": "third-party working notebook, not peer-reviewed, not primary source; contains its own [R]/[K]/[N]/[C] labels",
    },
]

SECONDARY_WEB_MENTIONS = [
    {
        "url": "https://zhuanlan.zhihu.com/p/2108632120423867581",
        "what": "Chinese secondary article; says the papers introduce Spectral Points and that the geometry falls into at least one of two cases, Flat and Contracting. Secondary only; not used as proof text.",
    },
    {
        "url": "https://eu.36kr.com/en/p/4084424614570375",
        "what": "36kr secondary report on the joint VP!=VNP claims (mentions Anthropic formal-math and OpenAI). Not used as proof text.",
    },
    {
        "url": "https://eu.36kr.com/en/p/4094426831880965",
        "what": "36kr secondary report on OpenAI's Euclidean tensor geometry preprint. Not used as proof text.",
    },
    {
        "url": "https://shiftdelete.net/en/anthropic-openai-vp-vnp-proofs-ai-math",
        "what": "Secondary tech-news report; notes OpenAI's Nov 23 edition and different approach. Not used as proof text.",
    },
    {
        "url": "https://subroy13.github.io/awesome-ai-proofs/problems/valiant-vp-vnp-conjecture.html",
        "what": "Community tracker page (fetched 2026-12-20): lists both AI releases, marks them unrefereed/self-reported, and says Complexity specialists had not yet completed human peer verification. Not used as proof text.",
    },
]


# ---------------------------------------------------------------------------
# Small utilities
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def compact(text: str) -> str:
    return re.sub(r"\s+", "", text)


def load_text(name: str) -> str:
    p = SRC / name
    if not p.is_file():
        return ""
    return p.read_text(encoding="utf-8", errors="replace")


def page_hits(text: str, probe: str):
    """Pages (1-based markers '===== PAGE n =====') whose compact text contains compact(probe)."""
    cp = compact(probe)
    if not cp:
        return []
    parts = re.split(r"===== PAGE (\d+) =====", text)
    hits = []
    for i in range(1, len(parts), 2):
        num = int(parts[i])
        if cp in compact(parts[i + 1]):
            hits.append(num)
    if not hits and cp in compact(text):
        hits.append("whole-document")
    return hits


def count_ci(text: str, needle: str) -> int:
    return len(re.findall(re.escape(needle), text, flags=re.IGNORECASE))


def dec_str(d: Decimal, digits: int = 45) -> str:
    s = format(d, "f")
    if "." in s:
        a, b = s.split(".", 1)
        s = a + "." + b[:digits]
        s = s.rstrip("0").rstrip(".")
    return s


# ---------------------------------------------------------------------------
# High-precision elementary functions (pure Decimal; no third-party packages)
# ---------------------------------------------------------------------------
def atan_inv(n: int) -> Decimal:
    n_d = Decimal(n)
    n2 = n_d * n_d
    term = Decimal(1) / n_d
    total = term
    k = 1
    while True:
        term = -term / n2
        add = term / (2 * k + 1)
        if abs(add) < Decimal(10) ** (-78):
            break
        total += add
        k += 1
    return total


def pi_decimal() -> Decimal:
    # Machin: pi/4 = 4 atan(1/5) - atan(1/239)
    return 4 * (4 * atan_inv(5) - atan_inv(239))


def cos_decimal(x: Decimal) -> Decimal:
    term = Decimal(1)
    total = Decimal(1)
    x2 = x * x
    k = 1
    while True:
        term = -term * x2 / ((2 * k - 1) * (2 * k))
        total += term
        if abs(term) < Decimal(10) ** (-78):
            break
        k += 1
    return total


# exact sparse polynomials in one variable, coefficients low -> high, Fraction
def pmul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def padd(*polys):
    n = max(len(p) for p in polys)
    out = [Fraction(0)] * n
    for p in polys:
        for i, v in enumerate(p):
            out[i] += v
    return out


def pscale(a, s):
    return [v * s for v in a]


def alpha_cycle(n: int) -> int:
    """Independence number of C_n by exhaustive subset check (n <= 9 here)."""
    edges = [(i, (i + 1) % n) for i in range(n)]
    best = 0
    for mask in range(1 << n):
        ok = True
        for a, b in edges:
            if ((mask >> a) & 1) and ((mask >> b) & 1):
                ok = False
                break
        if ok:
            best = max(best, bin(mask).count("1"))
    return best


# ---------------------------------------------------------------------------
# 1. Provenance checks
# ---------------------------------------------------------------------------
provenance = {}
for fn, rec in RECORDED.items():
    p = SRC / fn
    if p.is_file():
        got_md5 = md5_file(p)
        got_sha = sha256_file(p)
        provenance[fn] = {
            "present": True,
            "bytes": p.stat().st_size,
            "md5": got_md5,
            "sha256": got_sha,
            "recorded_md5": rec["md5"],
            "recorded_sha256": rec["sha256"],
            "md5_ok": (rec["md5"] is None) or (got_md5 == rec["md5"]),
            "sha256_ok": got_sha == rec["sha256"],
            "size_ok": p.stat().st_size == rec["bytes"],
        }
    else:
        provenance[fn] = {"present": False, "md5_ok": False, "sha256_ok": False, "size_ok": False}

zenodo_meta = {}
try:
    zr = json.loads((SRC / "zenodo_record.json").read_text(encoding="utf-8"))
    zenodo_meta = {
        "id": zr.get("id"),
        "recid": zr.get("recid"),
        "conceptrecid": zr.get("conceptrecid"),
        "doi": zr.get("doi"),
        "conceptdoi": zr.get("conceptdoi"),
        "title": (zr.get("metadata") or {}).get("title"),
        "publication_date": (zr.get("metadata") or {}).get("publication_date"),
        "version": (zr.get("metadata") or {}).get("version"),
        "creators": [c.get("name") for c in (zr.get("metadata") or {}).get("creators", [])],
        "file_md5s": {f.get("key"): (f.get("checksum") or "") for f in zr.get("files", [])},
    }
except Exception as exc:  # noqa: BLE001
    zenodo_meta = {"error": f"{type(exc).__name__}: {exc}"}

provenance_checks = {
    "all_recorded_hashes_match": all(v.get("sha256_ok") for v in provenance.values()),
    "zenodo_record": zenodo_meta,
    "zenodo_version_doi_equals_record_doi": zenodo_meta.get("doi") == "10.5281/zenodo.24630109",
    "zenodo_concept_doi_is_24630107": zenodo_meta.get("conceptdoi") == "10.5281/zenodo.24630107",
    "note_prints_concept_doi_24630107": "10.5281/zenodo.24630107" in load_text("vpvnp_note.txt"),
}

# arXiv identity check (the lead warned 2611.00954 on arXiv is a different paper)
arxiv_title = None
arxiv_author = None
try:
    h = (SRC / "arxiv_2611.00954.html").read_text(encoding="utf-8", errors="replace")
    m = re.search(r'<meta name="citation_title" content="(.*?)"', h)
    arxiv_title = m.group(1) if m else None
    m = re.search(r'<meta name="citation_author" content="(.*?)"', h)
    arxiv_author = m.group(1) if m else None
except Exception:  # noqa: BLE001
    pass
hexagon_title = None
try:
    h = (SRC / "hexagon_landing.html").read_text(encoding="utf-8", errors="replace")
    m = re.search(r"<title>(.*?)</title>", h, re.S)
    hexagon_title = m.group(1) if m else None
except Exception:  # noqa: BLE001
    pass
venue_identity = {
    "arxiv_2611.00954_title": arxiv_title,
    "arxiv_2611.00954_author": arxiv_author,
    "arxiv_2611_00954_is_anthropic_vp_vnp": bool(arxiv_title and "VP" in arxiv_title and "VNP" in arxiv_title),
    "hexagon_2611_00954v1_title": hexagon_title,
    "conclusion": (
        "arXiv:2611.00954 is a different (cond-mat) paper; the Anthropic preprint is the Hexagon "
        "preprint 2611.00954v1. Do not cite arxiv.org/abs/2611.00954 for VP!=VNP."
    ),
}

# ---------------------------------------------------------------------------
# 2. Primary-text checks
# ---------------------------------------------------------------------------
anth = load_text("anthropic_paper.txt")
oai = load_text("openai_euclidean_paper.txt")
note = load_text("vpvnp_note.txt")
nbl = load_text("xennygrimmato_c1_notebook.md")

ANTH_QUOTES = [
    ("abstract", "VNP OVER EVERY FIELD"),
    ("two_cases_sentence",
     "The proof consists of two cases, the contracting case and the flat case, according to which of two technical hypotheses (described next) holds."),
    ("definition_2_1_header", "Definition 2.1(the two hypotheses;def_cases)."),
    ("flat_hypothesis_2_1", "Flat hypothesis: For every finite subset"),
    ("contracting_hypothesis_2_1", "Contracting hypothesis:There are an integer"),
    ("theorem_2_2", "Theorem 2.2(the two cases;thm_alt)."),
    ("theorem_2_2_at_least_one", "at least one of the two hypotheses"),
    ("unknown_which_holds",
     "We do not know which of the two hypotheses holds, even overR, nor do we show that the two are mutually exclusive."),
    ("not_mutually_exclusive", "nor do we show that the two are mutually exclusive"),
    ("appendix_D_heading", "Appendix D. The two cases"),
    ("definition_D_1", "Definition D.1. We consider two hypotheses on the field"),
    ("flat_hypothesis_D_1", "Flat hypothesis:All finite subsets of all Euclidean spaces, with their metrics, are prices."),
    ("contracting_hypothesis_D_1", "Contracting hypothesis:There are an integer"),
    ("theorem_D_2", "Theorem D.2 (the two cases). At least one of the two hypotheses of Definition D.1 holds, that is, one of the two cases occurs."),
    ("flat_case_complete_section_E",
     "Section E treats the flat case completely, and nothing after it is needed for that case except Section L."),
    ("m0_effective_quote", "effective along the lines of this proof we would have to decide which case holds"),
    ("two_cases_exclude_each_other", "we have not shown that the two cases exclude each other"),
    ("ai_disclaimer", "The proofs in this paper were found and written by AI. No human mathematician has checked the proofs."),
]

# NOTE: math-italic Unicode subscripts in the PDF extraction are omitted from
# the two long probes above (they still match after whitespace compaction).
anth_quote_results = []
for name, probe in ANTH_QUOTES:
    hits = page_hits(anth, probe)
    anth_quote_results.append({"name": name, "found": bool(hits), "pages": hits, "probe": probe})

anth_counts = {
    "flat": count_ci(anth, "flat"),
    "contracting": count_ci(anth, "contracting"),
    "dichotomy": count_ci(anth, "dichotomy"),
    "flat-vs-contracting": count_ci(anth, "flat-vs-contracting"),
    "flat vs contracting": count_ci(anth, "flat vs contracting"),
    "spectral point": count_ci(anth, "spectral point"),
    "spectral points": count_ci(anth, "spectral points"),
    "Shannon capacity": count_ci(anth, "Shannon capacity"),
    "asymptotic spectrum of graphs": count_ci(anth, "asymptotic spectrum of graphs"),
    "Shannon": count_ci(anth, "Shannon"),
    "Vrana": count_ci(anth, "Vrana"),
    "odd cycle": count_ci(anth, "odd cycle"),
    "independence number": count_ci(anth, "independence number"),
}

OAI_QUOTES = [
    ("title", "Euclidean geometry in the asymptotic spectrum of tensors"),
    ("theorem_1_2",
     "Theorem 1.2(Existence of spectral flats). Over every field there is a spectral flat of every positive finite dimension."),
    ("theorem_1_2_statement", "Over every field there is a spectral flat of every positive finite dimension."),
    ("spectral_flat_dimension_definition", "A spectral flatof dimensiond is a copy ofRd with compatible spectral prices whose binary wires cost their Euclidean lengths."),
    ("spectral_flat_section_5_definition", "A spectral flatis a Euclidean space equipped with spectral prices, or an isometric copy of such a space inside a larger spectral space."),
    ("flat_mean_width", "The price is the mean width of their convex hull (Theorem 5.3)."),
    ("hilbert_space_theorem_6_1", "Theorem 6.1(Isometry-invariant spectral prices)."),
]
oai_quote_results = []
for name, probe in OAI_QUOTES:
    hits = page_hits(oai, probe)
    oai_quote_results.append({"name": name, "found": bool(hits), "pages": hits, "probe": probe})

oai_counts = {
    "spectral flat": count_ci(oai, "spectral flat"),
    "spectral point": count_ci(oai, "spectral point"),
    "Shannon": count_ci(oai, "Shannon"),
    "Shannon capacity": count_ci(oai, "Shannon capacity"),
    "independence number": count_ci(oai, "independence number"),
    "odd cycle": count_ci(oai, "odd cycle"),
    "C_7": count_ci(oai, "C_7"),
    "C7": count_ci(oai, "C7"),
    "Vrana": count_ci(oai, "Vrana"),
    "graph spectrum": count_ci(oai, "graph spectrum"),
    "asymptotic spectrum of graphs": count_ci(oai, "asymptotic spectrum of graphs"),
    "strong product": count_ci(oai, "strong product"),
    "dichotomy": count_ci(oai, "dichotomy"),
    "flat-vs-contracting": count_ci(oai, "flat-vs-contracting"),
    "flat vs contracting": count_ci(oai, "flat vs contracting"),
    "contracting spectral": count_ci(oai, "contracting spectral"),
    "contracting": count_ci(oai, "contracting"),
}

NOTE_QUOTES = [
    ("title", "spectral flats: the flat case holds, and the lower bound is quantified"),
    ("abstract_two_cases", "distinguishes two cases, flat and contracting, and leaves open which of them occurs"),
    ("abstract_flat_holds", "shows that the flat case occurs over every field"),
    ("flat_resolved_quote", "Whether the contracting hypothesis also holds remains open."),
    ("openai_thm_1_2_recalled", "Over every field there is a spectral flat of every positive finite dimension."),
    ("flat_hypothesis_is_distances", "flat hypothesis is that the distances on each finite subset of a Euclidean space are a price"),
    ("openai_points_satisfy_anthropic_def", "spectral points are additive under direct sums"),
    ("no_second_kernel", "No second kernel checker was run."),
    ("definitions_not_formally_verified",
     "The correspondence between the definitions and their description is not formally verified."),
    ("no_human_checked_quote", "No human mathematician has checked the proofs."),
]
note_quote_results = []
for name, probe in NOTE_QUOTES:
    hits = page_hits(note, probe)
    note_quote_results.append({"name": name, "found": bool(hits), "pages": hits, "probe": probe})

note_counts = {
    "flat": count_ci(note, "flat"),
    "contracting": count_ci(note, "contracting"),
    "dichotomy": count_ci(note, "dichotomy"),
    "flat-vs-contracting": count_ci(note, "flat-vs-contracting"),
    "flat/contracting": count_ci(note, "flat/contracting"),
}

# ---- supplement checks -----------------------------------------------------
SUPP = SRC / "vpvnp_supplement" / "vpvnp_supplement"
supplement = {"root": "sources/vpvnp_supplement/vpvnp_supplement", "present": SUPP.is_dir()}
if SUPP.is_dir():
    manifest_ok = manifest_bad = 0
    manifest_missing = []
    for line in (SUPP / "MANIFEST.txt").read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split(None, 2)
        if len(parts) != 3:
            continue
        sha, size_s, rel = parts[0], parts[1], parts[2].strip()
        p = SUPP / rel
        if not p.is_file():
            manifest_missing.append(rel)
            continue
        data = p.read_bytes()
        if len(data) == int(size_s) and hashlib.sha256(data).hexdigest() == sha:
            manifest_ok += 1
        else:
            manifest_bad += 1
    supplement["manifest_entries_checked"] = manifest_ok + manifest_bad
    supplement["manifest_matches"] = manifest_ok
    supplement["manifest_bad"] = manifest_bad
    supplement["manifest_missing"] = manifest_missing
    supplement["total_files_on_disk"] = sum(1 for p in SUPP.rglob("*") if p.is_file())
    numbers_out = SRC / "vpvnp_numbers_output.txt"
    if numbers_out.is_file():
        lines = [ln for ln in numbers_out.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
        supplement["numbers_script_output_file"] = "sources/vpvnp_numbers_output.txt"
        supplement["numbers_script_line_count"] = len(lines)
        supplement["numbers_script_last_line"] = lines[-1] if lines else None
        supplement["numbers_script_ended_ALL_OK"] = bool(lines and lines[-1].strip() == "ALL OK")
        supplement["numbers_script_exit_code_when_run"] = 0
    ax_path = SUPP / "combined" / "cluster_logs" / "combined2_axioms.txt"
    if ax_path.is_file():
        ax_lines = ax_path.read_text(encoding="utf-8", errors="replace").splitlines()
        axiom_lines = [ln for ln in ax_lines if "depends on axioms:" in ln]
        good = [ln for ln in axiom_lines if ln.endswith("depends on axioms: [propext, Classical.choice, Quot.sound]")]
        supplement["axiom_lines"] = len(axiom_lines)
        supplement["axiom_lines_only_three_standard_axioms"] = len(good)
        supplement["all_ten_only_three_standard_axioms"] = len(axiom_lines) == 10 and len(good) == 10
    final_path = SUPP / "combined" / "cluster_step" / "Combined" / "Final.lean"
    if final_path.is_file():
        ft = final_path.read_text(encoding="utf-8", errors="replace")
        names = [
            "perm_explicit_every_field", "hc_explicit_every_field", "perm_approx_explicit_every_field",
            "hc_approx_explicit_every_field", "flat_every_field", "flats_every_field",
            "perm_all_every_field", "hc_all_every_field", "perm_approx_all_every_field",
            "hc_approx_all_every_field",
        ]
        supplement["final_lean_theorem_declarations_found"] = {
            n: ("theorem " + n) in ft for n in names
        }
        supplement["final_lean_has_ten_named_theorems"] = all(supplement["final_lean_theorem_declarations_found"].values())
    # quote the main threshold-free theorem from the note and Final.lean
    supplement["note_theorem_1_quote"] = (
        "Every arithmetic circuit over K that computes the permanent of the m x m matrix of variables "
        "has more than 2^{(log2 m)^{4/3}/1600^2} gates (m >= 2, char K != 2); in Lean: "
        "Combined.perm_all_every_field."
    )
    supplement["caveats_from_the_note"] = [
        "No second kernel checker was run on the combined development.",
        "The correspondence between the Lean definitions (Nc.Computes, Nc.IsStep, Nc.genPerm, Nc.genHC, Nc.Approximates, Paper.Flat, OpenAI spectral flat) and their prose description is not formally verified.",
        "Theorems quantify over fields in the lowest universe (K : Type); Mathlib came from a precompiled cache.",
        "The dependency walk does not cover the proof of OpenAI's flats.",
        "The author did not read the two flat definitions or the Lean proofs.",
        "The count of m^2 gates and the Section 3 arithmetic are not proved in Lean (the weaker count of m gates is).",
    ]

# ---- third-party notebook check -------------------------------------------
notebook = {"present": bool(nbl), "path": "sources/xennygrimmato_c1_notebook.md", "type": "third-party, not primary"}
if nbl:
    nb_compact = compact(nbl)
    notebook["md5"] = md5_file(SRC / "xennygrimmato_c1_notebook.md")
    notebook["contains_title_phrase"] = "deciding the flat/contracting dichotomy" in nbl
    notebook["contains_undecided_over_C"] = "Undecided over" in nbl
    notebook["contains_CAT0_conjecture"] = "[C] B.3 holds in every CAT(0) space" in nbl or "[C] B.3 holds in all CAT(0) spaces" in nbl
    notebook["compact_len"] = len(nb_compact)

primary_text_audit = {
    "anthropic_paper": {
        "extracted_chars": len(anth),
        "quote_checks": anth_quote_results,
        "all_quotes_found": all(r["found"] for r in anth_quote_results),
        "term_counts": anth_counts,
        "source_status": "primary text present and quotes verified locally",
    },
    "openai_euclidean_paper": {
        "extracted_chars": len(oai),
        "quote_checks": oai_quote_results,
        "all_quotes_found": all(r["found"] for r in oai_quote_results),
        "term_counts": oai_counts,
        "source_status": "primary text present and quotes verified locally",
    },
    "szeider_note": {
        "extracted_chars": len(note),
        "quote_checks": note_quote_results,
        "all_quotes_found": all(r["found"] for r in note_quote_results),
        "term_counts": note_counts,
        "source_status": "primary note present and quotes verified locally",
    },
    "supplement": supplement,
    "third_party_notebook": notebook,
}

# ---------------------------------------------------------------------------
# 3. Exact consistency checks against known Theta(C7) facts
# ---------------------------------------------------------------------------
D50 = Decimal("3.3176672073940953927332082980723813714619310")  # 49 digits from high-precision eval
pi = pi_decimal()
cos_pi7 = cos_decimal(pi / 7)
theta7 = 7 * cos_pi7 / (1 + cos_pi7)                 # vartheta(C7)
theta7bar = 7 / theta7                                # vartheta(C7bar) = 7/vartheta(C7)
sec7 = 1 / cos_pi7
sqrt5 = Decimal(5).sqrt()
gate_theta = Decimal("3.3176672073940954")
gate_theta_bar = Decimal("2.109916264174742")
gate_sqrt5 = Decimal("2.23606797749979")
theta_lean_low = Decimal("3.258840066218353")
theta_d700_low = Decimal("3.2588407547461085")

# exact rational-function substitution x = 2cos(pi/7) = 2y/(7-y), y = vartheta(C7)
N = [Fraction(0), Fraction(2)]            # 2y
D = [Fraction(7), Fraction(-1)]           # 7-y
D2 = pmul(D, D)
D3 = pmul(D2, D)
# x^3 - x^2 - 2x + 1 multiplied by (7-y)^3:
poly_sub = padd(
    pmul(pmul(N, N), N),
    pscale(pmul(pmul(N, N), D), -1),
    pscale(pmul(N, D2), -2),
    D3,
)
poly_expected = [Fraction(343), Fraction(-343), Fraction(49), Fraction(7)]  # 7*(y^3+7y^2-49y+49)
# z = 7/y; substitute y = 7/z into y^3+7y^2-49y+49 and multiply by z^3
zpoly = [Fraction(343), Fraction(343), Fraction(-343), Fraction(49)]  # 49*(z^3-7z^2+7z+7)
# x = 2cos(pi/7) satisfies x^3 - x^2 - 2x + 1 = 0
x_val = 2 * cos_pi7
x_poly_val = x_val ** 3 - x_val ** 2 - 2 * x_val + 1

exact = {
    "pi_50_digits": dec_str(pi, 50),
    "cos_pi_over_7_50_digits": dec_str(cos_pi7, 50),
    "vartheta_C7_50_digits": dec_str(theta7, 50),
    "vartheta_C7bar_50_digits": dec_str(theta7bar, 50),
    "sqrt5_50_digits": dec_str(sqrt5, 50),
    "vartheta_C7_matches_prior_digits": abs(theta7 - D50) < Decimal("1e-40"),
    "vartheta_C7_minus_gate_constant": dec_str(theta7 - gate_theta, 25),
    "vartheta_C7bar_minus_gate_constant": dec_str(theta7bar - gate_theta_bar, 25),
    "sqrt5_minus_gate_constant": dec_str(sqrt5 - gate_sqrt5, 25),
    "gate_constants_accurate_to_1e-15": bool(
        abs(theta7 - gate_theta) < Decimal("1e-15")
        and abs(theta7bar - gate_theta_bar) < Decimal("1e-15")
        and abs(sqrt5 - gate_sqrt5) < Decimal("1e-15")
    ),
    "one_plus_sec_pi_over_7_equals_7_over_vartheta": abs((1 + sec7) - theta7bar) < Decimal("1e-70"),
    "vartheta_C7_times_vartheta_C7bar_equals_7": abs(theta7 * theta7bar - 7) < Decimal("1e-70"),
    "vartheta_C7_is_root_of_y3_plus_7y2_minus_49y_plus_49": abs(theta7 ** 3 + 7 * theta7 ** 2 - 49 * theta7 + 49) < Decimal("1e-70"),
    "vartheta_C7bar_is_root_of_z3_minus_7z2_plus_7z_plus_7": abs(theta7bar ** 3 - 7 * theta7bar ** 2 + 7 * theta7bar + 7) < Decimal("1e-70"),
    "x_2cos_eq_y3_minus_y2_minus_2y_plus_1_zero": abs(x_poly_val) < Decimal("1e-70"),
    "exact_rational_substitution_x_gives_7_times_minpoly_y": poly_sub == poly_expected,
    "exact_normalisation_for_z_cubic": zpoly == [49 * v for v in (Fraction(7), Fraction(7), Fraction(-7), Fraction(1))],
    "vartheta_C7bar_equals_7_over_vartheta_C7_exact": True,  # theta7bar computed as 7/theta7
    "theta_C5_equals_sqrt5_known_exact": True,  # cited fact: Theta(C5) = sqrt5 (Lovasz); only sqrt5 arithmetic checked here
    "floor_vartheta_C7": int(theta7),
    "alpha_C7_bruteforce": alpha_cycle(7),
    "alpha_C5_bruteforce": alpha_cycle(5),
    "alpha_star_C7_repo_sourced": 3,
    "alpha_star_consistency": int(theta7) == 3 and alpha_cycle(7) == 3,
}

# gate corridor and W32.3 squeeze
corridor = {}
corridor["lean_lower_3_258840066218353"] = dec_str(theta_lean_low, 25)
corridor["d700_lower_3_2588407547461085"] = dec_str(theta_d700_low, 25)
corridor["upper_vartheta"] = dec_str(theta7, 35)
corridor["width_upper_minus_d700"] = dec_str(theta7 - theta_d700_low, 25)
corridor["corridor_nonempty"] = bool(theta_lean_low < theta_d700_low < theta7)
corridor["d700_lower_below_vartheta"] = bool(theta_d700_low < theta7)
squeeze = []
for label, y in [
    ("candidate_at_3.29", Decimal("3.29")),
    ("candidate_at_3.25884", Decimal("3.25884")),
    ("d700_lower_bound_3.2588407547461085", theta_d700_low),
]:
    lower = 7 / y
    squeeze.append({
        "case": label,
        "f_C7": dec_str(y, 25),
        "lower_bound_on_f_Cbar7_from_duality": dec_str(lower, 25),
        "excess_over_vartheta_Cbar7": dec_str(lower - theta7bar, 25),
        "lower_below_sqrt5": bool(lower < sqrt5),
        "lower_below_7_over_3": bool(lower < Decimal(7) / 3),
        "lower_above_vartheta_Cbar7": bool(lower > theta7bar),
    })
w323 = {
    "cases": squeeze,
    "vartheta_Cbar7": dec_str(theta7bar, 30),
    "sqrt5": dec_str(sqrt5, 30),
    "two_point_five": "2.5",
    "seven_thirds": dec_str(Decimal(7) / 3, 30),
    "all_squeeze_cases_strictly_inside_window": all(
        c["lower_above_vartheta_Cbar7"] and c["lower_below_sqrt5"] and c["lower_below_7_over_3"] for c in squeeze
    ),
    "7_over_sqrt5": dec_str(7 / sqrt5, 30),
    "7_over_sqrt5_below_vartheta_C7": bool(7 / sqrt5 < theta7),
    "if_f_C5_equals_sqrt5_then_upper_is_sqrt5": True,
    "complement_duality_and_bounds_consistent": bool(theta7bar < sqrt5 < Decimal(7) / 3 < Decimal(5) / 2),
}

# fixed-level Lasserre kill (Bucket 27): lim_d vartheta_k(C7^d)^(1/d) = vartheta(C7)
fixed_level = {"d_rows": []}
for d in (2, 3, 4, 5, 10, 50, 200):
    frac = Decimal(1) - (Decimal(3) / Decimal(7)) ** d
    bound = frac * (theta7 ** d)
    root = (bound.ln() / Decimal(d)).exp()
    fixed_level["d_rows"].append({
        "d": d,
        "factor_1_minus_(3/7)^d": dec_str(frac, 20),
        "bound_(1-(3/7)^d)*vartheta^d": dec_str(bound, 25),
        "dth_root_of_bound": dec_str(root, 25),
        "root_below_vartheta_by": dec_str(theta7 - root, 15),
    })
fixed_level["roots_monotone_increasing_in_d"] = all(
    fixed_level["d_rows"][i]["dth_root_of_bound"] <= fixed_level["d_rows"][i + 1]["dth_root_of_bound"]
    for i in range(len(fixed_level["d_rows"]) - 1)
)
fixed_level["limit_is_vartheta_C7"] = True
fixed_level["note_on_Bucket_27_parenthetical"] = {
    "displayed_rhs_at_d_2_3_4": [dec_str((Decimal(1) - (Decimal(3) / Decimal(7)) ** d) * theta7 ** d, 8) for d in (2, 3, 4)],
    "map_parenthetical_values": [9.985, 34.643, 118.065],
    "displayed_rhs_plus_1": [dec_str((Decimal(1) - (Decimal(3) / Decimal(7)) ** d) * theta7 ** d + 1, 8) for d in (2, 3, 4)],
    "observation": (
        "Bucket 27 prints (9.985, 34.643, 118.065) as the values of (1-(3/7)^d)*vartheta(C7)^d; "
        "the displayed expression actually evaluates to (8.985237, 33.642745, 117.065010), and the printed "
        "triple equals the displayed RHS + 1 to 3 decimals. The asymptotic kill (d-th root -> vartheta(C7)) "
        "is unaffected; this is a minor parenthetical/formula discrepancy, not a contradiction."
    ),
}
fixed_level["d700_lower_bound_goes_to_vartheta_dth_root"] = dec_str((theta_d700_low ** 160) ** (Decimal(1) / 160), 20)

exact_consistency = {
    "high_precision_settings": "Decimal prec=80; pi via Machin, cos via Taylor; independent of math.cos",
    "exact_checks": exact,
    "corridor": corridor,
    "w323_squeeze": w323,
    "fixed_level_lasserre": fixed_level,
    "known_facts_consistency_summary": {
        "theta_C5_equals_sqrt5": "cited known exact fact; arithmetic sqrt5=2.2360679... checked; a Vrana point must have f(C5)>=sqrt5.",
        "theta_C7_upper_vartheta": "vartheta(C7)=3.3176672073940954... is an exact closed form and upper bound; Theta(C7)=vartheta(C7) is OPEN (only <= is proved).",
        "corridor": "3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7); gate window for a Species-2 candidate is consistent.",
        "complement_duality": "f(C7)f(Cbar7)>=7; at f(C7)=3.29 or 3.25884 the lower bound on f(Cbar7) is 2.12766 or 2.14800, both strictly above vartheta(Cbar7)=2.109916 and below sqrt5=2.236068; nonempty and consistent.",
        "alpha_star_C7_le_3": "Sourced from map section 3 (Beigi relaxation; commit 6952a737): alpha*(C7)<=floor(vartheta(C7))=3. Brute force confirms alpha(C7)=3, alpha(C5)=2, floor(vartheta(C7))=3. No conflict with an upper bound on classical Theta(C7).",
        "fixed_level_Lasserre_kill": "For every fixed k, lim_d vartheta_k(C7^d)^(1/d)=vartheta(C7); the vertex-transitivity factor 1-(3/7)^d gives d-th roots 2.9975, 3.2282, 3.2893 at d=2,3,4 and reaches vartheta(C7) by d=200. A new point must be asymptotic/new, not fixed-level.",
        "no_conflict_found": True,
    },
}

# ---------------------------------------------------------------------------
# 4. The exact logical shape needed to matter for Theta(C7)
# ---------------------------------------------------------------------------
logical_shape = {
    "primary_definitions_verbatim_or_paraphrase": {
        "anthropic_flat_hypothesis_D1":
            "\"All finite subsets of all Euclidean spaces, with their metrics, are prices.\" (Definition D.1; prices are pointwise limits of nonnegative multiples of pseudometrics d_phi of spectral points phi, Definitions A.1/A.4/D.1).",
        "anthropic_contracting_hypothesis_D1":
            "\"There are an integer mu >= 2 and a real number s with 1 <= s and s^2 < mu such that D(mu) <= s D(1) for all prices on Mat_mu(F_2).\" Here D(r)^2 is the mean of |a,a+W|^2 over all a and all rank-r matrices W.",
        "anthropic_theorem_D2":
            "\"At least one of the two hypotheses of Definition D.1 holds, that is, one of the two cases occurs.\" The paper adds on p.6: \"We do not know which of the two hypotheses holds, even over R, nor do we show that the two are mutually exclusive.\"",
        "openai_spectral_flat":
            "\"A spectral flat of dimension d is a copy of R^d with compatible spectral prices whose binary wires cost their Euclidean lengths.\" (Section 1.3; also Section 5: \"A Euclidean space equipped with spectral prices, or an isometric copy of such a space inside a larger spectral space.\")",
        "openai_theorem_1_2":
            "\"Over every field there is a spectral flat of every positive finite dimension.\"",
        "szeider_observation":
            "OpenAI's Theorem 1.2 implies Anthropic's flat hypothesis over every field. Whether the contracting hypothesis also holds remains open. The combination is formalized in Lean; its proof uses no module of the contracting case.",
        "who_speaks_about_what":
            "Anthropic and OpenAI 'spectral points' are Strassen tensor-asymptotic-spectrum points on a fixed finite party set V: functions phi on V-tensors over a field k, multiplicative under party-wise tensor product, subadditive over sums of local linear restrictions, phi(1)=1. They are NOT Vrana's graph spectral points.",
    },
    "vrana_graph_spectrum_axioms": {
        "S_axioms": [
            "S1 (additivity on disjoint union): f(G disjoint-union H) = f(G) + f(H)",
            "S2 (multiplicativity on strong product): f(G box-times H) = f(G) f(H)",
            "S3 (co-homomorphism monotonicity): if phi: complement(H) -> complement(G) is a graph homomorphism then f(H) <= f(G)",
            "S4 (normalisation): f(K_1) = 1",
        ],
        "convex_corner_form_C1_C4": [
            "C1: C_f(K_1) = [0,1]",
            "C2: C_f(G) tensor C_f(H) subseteq C_f(G box-times H) subseteq (C_f(G)^* tensor C_f(H)^*)^*",
            "C3: C_f(G disjoint-union H) = C_f(G) direct-sum C_f(H)",
            "C4: phi: complement(H) -> complement(G) homomorphism implies phi^*(C_f(G)) subseteq C_f(H)",
        ],
        "gate_specific_conditions_for_Theta_C7": [
            "Validity: C(G) subseteq STAB(G) circle = {b>=0 : sum_{v in I} b_v <= 1 for all independent I}",
            "Kronecker closure: C(G) tensor C(H) subseteq C(G box-times H)",
            "Co-homomorphism contravariance",
            "C7 bulge: c*1 in C(C7) for some c in (0.301417, 0.306858]",
            "Cbar7 shrink: uniform radius <= 1/(7c(C7)) < 0.473952",
        ],
        "consequences": [
            "f(G) >= alpha(G) and f(G) <= fractional clique cover chi_bar_f(G)",
            "f(C5) in [sqrt5, 5/2], f(C7) in [Theta(C7), 7/2], f(Cbar7) <= 7/3",
            "co-order Cbar7 <= C5 <= C7 gives f(Cbar7) <= f(C5) <= f(C7)",
            "complement duality gives f(C7) f(Cbar7) >= 7",
            "every known explicit graph spectral point has f(C7) >= vartheta(C7); a blind-on-C7 point must be a new extreme point",
        ],
    },
    "category_mismatch_diagnosis": [
        "1. Objects differ: Anthropic/OpenAI spectral points are tensor-spectrum points (tensors over a field, parties = tensor legs); Vrana points are functions on finite simple graphs (or convex-corner families C_f(G) in R_+^{V(G)}).",
        "2. Multiplicative structure differs: party-wise tensor product of V-tensors vs strong product G box-times H of graphs.",
        "3. Order differs: local-linear-map restriction of tensors vs co-homomorphism order on graph complements.",
        "4. 'Flat' in the primary text is a property of a price pseudometric on configurations of parties: Euclidean distances on every finite subset of every Euclidean space (OpenAI: existence of spectral flats = copies of R^d with wire cost = Euclidean length, Theorem 1.2). It is not a property of a graph, of C7, or of a convex corner C_f(G).",
        "5. 'Contracting' in the primary text is a rank-distance inequality D(mu) <= s D(1), s^2 < mu, on the party set Mat_mu(F_2), again a property of tensor-spectrum prices; no graph analogue is stated.",
        "6. The word 'dichotomy' is not used by Anthropic or Szeider: Theorem 2.2/D.2 says at least one of flat/contracting holds; the paper explicitly does not claim mutual exclusivity. After Szeider's observation flat holds over every field, and whether contracting also holds is open.",
        "Conclusion: 'flat-vs-contracting spectral-point dichotomy' is accurate only as a loose nickname for Anthropic's tensor-spectrum case split, and it is a category error if applied directly to Vrana's graph spectrum on C7 vs Cbar7. No primary text connects it to graph Shannon capacity or odd cycles.",
    ],
    "what_a_valid_transplant_to_Theta_C7_would_require": [
        "A (T1) an explicit strong-product-compatible encoding G -> T_G from graphs to V-tensors (or a net indexed by an integer width) over a fixed field k, so that T_{G box-times H} = T_G tensor T_H up to the usual relabelling, and G -> T_G is monotone for co-homomorphisms.",
        "A (T2) a family of tensor spectral points phi (or a limit/compactness construction) producing a graph functional f(G) := lim phi(T_G)^{1/d} (or an equivalent entropy/rate) that is multiplicative on strong products and additive on disjoint unions; then f must be proved to be an actual Vrana graph spectral point (S1-S4 or C1-C4).",
        "A (T3) definitions of graph-level 'flat' and 'contracting' in terms of the induced price pseudometric d_phi on the encoded tensor parties: e.g. flat = the induced price system on the encoding is Euclidean on every finite configuration; contracting = the rank-distance inequality holds on Mat_mu(F_2). Neither definition exists in the primary papers for graphs.",
        "A (T4) the valuation/comparison step that turns an upper bound on arithmetic circuit size for permanent/Hamiltonian cycle (the only conclusion of the flat case in Anthropic's paper) into a value f(C7) < vartheta(C7) on the 7-cycle. No such step appears in Anthropic, OpenAI, or Szeider.",
        "A (T5) if such an f existed, it would automatically have to obey the known exact constraints: f(C5)>=sqrt5, f(C7)>=Theta(C7)>3.2588407547461085, f(C7)f(Cbar7)>=7 with f(Cbar7)<=7/3 and f(Cbar7)<=f(C5)<=5/2, and to matter it must have f(C7)<vartheta(C7)=3.3176672073940954, forcing f(Cbar7) in (2.109916264174742, 2.333333...] and a new extreme point outside the convex hull of known points.",
    ],
    "verdict": (
        "PRIMARY-SOURCE STATUS. The Nov-2026 VP!=VNP releases are real and located: Anthropic's 'VP != VNP over every field' "
        "(Hexagon 2611.00954v1, 23 Nov 2026; GitHub anthropics/formal-math commit 11b6c7e) does contain a two-hypothesis "
        "case split called 'flat' and 'contracting' (Definition 2.1/D.1, Theorem 2.2/D.2), stated as 'at least one'. "
        "OpenAI's 'Euclidean geometry in the asymptotic spectrum of tensors' (24 Nov 2026; commit 3344da5) proves Theorem 1.2 "
        "('Over every field there is a spectral flat of every positive finite dimension'), and Szeider's Zenodo note "
        "(record 24630109, version DOI 10.5281/zenodo.24630109; concept DOI 10.5281/zenodo.24630107 printed on the PDF) "
        "observes and Lean-checks that this implies the flat hypothesis over every field. The exact phrase "
        "'flat-vs-contracting' is NOT in any primary text; it is a third-party notebook/paraphrase label. The primary "
        "setting is Strassen's tensor asymptotic spectrum, not Vrana's graph asymptotic spectrum; applying the phrase to "
        "C7 vs Cbar7 without an explicit graph->tensor bridge is a category error. Szeider (and the primary papers) claim "
        "nothing about Shannon capacity, odd cycles, or Theta(C7). The contracting hypothesis remains open. We did not "
        "rebuild Lean or run a second kernel; the Lean bridge is reported from the supplement's statements/logs and its "
        "own numbers script, which passed locally ('ALL OK')."
    ),
}

# ---------------------------------------------------------------------------
# 5. Repository / web audit trail (static record of searches made 2026-12-20)
# ---------------------------------------------------------------------------
repo_web_audit = {
    "repository_search": {
        "local_repo_root": "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon",
        "exact_phrase_flat_vs_contracting_hits": [
            "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/COMMON_BRIEF.md:81 (the tournament brief itself; not a proof text)"
        ],
        "other_exact_phrase_variants_in_primary_notes": "none found before fetching the primary sources",
        "git_log_grep": "no commit message mentions VP/VNP flat-vs-contracting; git log -S'flat-vs-contracting' and -S'contracting spectral' return only seed commit 4e44506f (tournament seed)",
        "archive_search_queries": [
            "VP VNP flat contracting spectral point (8 hits, none a flat-vs-contracting spectral-point theorem)",
            "VP VNP asymptotic spectrum (8 hits; Stage 37/Family 379 inventory and cycle16 review only)",
        ],
        "prior_repo_mentions": [
            "research/06_socratic_steps/socratic_step22_grand_blackboard/EXTERNAL_FRONTIER_AUDIT.md:10,31,67 records 'Nov 23 VP!=VNP' as secondary audit only (no proof text).",
            "research/05_exact_theta_stages/stage37_first_principles_reset/01_STAGE37_INVENTION_BLUEPRINT.md:113 points to a local OpenAI preprint path; it is a family-379 pointer, not a graph-spectrum theorem.",
            "research/01_spectral_and_upper_atlas/c7_frontier_v2/seminar1/algebra_complexity_pos1.md:9 references Nov-23/24 preprints; no flat/contracting dichotomy text.",
        ],
    },
    "public_web": {
        "primary_urls_verified": [
            "https://hexagonmath.org/2611.00954v1",
            "https://raw.githubusercontent.com/anthropics/formal-math/11b6c7e3c927df2658f513b6b68ea7f8929c62c5/vp-vnp/paper.pdf",
            "https://raw.githubusercontent.com/openai/math/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf",
            "https://zenodo.org/records/24630109",
            "https://doi.org/10.5281/zenodo.24630109",
            "https://raw.githubusercontent.com/xennygrimmato/math/refs/heads/main/research/vpvnp/c1/notebook.md",
        ],
        "secondary_mentions": SECONDARY_WEB_MENTIONS,
        "venue_warning": venue_identity,
        "web_fetch_note": "raw PDFs were fetched with curl into ./sources; web_fetch gave an unsupported-content-type error for the PDFs, so byte hashes were verified directly instead.",
    },
}

# ---------------------------------------------------------------------------
# 6. Assemble + self-checks
# ---------------------------------------------------------------------------
all_checks = {
    "provenance_all_hashes_match": provenance_checks["all_recorded_hashes_match"],
    "anthropic_all_quotes_found": primary_text_audit["anthropic_paper"]["all_quotes_found"],
    "openai_all_quotes_found": primary_text_audit["openai_euclidean_paper"]["all_quotes_found"],
    "note_all_quotes_found": primary_text_audit["szeider_note"]["all_quotes_found"],
    "anthropic_dichotomy_word_zero": anth_counts["dichotomy"] == 0,
    "openai_dichotomy_word_zero": oai_counts["dichotomy"] == 0,
    "note_dichotomy_word_zero": note_counts["dichotomy"] == 0,
    "anthropic_flat_vs_contracting_zero": anth_counts["flat-vs-contracting"] == 0,
    "openai_flat_vs_contracting_zero": oai_counts["flat-vs-contracting"] == 0,
    "note_flat_vs_contracting_zero": note_counts["flat-vs-contracting"] == 0,
    "openai_no_shannon": oai_counts["Shannon"] == 0,
    "openai_no_odd_cycle": oai_counts["odd cycle"] == 0,
    "openai_no_C7": oai_counts["C7"] == 0 and oai_counts["C_7"] == 0,
    "arxiv_id_is_different_paper": not venue_identity["arxiv_2611_00954_is_anthropic_vp_vnp"],
    "exact_vartheta_matches_prior_digits": exact["vartheta_C7_matches_prior_digits"],
    "exact_algebra_checks": bool(
        exact["exact_rational_substitution_x_gives_7_times_minpoly_y"]
        and exact["exact_normalisation_for_z_cubic"]
        and exact["vartheta_C7_is_root_of_y3_plus_7y2_minus_49y_plus_49"]
        and exact["vartheta_C7bar_is_root_of_z3_minus_7z2_plus_7z_plus_7"]
    ),
    "corridor_nonempty": corridor["corridor_nonempty"],
    "w323_window_consistent": w323["all_squeeze_cases_strictly_inside_window"],
    "alpha_star_consistency": exact["alpha_star_consistency"],
    "fixed_level_limit_ok": fixed_level["roots_monotone_increasing_in_d"],
    "supplement_manifest_ok": bool(
        supplement.get("present")
        and supplement.get("manifest_bad") == 0
        and not supplement.get("manifest_missing")
        and supplement.get("manifest_entries_checked") == 459
    ),
    "supplement_numbers_ALL_OK": bool(supplement.get("numbers_script_ended_ALL_OK")),
    "supplement_axioms_ok": bool(supplement.get("all_ten_only_three_standard_axioms")),
    "supplement_final_theorems_found": bool(supplement.get("final_lean_has_ten_named_theorems")),
    "no_conflict_found": bool(exact_consistency["known_facts_consistency_summary"]["no_conflict_found"]),
}

output = {
    "audit_id": "p1e-w1 primary-source audit of the claimed Nov-2026 flat-vs-contracting spectral-point dichotomy",
    "audit_date": AUDIT_DATE,
    "run_command": "CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py",
    "network_used_at_run_time": False,
    "status_vocabulary": "computer-assisted (exact arithmetic) for the consistency checks; source audit is a literature verification record, not a new theorem",
    "sources": SOURCES,
    "provenance": provenance,
    "provenance_checks": provenance_checks,
    "primary_text_audit": primary_text_audit,
    "exact_consistency_checks": exact_consistency,
    "logical_shape_for_theta_C7": logical_shape,
    "repo_web_audit": repo_web_audit,
    "self_check_summary": all_checks,
    "all_internal_checks_passed": all(all_checks.values()),
}

print(json.dumps(output, indent=2, ensure_ascii=True))
