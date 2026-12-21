#!/usr/bin/env python3
"""p1f-w1 primary-source verification audit + independent exact/numerical calibration.

Run from anywhere:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

What it does
------------
1. Retrieval audit: records every URL / query / command used to reach the claimed
   Nov-2026 VP != VNP source material (HTTP statuses, sizes, outcomes), including
   the dead arXiv id and the local-archive_search failure on this Mac.
2. Hash verification: for every locally downloaded primary file under sources/primary/
   it computes SHA256 and, where a GitHub contents listing was saved, verifies the
   Git blob SHA1 against the pinned commit listing.
3. Phrase audit: searches the primary LaTeX / PDF-extract corpora for the claimed
   "flat-vs-contracting spectral-point dichotomy" wording and related terms.
4. Quote verification: locates each verbatim quote in its cited primary file and
   reports the line range (whitespace-normalised matching).
5. Independent exact/numerical checks of the constants actually present in the
   primary texts:
     - flat Euclidean triangle: shared-label rate W = half perimeter, ratio P/W = 2;
     - unit-arm metric tripod: pairwise tip distances 2, perimeter 6,
       D_*(1,1,1) = 3 - 1/3 = 8/3, ratio 6/(8/3) = 9/4;
     - the unit tripod is non-Euclidean: its tip Gram matrix has eigenvalue -1;
     - Gaussian mean-width Monte Carlo check of W = P/2 for triangles;
     - C7 / Cbar7 Lovasz-theta calibration from the 7x7 adjacency matrices.

Only stdlib + numpy are used.  No network access is performed by this script; all
network evidence is recorded as static audit data from the session.
"""
from __future__ import annotations

import hashlib
import json
import math
import platform
import re
import sys
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
OUT_PATH = ROOT / "output.json"

# ---------------------------------------------------------------------------
# Pinned commits verified during the session (HTTP 200 GitHub API / ls-remote)
# ---------------------------------------------------------------------------
OPENAI_MAIN_SHA = "25d68c071b4859f800ddbe07a3d51f37830104d2"
OPENAI_MAIN_DATE = "2026-12-20T01:19:35Z"
OPENAI_PINNED_SHA = "3344da59991ed94f9ba711217b29c1d760badfa6"
ANTHROPIC_PINNED_SHA = "11b6c7e3c927df2658f513b6b68ea7f8929c62c5"
ANTHROPIC_PINNED_DATE = "2026-11-23T21:43:48Z"

# ---------------------------------------------------------------------------
# Static retrieval audit (all performed in this session; see logs/)
# ---------------------------------------------------------------------------
RETRIEVAL_AUDIT = [
    {
        "id": "net-raw-openai-readme",
        "kind": "http_get",
        "tool": "curl",
        "url": "https://raw.githubusercontent.com/openai/math/main/README.md",
        "http_status": 200,
        "bytes": 4417,
        "stored": "sources/raw_openai_README.md",
        "outcome": "success: openai/math README ('manuscripts and supporting proof artifacts produced by an unnamed internal OpenAI model')",
    },
    {
        "id": "net-api-openai-root",
        "kind": "http_get",
        "tool": "curl",
        "url": "https://api.github.com/repos/openai/math/contents/",
        "http_status": 200,
        "bytes": 7632,
        "stored": "sources/api_openai_root.json",
        "outcome": "success: repository root listing",
    },
    {
        "id": "net-api-openai-main-commit",
        "kind": "http_get",
        "tool": "curl",
        "url": "https://api.github.com/repos/openai/math/commits/main",
        "http_status": 200,
        "stored": "sources/api_openai_main_commit.json",
        "outcome": f"success: main HEAD = {OPENAI_MAIN_SHA}, committer date {OPENAI_MAIN_DATE}",
    },
    {
        "id": "net-git-ls-remote",
        "kind": "command",
        "tool": "git ls-remote https://github.com/openai/math.git HEAD",
        "http_status": "n/a",
        "outcome": f"exit 0; HEAD = {OPENAI_MAIN_SHA}",
    },
    {
        "id": "net-gh-cli",
        "kind": "command",
        "tool": "gh api repos/openai/math --jq .full_name",
        "http_status": "n/a",
        "outcome": "exit 0; printed 'openai/math' (gh CLI has network access)",
    },
    {
        "id": "net-api-openai-preprints",
        "kind": "http_get",
        "tool": "curl",
        "url": "https://api.github.com/repos/openai/math/contents/preprints",
        "http_status": 200,
        "bytes": 918881,
        "stored": "sources/api_openai_preprints.json",
        "outcome": "success: 787 directory entries; family-379 preprint folders located",
    },
    {
        "id": "net-api-pinned-listings",
        "kind": "http_get",
        "tool": "curl",
        "url": "https://api.github.com/repos/openai/math/contents/preprints/<six family-379 folders>?ref=" + OPENAI_PINNED_SHA,
        "http_status": 200,
        "stored": "sources/gh/{VP-and-VNP-are-different,Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors,The-matrix-multiplication-exponent-is-nine-fourths,Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent,Paths-trees-and-grids-separate-Valiants-hierarchy,An-exponential-bound-for-sunflowers}.json",
        "outcome": "success at cited commit 3344da5 (6/6 HTTP 200)",
    },
    {
        "id": "net-raw-pinned-sources",
        "kind": "http_get",
        "tool": "curl",
        "url": f"https://raw.githubusercontent.com/openai/math/{OPENAI_PINNED_SHA}/preprints/<folder>/build/<file> and .../README.md",
        "http_status": 200,
        "stored": "sources/primary/{vpvnp,euclid,circuit,nine_fourths,paths,sunflowers}/",
        "outcome": "success: 25 euclid + 26 circuit + 2 vpvnp + 29 nine-fourths build files + READMEs; all Git blob SHAs matched the API listings",
    },
    {
        "id": "net-anthropic-commit",
        "kind": "http_get",
        "tool": "curl",
        "url": f"https://api.github.com/repos/anthropics/formal-math/commits/{ANTHROPIC_PINNED_SHA}",
        "http_status": 200,
        "stored": "sources/gh/anthropic_commit_11b6c7e.json",
        "outcome": f"success: {ANTHROPIC_PINNED_SHA}, committer date {ANTHROPIC_PINNED_DATE}",
    },
    {
        "id": "net-anthropic-raw",
        "kind": "http_get",
        "tool": "curl",
        "url": f"https://raw.githubusercontent.com/anthropics/formal-math/{ANTHROPIC_PINNED_SHA}/vp-vnp/{{README.md,paper.pdf,Statement.lean,Paper.lean}}",
        "http_status": 200,
        "stored": "sources/primary/anthropic/",
        "outcome": "success; paper.pdf 1,023,554 bytes, SHA256 882f5eefb1e067cc8c99ddfe660c10d1d67f9fcee7b69364bd0bab06c0c1f97c (matches same-pod sibling cache)",
    },
    {
        "id": "net-hexagon",
        "kind": "http_get",
        "tool": "curl",
        "url": "https://hexagonmath.org/2611.00954v1",
        "http_status": 200,
        "bytes": 176161,
        "stored": "sources/gh/hexagon_2611.00954v1.html",
        "outcome": "success: HTML title 'VP $\\neq$ VNP over every field · Hexagon' (the real preprint host of 2611.00954v1)",
    },
    {
        "id": "net-arxiv-2611.00954",
        "kind": "http_get",
        "tool": "curl",
        "url": "https://arxiv.org/abs/2611.00954",
        "http_status": 200,
        "bytes": 40096,
        "stored": "sources/gh/arxiv_2611.00954_abs.html",
        "outcome": "WRONG PAPER on arXiv: title '[2611.00954] Spontaneous Chirality and Collective Chern Bands in a Dipole-Conserving Bose System'. The Anthropic paper's 2611.00954v1 is a Hexagon preprint, not an arXiv paper.",
    },
    {
        "id": "net-zenodo-note",
        "kind": "http_get",
        "tool": "curl",
        "url": "https://zenodo.org/records/24630109/files/vpvnp_note.pdf?download=1 (DOI 10.5281/zenodo.24630107 redirects to record 24630109)",
        "http_status": 200,
        "bytes": 291904,
        "stored": "sources/external/szeider_note.pdf",
        "outcome": "success: Szeider (2026-11-28) note 'Combining Anthropic's proof of VP != VNP with OpenAI's spectral flats: the flat case holds, and the lower bound is quantified'",
    },
    {
        "id": "net-arxiv-followup",
        "kind": "http_get",
        "tool": "curl",
        "url": "https://arxiv.org/abs/2611.38525",
        "http_status": 200,
        "bytes": 43184,
        "stored": "sources/web/https:__arxiv_org_abs_2611.38525.html",
        "outcome": "success: follow-up 'Asymptotic Spectral Geometry and the Complexity of Tensors' (cites the Flat hypothesis of Anthropic Def. D.1 and the OpenAI spectral flats theorem); secondary, not needed for the verdict",
    },
    {
        "id": "web-search",
        "kind": "web_search",
        "tool": "web_search",
        "url": "queries: 'VP VNP November 2026 openai math'; 'flat contracting spectral point VP VNP'; 'Euclidean geometry asymptotic spectrum tensors'; 'OpenAI VP and VNP are different November 23 2026'",
        "http_status": "n/a",
        "outcome": "returned 10 sources incl. Zenodo 24630109 (Szeider), arXiv 2611.38525 follow-up, New Scientist, 36kr, kepuchina, Chinese technical press; none contradict the primary texts found on GitHub",
    },
    {
        "id": "remote-archive-search",
        "kind": "command",
        "tool": "ssh -o BatchMode=yes wick 'cd /home/callard/shannon && ... archive_search.py <query>'",
        "http_status": "n/a",
        "outcome": "exit 0 for 6 queries (5 plain, 1 --all); each returned 8 hits, mostly unrelated C7 uses of flat/spectral/contraction; the only relevant hit is the in-repo secondary note c7_frontier_v2/seminar1/algebra_complexity_pos1.md. Log: logs/archive_search_remote.log",
    },
    {
        "id": "local-archive-search",
        "kind": "command",
        "tool": "python3 -B -W error scripts/archive_search.py 'flat contracting spectral point' (from repo root)",
        "http_status": "n/a",
        "outcome": "FAILS on macOS as warned: FileNotFoundError: '/System/Volumes/Data/home/callard/shannon/.agents/state' (hardcoded Linux path). Not used; remote index used instead.",
    },
    {
        "id": "openai-git-clone",
        "kind": "not_performed",
        "tool": "git clone --depth 1 https://github.com/openai/math",
        "http_status": "n/a",
        "outcome": "not needed: git ls-remote + GitHub API contents + raw.githubusercontent.com downloads at pinned commit gave the full primary LaTeX",
    },
]

# ---------------------------------------------------------------------------
# Text helpers
# ---------------------------------------------------------------------------
def read_text(path: Path) -> str:
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        return fh.read()


def read_bytes(path: Path) -> bytes:
    with open(path, "rb") as fh:
        return fh.read()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def git_blob_sha1(data: bytes) -> str:
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def whiten(s: str) -> str:
    """Remove all whitespace (for robust matching against LaTeX/PDF text)."""
    return re.sub(r"\s+", "", s)


def locate_quote(text: str, quote: str):
    """Whitespace-insensitive substring search; returns 1-based line range or None."""
    q = whiten(quote)
    chars = []
    lines = []
    ln = 1
    for ch in text:
        if ch == "\n":
            ln += 1
            continue
        if not ch.isspace():
            chars.append(ch)
            lines.append(ln)
    hay = "".join(chars)
    pos = hay.find(q)
    if pos < 0:
        return None
    return [lines[pos], lines[pos + len(q) - 1]]


# ---------------------------------------------------------------------------
# Hash verification against saved GitHub API listings
# ---------------------------------------------------------------------------
def load_json(rel: str):
    with open(ROOT / rel, "r", encoding="utf-8") as fh:
        return json.load(fh)


def verify_listing(short: str, listing_rel: str, build_subdir: str | None):
    """Verify downloaded files against the Git blob SHAs in an API contents listing."""
    listing = load_json(listing_rel)
    if isinstance(listing, dict):
        return {"listing": listing_rel, "error": listing.get("message", "not a listing"), "files": [], "mismatches": []}
    files = []
    mismatches = []
    for entry in listing:
        if entry.get("type") != "file":
            continue
        name = entry["name"]
        if build_subdir is not None:
            # top-level listing: verify only README.md if we downloaded it at top level
            p = ROOT / "sources" / "primary" / short / name
            if name == "paper.pdf" and short != "anthropic":
                continue
        else:
            p = ROOT / "sources" / "primary" / short / (build_subdir or "build") / name
        if not p.is_file():
            continue
        data = read_bytes(p)
        blob = git_blob_sha1(data)
        ok = blob == entry.get("sha")
        files.append(
            {
                "path": str(p.relative_to(ROOT)),
                "bytes": len(data),
                "sha256": sha256_bytes(data),
                "git_blob_sha1": blob,
                "api_git_blob_sha1": entry.get("sha"),
                "match": ok,
            }
        )
        if not ok:
            mismatches.append(str(p.relative_to(ROOT)))
    return {"listing": listing_rel, "n_files": len(files), "n_mismatch": len(mismatches), "mismatches": mismatches, "files": files}


def hash_audit():
    audit = {}
    audit["openai_vpvnp_build"] = verify_listing("vpvnp", "sources/gh/vpvnp_build.json", None)
    audit["openai_euclid_build"] = verify_listing("euclid", "sources/gh/euclid_build.json", None)
    audit["openai_circuit_build"] = verify_listing("circuit", "sources/gh/circuit_build.json", None)
    audit["openai_nine_fourths_build"] = verify_listing("nine_fourths", "sources/gh/nine_build.json", None)
    # Top-level READMEs (from the per-preprint listings)
    readme_map = {
        "openai_vpvnp_readme": ("vpvnp", "sources/gh/VP-and-VNP-are-different.json"),
        "openai_euclid_readme": ("euclid", "sources/gh/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors.json"),
        "openai_circuit_readme": ("circuit", "sources/gh/Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent.json"),
        "openai_nine_fourths_readme": ("nine_fourths", "sources/gh/The-matrix-multiplication-exponent-is-nine-fourths.json"),
        "openai_paths_readme": ("paths", "sources/gh/Paths-trees-and-grids-separate-Valiants-hierarchy.json"),
        "openai_sunflowers_readme": ("sunflowers", "sources/gh/An-exponential-bound-for-sunflowers.json"),
    }
    for key, (short, listing_rel) in readme_map.items():
        listing = load_json(listing_rel)
        exp = next((e.get("sha") for e in listing if e.get("name") == "README.md"), None)
        p = ROOT / "sources" / "primary" / short / "README.md"
        if p.is_file():
            data = read_bytes(p)
            blob = git_blob_sha1(data)
            audit[key] = {
                "path": str(p.relative_to(ROOT)),
                "bytes": len(data),
                "sha256": sha256_bytes(data),
                "git_blob_sha1": blob,
                "api_git_blob_sha1": exp,
                "match": blob == exp,
            }
        else:
            audit[key] = {"path": str(p.relative_to(ROOT)), "error": "missing"}
    # Anthropic files
    anth_listing = load_json("sources/gh/anthropic_vpvnp.json")
    anth_entries = {e["name"]: e["sha"] for e in anth_listing if isinstance(anth_listing, list) and e.get("type") == "file"}
    anth_files = []
    for name in ["README.md", "paper.pdf", "Statement.lean", "Paper.lean"]:
        p = ROOT / "sources" / "primary" / "anthropic" / name
        data = read_bytes(p)
        blob = git_blob_sha1(data)
        anth_files.append(
            {
                "path": str(p.relative_to(ROOT)),
                "bytes": len(data),
                "sha256": sha256_bytes(data),
                "git_blob_sha1": blob,
                "api_git_blob_sha1": anth_entries.get(name),
                "match": blob == anth_entries.get(name),
            }
        )
    audit["anthropic_vpvnp_files"] = {"listing": "sources/gh/anthropic_vpvnp.json", "files": anth_files}
    # openai/math root README against root listing
    root_listing = load_json("sources/api_openai_root.json")
    exp_root = next((e.get("sha") for e in root_listing if e.get("name") == "README.md"), None)
    p = ROOT / "sources" / "raw_openai_README.md"
    data = read_bytes(p)
    audit["openai_root_readme"] = {
        "path": "sources/raw_openai_README.md",
        "bytes": len(data),
        "sha256": sha256_bytes(data),
        "git_blob_sha1": git_blob_sha1(data),
        "api_git_blob_sha1": exp_root,
        "match": git_blob_sha1(data) == exp_root,
    }
    # External secondary note PDF + our own pypdf extract
    for key, rel in [
        ("szeider_note_pdf", "sources/external/szeider_note.pdf"),
        ("anthropic_paper_pypdf_txt", "sources/primary/anthropic/paper_pypdf.txt"),
        ("szeider_note_pypdf_txt", "sources/external/szeider_note_pypdf.txt"),
    ]:
        p = ROOT / rel
        data = read_bytes(p)
        audit[key] = {"path": rel, "bytes": len(data), "sha256": sha256_bytes(data)}
    return audit


# ---------------------------------------------------------------------------
# In-repo secondary files (hashes + phrase checks)
# ---------------------------------------------------------------------------
def repo_root() -> Path:
    p = ROOT
    for _ in range(12):
        if (p / "research").is_dir() and (p / "lakefile.toml").is_file():
            return p
        p = p.parent
    return ROOT.parents[9]


IN_REPO_FILES = [
    "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/COMMON_BRIEF.md",
    "research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md",
    "research/01_spectral_and_upper_atlas/c7_frontier_v2/seminar1/algebra_complexity_pos1.md",
    "research/07_mechanism_campaigns/c7_discovery_lab/OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md",
    "research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md",
]


def in_repo_audit():
    rr = repo_root()
    out = []
    for rel in IN_REPO_FILES:
        p = rr / rel
        if p.is_file():
            data = read_bytes(p)
            out.append({"path": rel, "bytes": len(data), "sha256": sha256_bytes(data), "exists": True})
        else:
            out.append({"path": rel, "exists": False, "resolved_repo_root": str(rr)})
    return out


# ---------------------------------------------------------------------------
# Phrase audit across primary corpora
# ---------------------------------------------------------------------------
TERMS = [
    "flat-vs-contracting",
    "flat vs contracting",
    "flat vs. contracting",
    "contracting spectral point",
    "contracting spectral-point",
    "non-Euclidean",
    "tripod",
    "CAT(0)",
    "spectral flat",
    "spectral flats",
    "contracting",
    "flat",
    "hinge",
    "strict shortening",
    "strict-saving",
    "mean width",
    "spectral point",
    "spectral points",
]


def count_term(text: str, term: str) -> int:
    low = text.lower()
    t = term.lower()
    if re.fullmatch(r"[a-z]+", t):
        # whole-word, case-insensitive
        return len(re.findall(r"(?<![a-z])" + re.escape(t) + r"(?![a-z])", low))
    return low.count(t)


def phrase_audit():
    corpora = {
        "openai_vpvnp_latex": [ROOT / "sources/primary/vpvnp/build/Paper.tex"],
        "openai_euclid_latex": sorted((ROOT / "sources/primary/euclid/build").glob("*.tex")),
        "openai_nine_fourths_latex": sorted((ROOT / "sources/primary/nine_fourths/build").glob("*.tex")),
        "openai_circuit_latex": sorted((ROOT / "sources/primary/circuit/build").glob("*.tex")),
        "anthropic_pdf_extract": [ROOT / "sources/primary/anthropic/paper_pypdf.txt"],
        "szeider_secondary_note": [ROOT / "sources/external/szeider_note_pypdf.txt"],
    }
    out = {}
    for corpus, paths in corpora.items():
        text = "\n".join(read_text(p) for p in paths if p.is_file())
        out[corpus] = {
            "n_files": len([p for p in paths if p.is_file()]),
            "chars": len(text),
            "terms": {t: count_term(text, t) for t in TERMS},
        }
    # in-repo secondary notes: where the phrase actually occurs
    rr = repo_root()
    for rel in [
        "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/COMMON_BRIEF.md",
        "research/01_spectral_and_upper_atlas/c7_frontier_v2/seminar1/algebra_complexity_pos1.md",
    ]:
        p = rr / rel
        if p.is_file():
            text = read_text(p)
            out["in_repo_secondary::" + p.name] = {
                "n_files": 1,
                "chars": len(text),
                "terms": {t: count_term(text, t) for t in ["flat-vs-contracting", "flat vs contracting", "contracting", "tripod", "CAT(0)", "flat"]},
            }
    return out


# ---------------------------------------------------------------------------
# Verbatim quotes (whitespace-insensitive match; line range reported)
# ---------------------------------------------------------------------------
QUOTES = [
    # --- OpenAI, "VP and VNP are different" (Nov 23 2026), build/Paper.tex at 3344da5 ---
    {
        "id": "vp_abstract_trade",
        "path": "sources/primary/vpvnp/build/Paper.tex",
        "quote": "The proof trades two kinds of hardness against one another: the rigidity of tensor networks priced in Euclidean space, and the ability to diagonalize even against degenerating nonuniform circuits by replaying their computations inside a wire budget.",
    },
    {"id": "vp_hinge_sentence", "path": "sources/primary/vpvnp/build/Paper.tex", "quote": "We organize the proof around that hinge."},
    {"id": "vp_shortening_def", "path": "sources/primary/vpvnp/build/Paper.tex", "quote": "A strict shortening is a finite sum identity for this tensor over a field, using $A$ networks in the ball each of cost $\\le w$ where"},
    {"id": "vp_no_shortening_case", "path": "sources/primary/vpvnp/build/Paper.tex", "quote": "Suppose no strict shortening works (any $D,m$) over an algebraically closed field."},
    {"id": "vp_stretch_theorem", "path": "sources/primary/vpvnp/build/Paper.tex", "quote": "If a strict shortening exists in the characteristic over consideration (which may be zero), then the border cost in Theorem~\\ref{thm:separation} exceeds $2^{n^\\sigma}$, some $\\sigma>0$, for all sufficiently large $n$."},
    {"id": "vp_border_zariski", "path": "sources/primary/vpvnp/build/Paper.tex", "quote": "By this we mean that we may take coefficient-wise limits of circuits, in the sense of Zariski closure over the algebraic closure."},
    {"id": "vp_cartier", "path": "sources/primary/vpvnp/build/Paper.tex", "quote": "Cartier operators in positive characteristic are key to this step, even if we began in characteristic zero."},
    {"id": "vp_separation_theorem", "path": "sources/primary/vpvnp/build/Paper.tex", "quote": "Over every field, border circuits for $f_n$ require $\\exp(\\Omega((\\log n)^{5/4}))$ gates."},
    # --- OpenAI, "Euclidean geometry in the asymptotic spectrum of tensors" (Nov 24 2026) ---
    {"id": "euclid_thm_main", "path": "sources/primary/euclid/build/intro.tex", "quote": "Let \\(k\\) be any field and \\(K\\) any real Hilbert space. There is a compatible assignment \\(H(T;x)\\) to every tensor over \\(k\\) and every placement \\(x=(x_1,\\ldots,x_r)\\) of its indices in \\(K\\) with the following properties."},
    {"id": "euclid_thm_flats", "path": "sources/primary/euclid/build/intro.tex", "quote": "Over every field there is a spectral flat of every positive finite dimension."},
    {"id": "euclid_thm_geometry", "path": "sources/primary/euclid/build/curvature.tex", "quote": "Every complete geodesic spectral space $X$ is $\\operatorname{CAT}(0)$. In particular every spectral space embeds with prices in such a space, called below a \\emph{Hadamard spectral space}."},
    {"id": "euclid_flatlaw", "path": "sources/primary/euclid/build/ew.tex", "quote": "Suppose $\\mathbb R^D$ embeds isometrically in a spectral space. For every nonempty finite set $V\\subseteq\\mathbb R^D$, the price of its binary diagonal is $\\delta(V)=W(V)$. Consequently the price of a common $q$-valued label on $V$ is $(\\log q)W(V)$."},
    {"id": "euclid_half_perimeter", "path": "sources/primary/euclid/build/ew.tex", "quote": "Averaging gives $W(K)=\\tfrac12\\operatorname{per}(K)$"},
    {"id": "euclid_closure_lemma", "path": "sources/primary/euclid/build/prices.tex", "quote": "In a fixed finite tensor format, if $H(U;x)\\le B$ for all nonzero $U$ in a set $\\mathcal A$, the same bound holds at every nonzero point of its Zariski closure."},
    {"id": "euclid_largest_flat", "path": "sources/primary/euclid/build/intro.tex", "quote": "Assume there is a largest flat."},
    {"id": "euclid_cube_exclusion", "path": "sources/primary/euclid/build/intro.tex", "quote": "A configuration approaching the corners of a Euclidean \\((k+1)\\)-cube could be filled in, rescaled, and passed to a limit to give a larger flat."},
    {"id": "euclid_ports", "path": "sources/primary/euclid/build/intro.tex", "quote": "Under cube exclusion, bounded-degree graphs control the mean squared distance between all pairs of vertices by the mean squared distance along their edges, for every placement in a spectral space"},
    {"id": "euclid_contradiction", "path": "sources/primary/euclid/build/ports.tex", "quote": "We prove Theorem~\\ref{thm:flats} by contradiction."},
    {"id": "euclid_field_transfer", "path": "sources/primary/euclid/build/ports.tex", "quote": "If spectral $a$-flats exist over every finite prime field, then they exist over every field."},
    # --- OpenAI, "The matrix multiplication exponent is nine fourths" (Nov 24 2026) ---
    {"id": "nine_flat_two", "path": "sources/primary/nine_fourths/build/intro.tex", "quote": "Prices coming from Euclidean flats give ratio two~\\cite{oaG}. A different geometry is needed to reach \\(9/4\\)."},
    {"id": "nine_tripod", "path": "sources/primary/nine_fourths/build/intro.tex", "quote": "The critical ratio occurs at three tips of a tripod with unit arms. The distances between tips are all two. If the shared-label rate is \\(8/3\\), the ratio is \\(6/(8/3)=9/4\\). Under the strict-saving hypothesis such a tripod cannot occur."},
    {"id": "nine_prop_tripod", "path": "sources/primary/nine_fourths/build/boundary.tex", "quote": "Over an algebraically closed field, place three sites at pairwise distances \\(a_i+a_j\\) for \\(i\\ne j\\), where \\(a_1,a_2,a_3\\ge0\\). Their common-label rate \\(D(a)\\) satisfies"},
    {"id": "nine_Dstar_formula", "path": "sources/primary/nine_fourths/build/boundary.tex", "quote": "D(a)\\ \\ge\\ D_*(a) :=a_1+a_2+a_3-\\bigl(a_1^{-1}+a_2^{-1}+a_3^{-1}\\bigr)^{-1}."},
    {"id": "nine_theorem_square", "path": "sources/primary/nine_fourths/build/intro.tex", "quote": "Over every field \\(F\\), the exponent of square matrix multiplication is \\(\\omega_F=9/4\\)."},
    {"id": "nine_nonpositive", "path": "sources/primary/nine_fourths/build/intro.tex", "quote": "The companion paper~\\cite{oaG} extends these distances to spaces of nonpositive curvature."},
    {"id": "nine_boundary_block", "path": "sources/primary/nine_fourths/build/boundary.tex", "quote": "If the rate of this shared label is \\(8/3\\), its price is \\((8/3)\\log r\\), and price monotonicity gives \\(r\\ge n^{9/4}\\)."},
    # --- OpenAI, "Circuit lower bounds for Hamiltonian cycle and the permanent" (Nov 24 2026) ---
    {"id": "circuit_admits_ports", "path": "sources/primary/circuit/build/intro.tex", "quote": "A characteristic \\emph{admits ports} when there are regular graphs of bounded degree and arbitrarily large order with the following expansion property."},
    {"id": "circuit_expansion_fails", "path": "sources/primary/circuit/build/intro.tex", "quote": "When expansion fails."},
    {"id": "circuit_expansion_holds", "path": "sources/primary/circuit/build/intro.tex", "quote": "When expansion holds."},
    {"id": "circuit_log_poincare_title", "path": "sources/primary/circuit/build/entropy.tex", "quote": "\\begin{theorem}[Logarithmic Poincaré obstruction]\\label{thm:loggraph}"},
    {"id": "circuit_log_poincare_bound", "path": "sources/primary/circuit/build/entropy.tex", "quote": "\\beta\\ \\ge\\ c\\,\\frac{\\log n}{\\log(d+1)}"},
    {"id": "circuit_lamp_certificate", "path": "sources/primary/circuit/build/lamps.tex", "quote": "For every list of \\(L\\) balanced layouts on \\([n]\\) there is a Hadamard metric cone in \\(\\mathcal M\\), with unit points \\(x_1,\\ldots,x_n\\) of barycenter zero and two points \\(Z_{\\ell,0},Z_{\\ell,1}\\) per layout, such that"},
    {"id": "circuit_ext_value", "path": "sources/primary/circuit/build/values.tex", "quote": "The value of a list of suppliers is the largest biased sector price per copy, optimized over the number of copies,"},
    {"id": "circuit_ext_formula", "path": "sources/primary/circuit/build/values.tex", "quote": "\\lambda((A_i,y_i,\\theta_i)_i) =\\sup_{\\ell\\ge1}\\frac1\\ell \\max_p\\left\\{H(\\Omega_{\\ell,p};y)+\\sum_i\\theta_i p_i\\right\\}."},
    {"id": "circuit_pair_law_failure", "path": "sources/primary/circuit/build/flags.tex", "quote": "A family of these pair laws may fail to admit a common probability space."},
    {"id": "circuit_three_lines", "path": "sources/primary/circuit/build/flags.tex", "quote": "For example, take three distinct lines in a two-dimensional space and normalize dimension by $1/2$. Each line has probability $1/2$, while each pair has intersection probability zero. Three events with these probabilities would have union probability $3/2$."},
    {"id": "circuit_flag_metric", "path": "sources/primary/circuit/build/flags.tex", "quote": "After identification at distance zero, finite flags have a CAT(0) metric, with geodesic $H_t=((1-t)F+tG)$ defined by the two-flag construction. The completion is Hadamard."},
    {"id": "circuit_dimension_calculus", "path": "sources/primary/circuit/build/flags.tex", "quote": "\\dim_*T=r\\!\\binom{P}{Q}-r(Q)"},
    {"id": "circuit_weighted_zariski", "path": "sources/primary/circuit/build/packing.tex", "quote": "At any fixed placement, the weighted price has Zariski-closed sublevels. It is monotone under legwise maps preserving weight spaces and additive on grouped products when weights on pairs of letters are added."},
    {"id": "circuit_pair_law_need_not_extend", "path": "sources/primary/circuit/build/values.tex", "quote": "Intersection dimensions give a probability law for each \\emph{pair} of events. These laws need not extend to a joint law for all the events"},
    # --- Claude (Anthropic), "VP != VNP over every field" (Nov 23 2026), our pypdf extract ---
    {"id": "ant_two_cases", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "The proof consists of two cases, the contracting case and the flat case, according to which of two technical hypotheses (described next) holds. Both are hypotheses on the field"},
    {"id": "ant_flat_hyp_2_1", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "Flat hypothesis: For every finite subset"},
    {"id": "ant_contracting_hyp_2_1", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "Contracting hypothesis: There are an integer"},
    {"id": "ant_two_cases_theorem_2_2", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "Over every field k at least one of the two hypotheses of Definition 2.1 holds, that is, one of the two cases occurs."},
    {"id": "ant_dont_know", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "We do not know which of the two hypotheses holds, even over R, nor do we show that the two are mutually exclusive."},
    {"id": "ant_def_D1_flat", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "Flat hypothesis: All finite subsets of all Euclidean spaces, with their metrics, are prices."},
    {"id": "ant_def_D1_contracting", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "Contracting hypothesis: There are an integer"},
    {"id": "ant_theorem_D2", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "Theorem D.2 (the two cases). At least one of the two hypotheses of Definition D.1 holds, that is, one of the two cases occurs."},
    {"id": "ant_not_mutually_exclusive_D3", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "We do not show that the two cases exclude each other."},
    {"id": "ant_flat_metrics_available", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "In the flat case, Euclidean metrics are available"},
    {"id": "ant_contracting_duality", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "In the contracting case the geometry is used differently: inequalities between lengths that hold for all spectral points turn, by a duality, into identities between tensors"},
    {"id": "ant_prices_cat0", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "every price is pulled back from the metric of a CAT(0) space"},
    {"id": "ant_appendix_C_title", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "Appendix C. Prices have nonpositive curvature"},
    {"id": "ant_thm_C1", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "Theorem C.1 (curvature bound for prices)"},
    {"id": "ant_contracting_says", "path": "sources/primary/anthropic/paper_pypdf.txt", "quote": "Thus the contracting hypothesis says that for some"},
    # --- Szeider external secondary note (Zenodo 24630109) ---
    {"id": "sz_flat_contracting", "path": "sources/external/szeider_note_pypdf.txt", "quote": "distinguishes two cases, flat and contracting, and leaves open"},
    {"id": "sz_observation", "path": "sources/external/szeider_note_pypdf.txt", "quote": "We observe that a theorem of OpenAI on spectral flats, released one day later, shows that the flat case occurs over every field."},
]


def quote_audit():
    cache = {}
    out = []
    for q in QUOTES:
        p = ROOT / q["path"]
        if q["path"] not in cache:
            cache[q["path"]] = read_text(p) if p.is_file() else ""
        rng = locate_quote(cache[q["path"]], q["quote"])
        out.append(
            {
                "id": q["id"],
                "path": q["path"],
                "found": rng is not None,
                "line_range": rng,
                "quote": q["quote"],
            }
        )
    return out


# ---------------------------------------------------------------------------
# Independent exact / numerical checks
# ---------------------------------------------------------------------------
def exact_checks():
    checks = {}

    # 1. Flat Euclidean triangle: W = P/2 => ratio P/W = 2 exactly.
    flat_examples = {}
    for name, (a, b, c) in {
        "equilateral_unit": (Fraction(1), Fraction(1), Fraction(1)),
        "triangle_3_4_5": (Fraction(3), Fraction(4), Fraction(5)),
        "triangle_5_6_7": (Fraction(5), Fraction(6), Fraction(7)),
    }.items():
        P = a + b + c
        W = P / 2
        flat_examples[name] = {
            "sides": [str(a), str(b), str(c)],
            "perimeter": str(P),
            "shared_label_rate_W": str(W),
            "ratio_P_over_W": str(P / W),
            "ratio_equals_2": P / W == 2,
        }
    checks["euclidean_flat_triangle_ratio"] = {
        "source": "euclid/build/ew.tex Theorem thm:flatlaw + averaging gives W(K)=per(K)/2 (lines 285-289); nine_fourths/build/intro.tex lines 153-155",
        "formula": "W(triangle) = (a+b+c)/2; ratio = P / W = 2",
        "examples": flat_examples,
        "all_ratios_equal_2": all(v["ratio_equals_2"] for v in flat_examples.values()),
    }

    # 2. Unit-arm metric tripod.
    arms = (Fraction(1), Fraction(1), Fraction(1))
    tip_distances = [arms[i] + arms[j] for i in range(3) for j in range(i + 1, 3)]
    perimeter = sum(tip_distances)
    harmonic_sum = sum(Fraction(1, a) for a in arms)
    harmonic_term = Fraction(1) / harmonic_sum
    D_star = sum(arms) - harmonic_term
    ratio_tripod = perimeter / D_star
    checks["unit_arm_tripod_ratio"] = {
        "source": "nine_fourths/build/boundary.tex Proposition prop:tripod (lines 15-32) and intro.tex lines 188-191",
        "arms": [str(a) for a in arms],
        "pairwise_tip_distances": [str(d) for d in tip_distances],
        "perimeter_sum_of_tip_distances": str(perimeter),
        "harmonic_term_(sum 1/a_i)^-1": str(harmonic_term),
        "D_*(1,1,1)": str(D_star),
        "D_*(1,1,1)_decimal": float(D_star),
        "ratio_perimeter_over_Dstar": str(ratio_tripod),
        "ratio_equals_9_over_4": ratio_tripod == Fraction(9, 4),
        "excess_over_flat_2": str(ratio_tripod - 2),
        "excess_decimal": float(ratio_tripod - 2),
    }

    # 3. Unit-arm tripod is not Euclidean: Gram matrix of unit vectors with
    #    pairwise distance 2 has entries 1 - d^2/2 = -1 off diagonal.
    G = [[Fraction(1) if i == j else Fraction(-1) for j in range(3)] for i in range(3)]
    det = (
        G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1])
        - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0])
        + G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0])
    )
    eig = np.linalg.eigvalsh(np.array([[1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0]]))
    checks["unit_tripod_non_euclidean"] = {
        "gram_matrix_diag_offdiag": "diag 1, off-diagonal -1 (from <u_i,u_j> = 1 - d_ij^2/2 with d_ij=2)",
        "gram_determinant_exact": str(det),
        "gram_eigenvalues_numeric": [float(x) for x in eig],
        "has_negative_eigenvalue": bool((eig < -1e-12).any()),
        "hilbert_embeddable": False,
        "equilateral_triangle_circumradius_for_side_2_over_unit_arm": 2 / math.sqrt(3),
        "note": "A Euclidean equilateral triangle with side 2 has circumradius 2/sqrt(3) ~= 1.1547 != 1, so the unit-arm tripod (tips pairwise distance 2) is not a Euclidean configuration. This is the sense in which the 9/4 tripod is a non-Euclidean / CAT(0) spectral placement; the primary text says 'nonpositive curvature' / 'CAT(0)' and 'tripod', never 'non-Euclidean'.",
    }

    # 4. D_*(a) other spot checks (positive/zero arms) from the formula.
    spots = {}
    for a in [(Fraction(1), Fraction(1), Fraction(1)), (Fraction(2), Fraction(1), Fraction(1)), (Fraction(1), Fraction(1), Fraction(0))]:
        vals = [v for v in a if v != 0]
        harm = Fraction(1) / sum(Fraction(1, v) for v in vals) if vals else Fraction(0)
        spots[str(tuple(str(v) for v in a))] = str(sum(a) - harm)
    checks["D_star_spot_values"] = {
        "formula": "D_*(a) = a1+a2+a3 - (1/a1+1/a2+1/a3)^-1, reciprocal term 0 if any a_i=0",
        "values": spots,
    }

    # 5. Gaussian mean-width Monte Carlo for triangles: W = sqrt(2*pi) E max <g,s>.
    rng = np.random.default_rng(20261220)
    n_mc = 2_000_000
    g = rng.standard_normal((n_mc, 2))
    quad = 1.0
    n = 7
    scales = np.arange(0, n * quad, quad)
    V = np.arange(0, n * quad, quad)
    num_results = {}
    for name, (a, b, c) in {
        "equilateral_unit": (1.0, 1.0, 1.0),
        "triangle_3_4_5": (3.0, 4.0, 5.0),
        "triangle_5_6_7": (5.0, 6.0, 7.0),
    }.items():
        # place a triangle in R^2 from side lengths: x-axis (0,0)-(c,0)
        x1 = 0.0
        x2 = c
        cosA = (b * b + c * c - a * a) / (2.0 * b * c)
        x3 = b * cosA
        y3 = b * math.sqrt(max(0.0, 1.0 - cosA * cosA))
        S = np.array([[0.0, 0.0], [x2, 0.0], [x3, y3]])
        # max over the 3 sites of g . s
        proj = g @ S.T
        mx = proj.max(axis=1)
        W_num = math.sqrt(2 * math.pi) * float(mx.mean())
        W_exact = (a + b + c) / 2.0
        num_results[name] = {
            "W_monte_carlo": W_num,
            "W_exact_half_perimeter": W_exact,
            "abs_error": abs(W_num - W_exact),
            "n_samples": n_mc,
            "tolerance": 0.01,
            "pass": abs(W_num - W_exact) < 0.01,
        }
    checks["gaussian_mean_width_triangles"] = {
        "source": "euclid/build/intro.tex eq. W(S)=sqrt(2*pi) E max_s <g,s> (lines 33-35); ew.tex lines 148-151, 205-211",
        "seed": 20261220,
        "results": num_results,
        "all_pass": all(v["pass"] for v in num_results.values()),
    }

    # 6. C7 / Cbar7 Lovasz theta from the adjacency matrices.
    A = np.zeros((7, 7))
    for i in range(7):
        A[i, (i + 1) % 7] = 1.0
        A[i, (i - 1) % 7] = 1.0
    Abar = np.ones((7, 7)) - np.eye(7) - A
    ev = np.linalg.eigvalsh(A)
    evbar = np.linalg.eigvalsh(Abar)
    lam_min = float(ev.min())
    theta_c7_matrix = 7.0 * (-lam_min) / (2.0 - lam_min)
    theta_c7_formula = 7.0 * math.cos(math.pi / 7) / (1.0 + math.cos(math.pi / 7))
    theta_cbar7_dual = 7.0 / theta_c7_formula
    theta_cbar7_formula = 1.0 + 1.0 / math.cos(math.pi / 7)
    checks["graph_analogue_C7_theta"] = {
        "source": "C7 adjacency matrix built here; formula theta(C7)=7 cos(pi/7)/(1+cos(pi/7)) is the standard Lovasz theta of the 7-cycle (graph analogue calibration only; not a transplant theorem from the primary VP/VNP texts)",
        "C7_degree": 2,
        "C7_eigenvalues": [float(x) for x in ev],
        "C7_lambda_min": lam_min,
        "theta_C7_from_matrix_formula_7(-lmin)/(d-lmin)": theta_c7_matrix,
        "theta_C7_closed_form": theta_c7_formula,
        "abs_diff_matrix_vs_closed": abs(theta_c7_matrix - theta_c7_formula),
        "Cbar7_degree": 4,
        "Cbar7_eigenvalues": [float(x) for x in evbar],
        "theta_Cbar7_from_complement_duality_7_thetaC7": theta_cbar7_dual,
        "theta_Cbar7_closed_form_1_plus_sec(pi/7)": theta_cbar7_formula,
        "abs_diff_duality_vs_closed": abs(theta_cbar7_dual - theta_cbar7_formula),
        "theta_C7_times_theta_Cbar7": theta_c7_formula * theta_cbar7_dual,
        "product_equals_7_within_1e-12": abs(theta_c7_formula * theta_cbar7_dual - 7.0) < 1e-12,
        "note": "Cbar7 is not edge-transitive, so the edge-transitive spectral formula 7(-lmin)/(d-lmin) is not applied to it; complement duality 7/theta(C7) is used and independently matched to 1+sec(pi/7).",
    }
    return checks


# ---------------------------------------------------------------------------
# Assemble output
# ---------------------------------------------------------------------------
def main() -> int:
    hashes = hash_audit()
    phrases = phrase_audit()
    quotes = quote_audit()
    exact = exact_checks()
    inrepo = in_repo_audit()

    all_matches = []
    for key, val in hashes.items():
        if "files" in val:
            all_matches.extend(f["match"] for f in val["files"] if "match" in f)
        elif "match" in val:
            all_matches.append(val["match"])

    failed_quotes = [q["id"] for q in quotes if not q["found"]]

    output = {
        "meta": {
            "agent": "p1f-w1",
            "parent": "pod1-limits",
            "pod": "Pod 1 / spectral_limits subteam",
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "python": sys.version,
            "platform": platform.platform(),
            "numpy": np.__version__,
            "run_command": 'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py',
        },
        "verifiability_verdict": {
            "primary_text_verified": True,
            "how": "OpenAI GitHub repo openai/math pinned commit 3344da59991ed94f9ba711217b29c1d760badfa6 (Nov 24 2026), plus Anthropic formal-math commit 11b6c7e3c927df2658f513b6b68ea7f8929c62c5 and Hexagon 2611.00954v1; all downloaded files matched GitHub Git blob SHAs.",
            "claimed_phrase_in_any_primary_text": False,
            "claimed_phrase_note": "No primary text contains 'flat-vs-contracting', 'flat vs contracting' or 'contracting spectral point'. The words 'flat' and 'contracting' as names of two hypotheses occur in Anthropic's 'VP != VNP over every field' (Definition 2.1 / D.1, Theorem 2.2 / D.2). OpenAI's VP!=VNP paper uses a different hinge ('strict shortening'), and OpenAI's Euclidean-geometry paper proves spectral flats exist in every dimension ('spectral flat' is its term). The 'flat-vs-contracting spectral-point dichotomy' is a secondary repository gloss.",
            "nov2026_vp_vnp_primary_exists": True,
            "openai_vp_vnp_paper": "VP and VNP are different, OpenAI, November 23 2026 edition; build/Paper.tex at commit 3344da59991ed94f9ba711217b29c1d760badfa6; theorem: border circuit lower bound exp(Omega((log n)^{5/4})) over every field.",
            "anthropic_paper": "VP != VNP over every field, Claude (Anthropic), Hexagon preprint 2611.00954v1, November 23 2026; github.com/anthropics/formal-math commit 11b6c7e3c927df2658f513b6b68ea7f8929c62c5; arXiv id 2611.00954 resolves to a different paper (see audit).",
            "openai_euclid_paper": "Euclidean geometry in the asymptotic spectrum of tensors, OpenAI, November 24 2026 edition; build/*.tex at commit 3344da5; Theorem 1.2 (thm:flats) = spectral flat of every positive finite dimension over every field; Theorem 3.1? (thm:geometry) every complete geodesic spectral space is CAT(0).",
            "openai_nine_fourths_paper": "The matrix multiplication exponent is nine fourths, OpenAI, November 24 2026 edition; build/*.tex at commit 3344da5; tripod unit arms, shared-label rate 8/3, ratio 6/(8/3)=9/4, Euclidean flats give ratio two.",
            "szeider_note": "External secondary note (Zenodo 10.5281/zenodo.24630107 -> record 24630109, Nov 28 2026) observes OpenAI's spectral flats imply Anthropic's flat hypothesis over every field; Lean-checked port, no human referee.",
            "caveats": "Both OpenAI and Anthropic releases are AI-produced research artifacts without human peer review; Anthropic README says 'no human mathematician has checked the proof'. This audit verifies the existence, provenance and wording of the primary texts and recomputes constants stated in them; it does not independently verify the proofs.",
        },
        "pinned_commits": {
            "openai_math_main_head_at_retrieval": OPENAI_MAIN_SHA,
            "openai_math_main_head_date": OPENAI_MAIN_DATE,
            "openai_math_cited_pinned_commit": OPENAI_PINNED_SHA,
            "anthropic_formal_math_cited_pinned_commit": ANTHROPIC_PINNED_SHA,
            "anthropic_formal_math_commit_date": ANTHROPIC_PINNED_DATE,
        },
        "retrieval_audit": RETRIEVAL_AUDIT,
        "hash_audit": hashes,
        "hash_audit_summary": {
            "n_checked_entries": len(all_matches),
            "n_matching": sum(1 for x in all_matches if x),
            "n_mismatching": sum(1 for x in all_matches if not x),
            "all_match": all(all_matches),
        },
        "in_repo_secondary_files": inrepo,
        "phrase_audit": phrases,
        "quotes": quotes,
        "quotes_summary": {
            "n_quotes": len(quotes),
            "n_found": sum(1 for q in quotes if q["found"]),
            "failed_ids": failed_quotes,
        },
        "exact_and_numerical_checks": exact,
    }

    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(output, fh, indent=2, sort_keys=False, ensure_ascii=False)

    # ---- concise console summary (captured to logs/script_run.log) ----
    print("=== p1f-w1 primary-source audit ===")
    print("pinned openai/math commit:", OPENAI_PINNED_SHA)
    print("pinned anthropics/formal-math commit:", ANTHROPIC_PINNED_SHA)
    print("hash audit: %d/%d Git blob SHAs matched (%d mismatches)" % (
        output["hash_audit_summary"]["n_matching"],
        output["hash_audit_summary"]["n_checked_entries"],
        output["hash_audit_summary"]["n_mismatching"],
    ))
    print("quotes: %d/%d located" % (output["quotes_summary"]["n_found"], output["quotes_summary"]["n_quotes"]))
    print("failed quote ids:", failed_quotes)
    print()
    print("--- phrase audit (whole-word / literal counts) ---")
    for corpus, d in phrases.items():
        keys = ["flat-vs-contracting", "flat vs contracting", "contracting spectral point", "non-Euclidean", "tripod", "CAT(0)", "spectral flat", "hinge", "strict shortening", "strict-saving", "contracting", "flat"]
        print(corpus + ":")
        print("   " + ", ".join("%s=%s" % (k, d["terms"].get(k)) for k in keys if k in d["terms"]))
    print()
    print("--- exact arithmetic ---")
    t = exact["euclidean_flat_triangle_ratio"]
    print("flat Euclidean triangle: P/W =", {k: v["ratio_P_over_W"] for k, v in t["examples"].items()}, "all==2:", t["all_ratios_equal_2"])
    tr = exact["unit_arm_tripod_ratio"]
    print("unit-arm tripod: perimeter=%s, D*=%s, ratio=%s (==9/4: %s), excess over flat=%s" % (
        tr["perimeter_sum_of_tip_distances"], tr["D_*(1,1,1)"], tr["ratio_perimeter_over_Dstar"], tr["ratio_equals_9_over_4"], tr["excess_over_flat_2"]))
    ne = exact["unit_tripod_non_euclidean"]
    print("unit tripod Gram det=%s eigenvalues=%s negative=%s" % (ne["gram_determinant_exact"], ne["gram_eigenvalues_numeric"], ne["has_negative_eigenvalue"]))
    print("--- numerical ---")
    for k, v in exact["gaussian_mean_width_triangles"]["results"].items():
        print("  mean-width MC %-18s W_mc=%.6f W_exact=%.6f err=%.2e pass=%s" % (k, v["W_monte_carlo"], v["W_exact_half_perimeter"], v["abs_error"], v["pass"]))
    g = exact["graph_analogue_C7_theta"]
    print("theta(C7): matrix=%.12f closed=%.12f diff=%.2e" % (g["theta_C7_from_matrix_formula_7(-lmin)/(d-lmin)"], g["theta_C7_closed_form"], g["abs_diff_matrix_vs_closed"]))
    print("theta(Cbar7): dual=%.12f closed=%.12f diff=%.2e; product=%.12f" % (g["theta_Cbar7_from_complement_duality_7_thetaC7"], g["theta_Cbar7_closed_form_1_plus_sec(pi/7)"], g["abs_diff_duality_vs_closed"], g["theta_C7_times_theta_Cbar7"]))
    print()
    print("output written to:", OUT_PATH)
    # exit code reflects audit integrity only
    return 0 if (not failed_quotes and output["hash_audit_summary"]["all_match"]) else 1


if __name__ == "__main__":
    raise SystemExit(main())
