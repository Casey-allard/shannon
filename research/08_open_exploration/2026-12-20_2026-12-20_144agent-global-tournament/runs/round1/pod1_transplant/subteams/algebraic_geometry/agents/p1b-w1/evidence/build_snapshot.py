#!/usr/bin/env python3
"""Assemble sources_snapshot.json for the p1b-w1 primary-source audit.

Inputs (all captured read-only from wick under
/mnt/nvme2tb/shannon_exact_attack/refs/openai-math on 2026-12-20):
  remote_inventory.json
  remote_phrase_hits_full.json
  remote_structures.json
  remote_provenance_extra.json
  raw/<tag>__<basename>     (exact copies of the excerpted source files)

The builder only reads these evidence files and writes sources_snapshot.json
in the parent directory.  It performs no network access.
"""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
REPO = AGENT_DIR.parents[9]  # .../agents/p1b-w1/evidence -> repo root

DIRS = [
    "VP-and-VNP-are-different-November-23-2026",
    "Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026",
    "The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026",
    "Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026",
    "An-exponential-bound-for-sunflowers-November-24-2026",
]
TAG = {
    DIRS[0]: "vp-and-vnp-a",
    DIRS[1]: "euclidean-ge",
    DIRS[2]: "the-matrix-m",
    DIRS[3]: "circuit-lowe",
    DIRS[4]: "an-exponenti",
}
TAG2DIR = {v: k for k, v in TAG.items()}


def load(name):
    with open(HERE / name, encoding="utf-8") as f:
        return json.load(f)


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def raw_path(dirname, rel):
    return HERE / "raw" / (TAG[dirname] + "__" + Path(rel).name)


def read_raw_lines(dirname, rel):
    with open(raw_path(dirname, rel), encoding="utf-8") as f:
        return f.read().split("\n")


inventory = load("remote_inventory.json")
phrase_full = load("remote_phrase_hits_full.json")
structures = load("remote_structures.json")
extra = load("remote_provenance_extra.json")

# ---- verify local raw copies against the remote inventory -----------------
raw_checks = {}
for p in sorted((HERE / "raw").glob("*")):
    tag, basename = p.name.split("__", 1)
    d = TAG2DIR[tag]
    rel = basename if basename == "README.md" else "build/" + basename
    ent = inventory["dirs"][d][rel]
    with open(p, "rb") as f:
        b = f.read()
    assert sha256_bytes(b) == ent["sha256"], (p.name, rel)
    assert len(b) == ent["size"], (p.name, rel)
    raw_checks[p.name] = {"file": d + "/" + rel, "sha256": ent["sha256"], "size": len(b)}
assert len(raw_checks) == len(list((HERE / "raw").glob("*")))

# ---- file manifest --------------------------------------------------------
files = {}
for d in DIRS:
    for rel, ent in sorted(inventory["dirs"][d].items()):
        path = d + "/" + rel
        words = structures["word_counts"].get(d, {}).get(path)
        files[path] = {
            "preprint": d,
            "kind": ("readme" if rel == "README.md" else
                     "latex" if rel.endswith(".tex") else
                     "bib" if rel.endswith(".bib") else
                     "pdf" if rel.endswith(".pdf") else "other"),
            "size": ent["size"],
            "lines": ent["lines"],
            "words": words,
            "sha256": ent["sha256"],
        }

preprint_summary = {}
for d in DIRS:
    tex = [v for k, v in files.items() if v["preprint"] == d and v["kind"] == "latex"]
    tex_words = sum(v["words"] or 0 for v in tex)
    preprint_summary[d] = {
        "file_count": sum(1 for v in files.values() if v["preprint"] == d),
        "tex_files": len(tex),
        "tex_words": tex_words,
        "readme_sha256": files[d + "/README.md"]["sha256"],
        "readme_size": files[d + "/README.md"]["size"],
        "paper_pdf_sha256": files[d + "/paper.pdf"]["sha256"],
        "paper_pdf_size": files[d + "/paper.pdf"]["size"],
    }
total_tex_files = sum(v["tex_files"] for v in preprint_summary.values())
total_tex_words = sum(v["tex_words"] for v in preprint_summary.values())

# ---- phrase counts / exact line hits --------------------------------------
phrase_counts = {}
for phrase in phrase_full["phrases"]:
    by_dir = {d: 0 for d in DIRS}
    by_file = {}
    hit_list = []
    for h in phrase_full["hits"][phrase]:
        f = h["file"]
        d = f.split("/", 1)[0]
        n = h["n"]
        by_dir[d] += n
        by_file[f] = by_file.get(f, 0) + n
        hit_list.append({"file": f, "line": h["line"], "occurrences": n, "text": h["text"]})
    total = sum(by_dir.values())
    assert total == phrase_full["totals"][phrase], phrase
    assert total == sum(by_file.values())
    phrase_counts[phrase] = {
        "total": total,
        "by_preprint": by_dir,
        "by_file": by_file,
        "hit_lines": len(hit_list),
    }

# extra phrase variants from the first remote probe (per-file counts only)
first_probe = load("remote_phrase_search.json")
variant_zero_counts = {}
for phrase in ["flat vs. contracting"]:
    assert phrase in first_probe["per_dir"][DIRS[0]]["total"]
    total = sum(first_probe["per_dir"][d]["total"].get(phrase, 0) for d in DIRS)
    variant_zero_counts[phrase] = total
assert all(v == 0 for v in variant_zero_counts.values()), variant_zero_counts

# ---- verbatim excerpts ----------------------------------------------------
# (key, dir, rel, first_line, last_line, note)
EXCERPT_SPECS = [
    ("vp_readme_edition_subsumption", DIRS[0], "README.md", 3, 14,
     "VP/VNP README: edition, claim that Nov 24 family-379 preprints subsume it, reference to Paths/trees/grids and Lean ClassSeparation.lean."),
    ("euclid_readme_edition", DIRS[1], "README.md", 3, 7,
     "Euclidean geometry README: edition and scope."),
    ("mmm_readme_edition", DIRS[2], "README.md", 3, 4,
     "Matrix multiplication README: edition."),
    ("circuit_readme_edition", DIRS[3], "README.md", 3, 7,
     "Circuit lower bounds README: edition and reference to Paths/trees/grids for VP!=VNP."),
    ("sunflower_readme_edition", DIRS[4], "README.md", 3, 4,
     "Sunflower README: edition."),
    ("vp_abstract", DIRS[0], "build/Paper.tex", 28, 33,
     "VP/VNP Nov 23 abstract: 'two kinds of hardness' priced tensor-network rigidity vs replay/diagonalization."),
    ("vp_theorem_separation", DIRS[0], "build/Paper.tex", 70, 74,
     "Theorem thm:separation: border circuit lower bound exp(Omega((log n)^{5/4}))."),
    ("vp_hinge_setup", DIRS[0], "build/Paper.tex", 185, 195,
     "The hinge: 'if geometry fails to prove hardness directly, its failure powers a hierarchy theorem. We organize the proof around that hinge.' Section 'The hinge'."),
    ("vp_strict_shortening", DIRS[0], "build/Paper.tex", 197, 211,
     "Pipes/ports, Euclidean ball placement, Definition thm:shortening (strict shortening)."),
    ("vp_no_strict_shortening_case", DIRS[0], "build/Paper.tex", 231, 238,
     "Subsection 'If wire cannot be saved': expander plus hub-displacement argument."),
    ("vp_stretch_theorem", DIRS[0], "build/Paper.tex", 278, 288,
     "Section 'Stretch theorem and reduction', Theorem thm:stretch (strict shortening implies stretched-exponential border cost)."),
    ("euclid_theorem_main", DIRS[1], "build/intro.tex", 39, 58,
     "Theorem thm:main (Euclidean prices): compatible assignment H(T;x) with binary wire cost ||u-v|| and H(Delta_S(q))=W(S) log_2 q."),
    ("euclid_proof_strategy_two_questions", DIRS[1], "build/intro.tex", 166, 177,
     "Proof strategy: 'There are two questions. If a spectral space contains a Euclidean flat, which tensor prices does its geometry force? And why must there be such flats in arbitrarily large dimensions?' + Theorem thm:flats."),
    ("euclid_assume_largest_flat", DIRS[1], "build/intro.tex", 204, 211,
     "Proof of Theorem thm:flats by contradiction from a largest flat dimension k>=1; Euclidean (k+1)-cube exclusion."),
    ("euclid_proof_map_caption_script", DIRS[1], "build/intro.tex", 221, 249,
     "Figure fig:map: proof-by-contradiction flow chart (cube exclusion -> bounded-degree port graphs / local tests -> compress exact networks using tagged permutations / approximate tagged gates -> simulate many copies -> diagonal contradiction)."),
    ("euclid_compress_exact_networks", DIRS[1], "build/intro.tex", 251, 267,
     "Paragraph 'Compress exact networks': cube exclusion, bounded-degree port graphs, tagged-permutation gates, exact reduction."),
    ("euclid_implement_permutation_gates", DIRS[1], "build/intro.tex", 269, 300,
     "Paragraph 'Implement the permutation gates': tags approximated with borrowed wires; approximate gates; Theorem thm:collapse."),
    ("euclid_program_contradiction", DIRS[1], "build/intro.tex", 302, 314,
     "Paragraph 'Program the contradiction': grid, program exact contraction to return Zhat+I, contradict strict price bound."),
    ("euclid_diagonal_start", DIRS[1], "build/diagonal.tex", 1, 7,
     "Section sec:diagonal opening: assume largest spectral flat dimension k; construct two tensors whose difference has price strictly below the through identity I, then compute the difference as I."),
    ("euclid_diagonal_price", DIRS[1], "build/diagonal.tex", 121, 124,
     "Diagonal price inequality H(Z(a)-Zhat(a)) < 2RE = H(I)."),
    ("euclid_diagonal_end", DIRS[1], "build/diagonal.tex", 301, 310,
     "Z(a)-Zhat(a)=I contradicts the strict price inequality; spectral flats have unbounded dimension; Theorem thm:flats over every field."),
    ("euclid_ports_start", DIRS[1], "build/ports.tex", 4, 9,
     "Field transfer and cube exclusion: 'We prove Theorem thm:flats by contradiction. If some Euclidean dimension cannot be realized, ... exclude the corners of a fixed Euclidean cube.'"),
    ("euclid_flat_definition_mean_width", DIRS[1], "build/ew.tex", 1, 8,
     "Section sec:flatprice: definition of spectral flat; price of a bit shared by all sites is mean width of their convex hull (Theorem thm:flatlaw)."),
    ("euclid_mean_width_theorem", DIRS[1], "build/ew.tex", 161, 166,
     "Theorem thm:flatlaw: Suppose R^D embeds isometrically in a spectral space; delta(V)=W(V); common q-valued label costs (log q)W(V)."),
    ("euclid_curvature_theorem", DIRS[1], "build/curvature.tex", 176, 179,
     "Theorem thm:geometry (Curvature): every complete geodesic spectral space X is CAT(0)."),
    ("euclid_hilbert_theorem", DIRS[1], "build/hilbert.tex", 12, 20,
     "Theorem thm:hilbert: isometry-invariant spectral prices on a real Hilbert space given spectral flats in every finite dimension."),
    ("euclid_ports_definition", DIRS[1], "build/port-graphs.tex", 20, 36,
     "Definition def:ports: a field has ports if regular symmetric multigraphs of unbounded order and bounded degree satisfy a uniform Poincare inequality for all spectral placements; Proposition lem:ports follows."),
    ("euclid_ports_proposition", DIRS[1], "build/port-graphs.tex", 56, 59,
     "Proposition lem:ports: if a finite field F has a largest spectral flat dimension k, then F has ports."),
    ("mmm_euclidean_flat_ratio_two", DIRS[2], "build/intro.tex", 143, 155,
     "Matrix multiplication intro: triangle perimeter / shared-label rate; 'Prices coming from Euclidean flats give ratio two. A different geometry is needed to reach 9/4.'"),
    ("mmm_tripod_intro", DIRS[2], "build/intro.tex", 188, 198,
     "MMM intro: critical ratio at tips of a tripod with unit arms; shared-label rate 8/3 gives ratio 9/4; under the strict-saving hypothesis such a tripod cannot occur."),
    ("mmm_tripod_principle", DIRS[2], "build/boundary.tex", 1, 35,
     "Section sec:boundary: tripod at matrix multiplication tips; Proposition prop:tripod (Tripod principle)."),
    ("mmm_ports_definition", DIRS[2], "build/list.tex", 46, 55,
     "Subsection 'Fields without ports': a class of Hadamard spaces has ports if ...; a field has ports when its Hadamard spectral spaces have this property."),
    ("mmm_compression_theorem", DIRS[2], "build/obstruction.tex", 28, 39,
     "Theorem thm:shaving (Compression of tensor powers) under omega_k < 9/4."),
    ("mmm_volume_theorem", DIRS[2], "build/obstruction.tex", 53, 60,
     "Theorem thm:many (Volume of list distinctness): vol_k(D_w^{tensor t}) > t n_w w^sigma."),
    ("circuit_theorem_main", DIRS[3], "build/intro.tex", 22, 32,
     "Theorem thm:main: unrestricted arithmetic circuit lower bound for HC_N (every field) and Per_N (outside char 2)."),
    ("circuit_ports_case_split", DIRS[3], "build/intro.tex", 131, 140,
     "Definition of 'admits ports' and the two-outcome statement: 'Either outcome gives a circuit lower bound (Figure fig:plan). The proof requires no classification of the characteristics.'"),
    ("circuit_when_expansion_fails", DIRS[3], "build/intro.tex", 144, 166,
     "Paragraph 'When expansion fails.': exterior multiplication/minors and a single placement of the rows defeating all balanced cuts; entropy inequality."),
    ("circuit_when_expansion_holds", DIRS[3], "build/intro.tex", 183, 197,
     "Paragraph 'When expansion holds.': identities compress a tensor network; program simulates its own count and adds one; contradiction."),
    ("circuit_log_poincare_intro", DIRS[3], "build/entropy.tex", 4, 13,
     "Entropy intro: if a class of Hadamard spaces has no ports, the Poincare constant is at least of order log n on every n-vertex bounded-degree graph."),
    ("circuit_log_poincare_theorem", DIRS[3], "build/entropy.tex", 54, 65,
     "Theorem thm:loggraph (Logarithmic Poincare obstruction): beta >= c log n / log(d+1) for classes of Hadamard spaces without ports."),
]

excerpts = {}
for key, d, rel, a, b, note in EXCERPT_SPECS:
    lines = read_raw_lines(d, rel)
    nlines = len(lines) - (1 if lines and lines[-1] == "" else 0)
    assert 1 <= a <= b <= nlines, (key, a, b, nlines)
    verbatim = "\n".join(lines[a - 1:b])
    assert verbatim.strip(), key
    excerpts[key] = {
        "file": d + "/" + rel,
        "start_line": a,
        "end_line": b,
        "verbatim": verbatim,
        "note": note,
    }

# ---- repository paraphrase (read-only local) ------------------------------
paraphrase_rel = "research/01_spectral_and_upper_atlas/c7_frontier_v2/seminar1/algebra_complexity_pos1.md"
paraphrase_path = REPO / paraphrase_rel
with open(paraphrase_path, "rb") as f:
    pb = f.read()
paraphrase = {
    "path": paraphrase_rel,
    "sha256": sha256_bytes(pb),
    "size": len(pb),
    "excerpt": "\n".join(pb.decode("utf-8").split("\n")[6:16]),
    "excerpt_lines": "7-16",
    "note": "§1 'The Asymptotic-Spectrum Hinge Dichotomy (Escaping Flat Euclidean Stagnation)'.",
}

snapshot = {
    "snapshot_schema": "p1b-w1-primary-source-snapshot-v1",
    "audit_id": "p1b-w1",
    "audit_subject": "claimed Nov 2026 VP != VNP 'flat-vs-contracting spectral-point dichotomy'",
    "captured_local_date": "2026-12-20 (America/New_York)",
    "remote": {
        "host": "wick",
        "git_repo": "/mnt/nvme2tb/shannon_exact_attack/refs/openai-math",
        "git_head": inventory["git_head"],
        "git_head_date": "2026-11-24 16:18:47 -0800",
        "git_head_subject": "Merge pull request #6 from openai/codex/update-11-24",
        "preprints_root": inventory["preprints_root"],
    },
    "preprint_dirs": DIRS,
    "preprint_dirnames_on_disk": inventory["preprint_dirnames"],
    "paths_trees_and_grids_present_on_disk": inventory["paths_trees_and_grids_present"],
    "paths_trees_and_grids_git_HEAD": {
        "intro": "Directory absent from the preprints working-tree listing; README links it. It is tracked in git HEAD (16 files).",
        "files": extra["paths_trees_grids_git"]["files"],
        "hashes": extra["paths_trees_grids_git"]["hashes"],
        "phrase_counts": extra["paths_trees_grids_git"]["phrase_counts"],
        "phrase_totals": {
            k: sum(v[k] for v in extra["paths_trees_grids_git"]["phrase_counts"].values())
            for k in ["flat-vs-contracting", "flat vs contracting", "contracting", "flat",
                      "dichotom", "compression", "tagged permutation", "cube exclusion"]
        },
    },
    "lean_in_git_HEAD": {
        "note": ("The `lean/` directory is not present in the working tree of the wick copy "
                 "(only preprints/, README.md, CONTENTS.md, overview.tex are on disk). "
                 "Referenced Lean files are tracked in git HEAD; hashes below are git-blob SHA256."),
        "referenced_files": inventory["lean_tracked_in_git_HEAD"],
        "class_separation_lean_content": extra["class_separation"]["content"],
        "class_separation_exists_on_disk": extra["class_separation"]["exists_on_disk"],
        "class_separation_size_bytes": extra["class_separation"]["size_bytes"],
        "class_separation_sha256": extra["class_separation"]["sha256"],
        "class_separation_blob_sha1": extra["class_separation"]["blob_sha1"],
    },
    "search_scope": {
        "pattern_files": "*.tex under the five preprint directories (includes references.tex / style.tex)",
        "tex_file_count": total_tex_files,
        "tex_words_total": total_tex_words,
        "note": "README.md searched separately; README phrase counts stored in readme_phrase_counts.",
    },
    "files": files,
    "preprint_summary": preprint_summary,
    "readme_phrase_counts": extra["readme_phrase_counts"],
    "phrase_counts": phrase_counts,
    "variant_zero_phrase_counts": variant_zero_counts,
    "phrase_hits": {p: [h for h in phrase_full["hits"][p]] for p in phrase_full["phrases"]},
    "excerpts": excerpts,
    "repo_paraphrase": paraphrase,
    "family379_tex_duplicate_check": extra["family379_tex_hashes"],
    "raw_copy_checks": raw_checks,
}

# final assertions used by script.py as well
assert phrase_counts["flat-vs-contracting"]["total"] == 0
assert phrase_counts["flat vs contracting"]["total"] == 0
assert phrase_counts["dichotom"]["total"] == 0
assert phrase_counts["contracting"]["total"] == 10
assert phrase_counts["hinge"]["total"] == 3
assert set(phrase_counts["hinge"]["by_file"]) == {DIRS[0] + "/build/Paper.tex"}
assert phrase_counts["flat"]["by_preprint"][DIRS[0]] == 0
assert phrase_counts["spectral point"]["by_preprint"][DIRS[0]] == 0
assert extra["class_separation"]["exists_on_disk"] is False
assert extra["class_separation"]["size_bytes"] == 697
assert extra["class_separation"]["sha256"] == "00840d6c82d4bf7f578f1766d3e153a401a3146ee60f355dbee8f185b8669c68"
assert inventory["paths_trees_and_grids_present"] is False
assert all(v["matches_preprint_euclidean_build"] for v in extra["family379_tex_hashes"].values())

out = AGENT_DIR / "sources_snapshot.json"
with open(out, "w", encoding="utf-8") as f:
    json.dump(snapshot, f, indent=1, sort_keys=True)
    f.write("\n")
print("wrote", out)
print("size", out.stat().st_size)
print("sha256", sha256_bytes(out.read_bytes()))
