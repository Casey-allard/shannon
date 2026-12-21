#!/usr/bin/env python3
"""p1b-w1 primary-source audit: is there a Nov-2026 "flat-vs-contracting
spectral-point dichotomy" proving VP != VNP?

Offline, deterministic audit.  It reads sources_snapshot.json (captured
read-only from wick:/mnt/nvme2tb/shannon_exact_attack/refs/openai-math) and
prints exactly one JSON object.  It performs no network access and writes no
files.  Runtime: under one second.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SNAPSHOT_PATH = HERE / "sources_snapshot.json"

REQUIRED_PHRASES = [
    "flat-vs-contracting",
    "flat vs contracting",
    "contracting",
    "flat",
    "euclidean flat",
    "spectral flat",
    "ratio two",
    "dichotom",
    "compression",
    "tagged permutation",
    "cube exclusion",
]
CONTEXT_PHRASES = ["hinge", "tripod", "spectral point"]

CORE_EXCERPTS = [
    "vp_readme_edition_subsumption",
    "vp_abstract",
    "vp_hinge_setup",
    "vp_strict_shortening",
    "vp_stretch_theorem",
    "euclid_proof_strategy_two_questions",
    "euclid_assume_largest_flat",
    "euclid_proof_map_caption_script",
    "euclid_diagonal_start",
    "euclid_diagonal_price",
    "euclid_diagonal_end",
    "euclid_ports_start",
    "euclid_flat_definition_mean_width",
    "euclid_mean_width_theorem",
    "euclid_curvature_theorem",
    "euclid_hilbert_theorem",
    "euclid_ports_definition",
    "euclid_ports_proposition",
    "mmm_euclidean_flat_ratio_two",
    "mmm_tripod_intro",
    "mmm_tripod_principle",
    "mmm_compression_theorem",
    "mmm_volume_theorem",
    "circuit_ports_case_split",
    "circuit_when_expansion_fails",
    "circuit_when_expansion_holds",
    "circuit_log_poincare_intro",
    "circuit_log_poincare_theorem",
]

SENTENCE_VERDICT = (
    "Not verifiable from the available primary sources as stated: no LaTeX "
    "source of the five audited Nov-23/24-2026 preprints contains the phrase "
    "'flat-vs-contracting' / 'flat vs contracting' or even the word stem "
    "'dichotom'; every 'contracting' occurrence (10/10) is ordinary tensor-index "
    "or wire contraction. The verified primary organising principles are "
    "(i) the VP/VNP Nov-23 strict-shortening hinge, (ii) the Nov-24 Circuit "
    "ports/no-ports case split over field characteristic, and (iii) proofs by "
    "contradiction on Euclidean spectral flats / grid computations."
)


def main():
    with open(SNAPSHOT_PATH, "rb") as f:
        raw = f.read()
    snapshot_sha = hashlib.sha256(raw).hexdigest()
    snap = json.loads(raw.decode("utf-8"))

    pc = snap["phrase_counts"]
    ph = snap["phrase_hits"]
    files = snap["files"]

    # ---------- hard checks derived from the snapshot ----------------------
    assert pc["flat-vs-contracting"]["total"] == 0
    assert pc["flat vs contracting"]["total"] == 0
    assert snap["variant_zero_phrase_counts"] == {"flat vs. contracting": 0}
    assert pc["dichotom"]["total"] == 0
    assert pc["contracting"]["total"] == 10
    assert pc["hinge"]["total"] == 3
    assert set(pc["hinge"]["by_file"]) == {
        "VP-and-VNP-are-different-November-23-2026/build/Paper.tex"
    }
    assert snap["search_scope"]["tex_file_count"] == 98
    assert snap["paths_trees_and_grids_present_on_disk"] is False
    assert snap["paths_trees_and_grids_git_HEAD"]["phrase_totals"]["dichotom"] == 0
    assert snap["paths_trees_and_grids_git_HEAD"]["phrase_totals"]["contracting"] == 0
    assert snap["lean_in_git_HEAD"]["class_separation_exists_on_disk"] is False
    assert snap["lean_in_git_HEAD"]["class_separation_size_bytes"] == 697
    assert (
        snap["lean_in_git_HEAD"]["class_separation_sha256"]
        == "00840d6c82d4bf7f578f1766d3e153a401a3146ee60f355dbee8f185b8669c68"
    )
    assert all(
        v["matches_preprint_euclidean_build"]
        for v in snap["family379_tex_duplicate_check"].values()
    )

    contracting_hits = [
        {"file": h["file"], "line": h["line"], "occurrences": h["n"], "text": h["text"]}
        for h in ph["contracting"]
    ]
    contracting_flat_or_spectral = [
        h for h in contracting_hits
        if any(w in h["text"].lower() for w in ("flat", "spectral", "dichotom"))
    ]
    assert contracting_flat_or_spectral == []

    hinge_hits = [
        {"file": h["file"], "line": h["line"], "occurrences": h["n"], "text": h["text"]}
        for h in ph["hinge"]
    ]
    assert [h["line"] for h in hinge_hits] == [188, 195]

    vp_dir = "VP-and-VNP-are-different-November-23-2026"

    # ---------- phrase audit block -----------------------------------------
    phrase_audit = {}
    for p in REQUIRED_PHRASES:
        entry = {
            "total_occurrences": pc[p]["total"],
            "hit_lines": pc[p]["hit_lines"],
            "by_preprint_nonzero": {d: n for d, n in pc[p]["by_preprint"].items() if n},
            "hits": [
                {
                    "file": h["file"],
                    "line": h["line"],
                    "occurrences": h["n"],
                    "text": h["text"],
                }
                for h in ph[p]
            ],
        }
        phrase_audit[p] = entry

    context_audit = {}
    for p in CONTEXT_PHRASES:
        context_audit[p] = {
            "total_occurrences": pc[p]["total"],
            "hit_lines": pc[p]["hit_lines"],
            "by_preprint_nonzero": {d: n for d, n in pc[p]["by_preprint"].items() if n},
        }
    context_audit["hinge"]["hits"] = hinge_hits
    context_audit["hinge"]["interpretation"] = (
        "Only in VP/VNP Nov-23 Paper.tex; \\section{The hinge} introduces the "
        "strict-shortening hinge (Definition thm:shortening, 'If wire cannot be "
        "saved', Theorem thm:stretch). The word 'hinge' is absent from all four "
        "Nov-24 preprints."
    )

    # ---------- provenance summary -----------------------------------------
    provenance = {
        "source": snap["remote"],
        "preprints": {},
        "paths_trees_and_grids": {
            "present_on_disk_in_preprints_listing": snap["paths_trees_and_grids_present_on_disk"],
            "tracked_in_git_HEAD": True,
            "tracked_file_count": len(snap["paths_trees_and_grids_git_HEAD"]["files"]),
            "phrase_totals_over_tracked_tex_and_readme": snap["paths_trees_and_grids_git_HEAD"]["phrase_totals"],
            "note": (
                "README of VP/VNP Nov 23 links ../Paths-trees-and-grids-separate-"
                "Valiants-hierarchy-November-24-2026/paper.pdf.  That directory is "
                "absent from the wick working-tree listing of preprints/ and is "
                "tracked in git HEAD (16 files, git object hashes in snapshot)."
            ),
        },
        "lean_referenced_by_readmes": {
            "class_separation_lean_exists_on_disk": snap["lean_in_git_HEAD"]["class_separation_exists_on_disk"],
            "class_separation_lean_tracked_in_git_HEAD": True,
            "class_separation_lean": {
                "path_in_repo_at_HEAD": "lean/OAI/Computability/VPVNP/ClassSeparation.lean",
                "blob_sha1": snap["lean_in_git_HEAD"]["class_separation_blob_sha1"],
                "size_bytes": snap["lean_in_git_HEAD"]["class_separation_size_bytes"],
                "sha256": snap["lean_in_git_HEAD"]["class_separation_sha256"],
                "lines": snap["lean_in_git_HEAD"]["referenced_files"][
                    "lean/OAI/Computability/VPVNP/ClassSeparation.lean"
                ]["lines"],
                "note": (
                    "The wick copy has no checked-out lean/ directory; the file is "
                    "read from the git HEAD blob and is NOT compiled or type-checked "
                    "in this audit.  The README reference is therefore present in "
                    "the repository object database but not on the working tree."
                ),
            },
            "other_referenced_files_in_git_HEAD": snap["lean_in_git_HEAD"]["referenced_files"],
        },
        "family379_tex_duplicate_check": {
            "note": (
                "refs/family379_tex/*.tex (10 files) are byte-identical to the "
                "corresponding preprints/Euclidean-geometry.../build/*.tex files."
            ),
            "all_ten_match_euclidean_build": True,
        },
    }
    for d, s in snap["preprint_summary"].items():
        provenance["preprints"][d] = {
            "README_sha256": s["readme_sha256"],
            "README_bytes": s["readme_size"],
            "paper_pdf_sha256": s["paper_pdf_sha256"],
            "paper_pdf_bytes": s["paper_pdf_size"],
            "tex_files": s["tex_files"],
            "tex_words": s["tex_words"],
        }

    # ---------- excerpts ----------------------------------------------------
    excerpts_out = []
    for key in CORE_EXCERPTS:
        e = snap["excerpts"][key]
        excerpts_out.append(
            {
                "key": key,
                "file": e["file"],
                "lines": "%d-%d" % (e["start_line"], e["end_line"]),
                "note": e["note"],
                "verbatim": e["verbatim"],
            }
        )

    # ---------- repo paraphrase assessment ----------------------------------
    para = snap["repo_paraphrase"]

    audit = {
        "agent": "p1b-w1",
        "pod": "pod1_transplant",
        "subteam": "algebraic_geometry",
        "audit_subject": snap["audit_subject"],
        "status": "killed",
        "status_scope": (
            "Killed as a primary-source attribution only: the literal claim that "
            "the Nov-2026 VP != VNP proof is a 'flat-vs-contracting spectral-point "
            "dichotomy' is unattested in the audited LaTeX sources.  This does NOT "
            "refute the preprints' theorems, which were not re-proved here."
        ),
        "claim": (
            "No verbatim or named 'flat-vs-contracting spectral-point dichotomy' exists "
            "in the five audited Nov-23/24-2026 family-379 LaTeX sources; the verified "
            "primary content is the VP/VNP strict-shortening hinge, the Circuit ports/"
            "no-ports case split, and proof-by-contradiction spectral-flat / grid "
            "arguments."
        ),
        "snapshot": {
            "file": "sources_snapshot.json",
            "schema": snap["snapshot_schema"],
            "sha256": snapshot_sha,
            "bytes": len(raw),
        },
        "provenance": provenance,
        "phrase_audit": {
            "scope": snap["search_scope"],
            "required_phrases": phrase_audit,
            "context_phrases": context_audit,
            "readme_phrase_counts": snap["readme_phrase_counts"],
        },
        "verdict": {
            "literal_or_named_flat_vs_contracting_theorem_found": False,
            "flat_vs_contracting_occurrences": 0,
            "variant_phrase_counts_checked": snap["variant_zero_phrase_counts"],
            "dichotom_stem_occurrences_across_all_latex": pc["dichotom"]["total"],
            "contracting_occurrences": pc["contracting"]["total"],
            "contracting_occurrences_in_tensor_or_wire_contraction_sense": pc["contracting"]["total"],
            "contracting_occurrences_mentioning_flat_spectral_or_dichotom": len(contracting_flat_or_spectral),
            "vp_vnp_nov23_flat_occurrences": pc["flat"]["by_preprint"][vp_dir],
            "vp_vnp_nov23_spectral_point_occurrences": pc["spectral point"]["by_preprint"][vp_dir],
            "vp_vnp_nov23_hinge_occurrences": pc["hinge"]["by_preprint"][vp_dir],
            "one_sentence": SENTENCE_VERDICT,
        },
        "closest_actual_primary_statements": {
            "summary": [
                {
                    "label": "VP/VNP Nov 23 - The hinge (strict shortening)",
                    "where": "VP-and-VNP-are-different-November-23-2026/build/Paper.tex:185-195, 197-211, 231-238, 278-288",
                    "what": (
                        "If no strict shortening of the diameter tensor C_{D,m} works, an "
                        "expander-plus-hub-displacement argument proves Theorem thm:separation; "
                        "if a strict shortening exists, Theorem thm:stretch boosts the border "
                        "cost to 2^{n^sigma}.  This is the primary 'hinge'."
                    ),
                },
                {
                    "label": "Euclidean Nov 24 - spectral flat definition and Theorem thm:flats",
                    "where": "Euclidean-geometry.../build/intro.tex:166-177, 204-211; ew.tex:1-8, 161-166; port-graphs.tex:20-36, 56-59; diagonal.tex:1-7, 301-310",
                    "what": (
                        "A spectral flat is a copy of R^d with compatible spectral prices "
                        "whose binary wires cost Euclidean lengths; Theorem thm:flats states "
                        "one exists in every positive finite dimension over every field.  "
                        "Theorem thm:flatlaw fixes the shared-label price to mean width.  "
                        "Proof is by contradiction: a largest flat dimension k excludes "
                        "the corners of a Euclidean (k+1)-cube; cube exclusion gives ports/"
                        "bounded-degree port graphs, exact compression with tagged "
                        "permutations, approximate tagged gates, simulation, and a diagonal "
                        "contradiction (intro.tex:204-249, 251-314)."
                    ),
                },
                {
                    "label": "MMM Nov 24 - Euclidean flats give ratio two; different geometry needed for 9/4",
                    "where": "The-matrix-multiplication.../build/intro.tex:143-155, 188-198; boundary.tex:1-35; obstruction.tex:28-60",
                    "what": (
                        "'Prices coming from Euclidean flats give ratio two.  A different "
                        "geometry is needed to reach 9/4.'  The critical tripod has three "
                        "unit arms, common-label rate 8/3 and ratio 6/(8/3)=9/4; under the "
                        "strict-saving hypothesis such a tripod cannot occur; compression "
                        "of tensor powers (Theorem thm:shaving) then contradicts list-"
                        "distinctness volume (Theorem thm:many)."
                    ),
                },
                {
                    "label": "Circuit Nov 24 - ports vs no-ports case split",
                    "where": "Circuit-lower-bounds.../build/intro.tex:131-140, 144-166, 183-197; entropy.tex:4-13, 54-65",
                    "what": (
                        "A characteristic admits ports if regular bounded-degree graphs of "
                        "unbounded order satisfy a uniform Poincare inequality in all of its "
                        "Hadamard spectral spaces.  'Either outcome gives a circuit lower "
                        "bound.'  No ports: exterior minors on one placement of the rows, "
                        "entropy giving Theorem thm:loggraph (beta >= c log n / log(d+1)).  "
                        "Ports: compression/self-simulation contradiction.  The word "
                        "'dichotomy' is not used and the split is by characteristic, not "
                        "by a 'contracting spectral point'."
                    ),
                },
            ],
            "verbatim_excerpts": excerpts_out,
        },
        "repo_paraphrase_assessment": {
            "path": para["path"],
            "sha256": para["sha256"],
            "bytes": para["size"],
            "excerpt": para["excerpt"],
            "supported_by_primary_text": [
                "Euclidean spectral flats and mean-width geometry are real primary objects (Theorem thm:flatlaw and Theorem thm:hilbert).",
                "The quotation 'Prices coming from Euclidean flats give ratio two. A different geometry is needed to reach 9/4.' is verbatim, at The-matrix-multiplication.../build/intro.tex:154-155.",
                "A tripod at three unit-arm tips with common-label rate 8/3 and ratio 9/4 exists in the MMM paper (intro.tex:188-191; boundary.tex:1-14).",
                "A ports/no-ports case split over field characteristic exists in Circuit intro.tex:131-140,144-166,183-197 and entropy.tex Theorem thm:loggraph, though the word 'dichotomy' never appears.",
                "VP/VNP Nov 23 has an explicit 'hinge' (Paper.tex:185-195 and section 'The hinge' at 195).",
            ],
            "repo_interpretive_synthesis_not_verbatim": [
                "The unified label 'Asymptotic-Spectrum Hinge Dichotomy' is the repository's synthesis: 'hinge' occurs only in VP/VNP Nov-23 Paper.tex (3 occurrences, lines 188 and 195; line 195 x2) and 'dichotom*' occurs 0 times in all 98 audited .tex files.",
                "Branch 1 'Non-Euclidean / No-Ports Geometry' and Branch 2 'Ports / Flat Rigidity => Compression-to-Contradiction' are not stated as a dichotomy in any single primary theorem. Circuit splits by port admission (either outcome gives a lower bound); Euclidean proves spectral-flat existence by contradiction; MMM excludes a tripod under the strict-saving hypothesis.",
                "The Lovasz theta(C7) analogy ('exact complexity analogue of Lovasz vartheta(C7) stalling at the flat Hilbert-space bound') is repository interpretation; the audited primary texts state no graph/Shannon-capacity or C7 analogy in this context.",
            ],
            "attribution_corrections": [
                "The quotation 'Prices coming from Euclidean flats give ratio two. A different geometry is needed to reach 9/4.' is in The-matrix-multiplication.../build/intro.tex:154-155, not in Euclidean-geometry.../build/intro.tex.",
                "'a port-free Hadamard cone violating uniform Poincare expansion by Omega(log n) in entropy.tex' corresponds to Circuit entropy.tex:4-13 and Theorem thm:loggraph (lines 54-65): beta >= c log n / log(d+1) for classes of Hadamard spaces without ports; 'cone' is not in that theorem's statement.",
                "The primary VP/VNP dichotomy is the strict-shortening hinge (no strict shortening => direct hub-displacement lower bound; strict shortening exists => Theorem thm:stretch), not flat-vs-contracting.",
            ],
        },
        "not_verified_or_out_of_scope": [
            "No occurrence of 'flat-vs-contracting', 'flat vs contracting', 'flat vs. contracting', 'contracting spectral point', or any 'dichotom*' string in the 98 audited .tex files (167971 words).",
            "The Paths-trees-and-grids... preprint is absent from the wick preprints working-tree listing; only its git HEAD object-tree file list and sha256s are recorded (16 files; its tracked .tex/README have 0 'contracting', 0 'dichotom', 9 'flat').  Its proof text was not audited.",
            "The referenced Lean files are absent from the wick working tree; hashes/sizes are from git HEAD blobs (ClassSeparation.lean: blob 513ce5b4..., 697 bytes, 29 lines, sha256 00840d6c...).  Lean was not compiled or axiom-audited here.",
            "PDF text was not parsed; only README and LaTeX sources were audited; paper.pdf hashes are recorded.  LaTeX sources are treated as the full proof text, as their READMEs state.",
            "No web search: the audit covers the local wick snapshot of openai-math at git HEAD 3344da59991ed94f9ba711217b29c1d760badfa6 (2026-11-24 16:18:47 -0800).",
        ],
        "falsifier": (
            "Find in any of the five audited preprints' LaTeX sources (or in the tracked "
            "Paths-trees-and-grids preprint) a theorem/definition whose statement or "
            "label is a 'flat-vs-contracting' (or 'contracting spectral point') "
            "dichotomy; the snapshot records 0 occurrences of 'flat-vs-contracting', "
            "'flat vs contracting' and 'dichotom' across all 98 .tex files, and all 10 "
            "'contracting' hits are ordinary tensor/wire contraction.  Alternatively "
            "show that the audited git HEAD/blobs changed (snapshot sha256 "
            + snapshot_sha + ")."
        ),
        "closed_bucket_check": {
            "closest_buckets": [3, 4],
            "why_not_closed": (
                "Not a candidate mechanism and no bound is proposed: is_candidate=false, "
                "gate_passed=false.  The audit only classifies source provenance.  The "
                "verified Euclidean-flat/Hilbert mean-width geometry is the continuous "
                "tensor-spectrum analogue closest to Bucket 3 (Hilbert-space/PSD), and "
                "the ports/no-ports Poincare expansion split is closest to Bucket 4 "
                "(Banach-space/operator-norm extensions); no c7 spectral point is built "
                "and no closed-bucket construction is re-proposed."
            ),
        },
        "is_candidate": False,
        "gate_passed": False,
    }

    print(json.dumps(audit, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
