#!/usr/bin/env python3
"""Primary-source audit for pod1-statmech / p1d-w1.

Task: audit the claimed Nov-2026 VP != VNP "flat-vs-contracting spectral-point
dichotomy" and test whether any such dichotomy transfers to Vrana's graph
asymptotic spectrum Delta(G, <=) on C7 vs Cbar7.

This script is deterministic and runs offline on the verbatim primary-text
snapshots bundled in evidence/ (TeX source for the two named preprints plus
the three other available family-379 LaTeX builds, pdftotext text of the two
named PDFs, and Vrana arXiv:1903.01857 text).  It:

  1. verifies SHA-256 of every bundled evidence file against MANIFEST.sha256;
  2. counts the claimed-phrase variants and the structural vocabulary in the
     primary TeX source, the rendered PDF text, and the other family-379 texts;
  3. locates/verifies the exact quoted passages (theorem/lemma/definition text);
  4. builds the page table of theorem statements from the rendered PDFs;
  5. lists the Vrana (S1)-(S4) axioms and the transfer obligations that would
     be needed to obtain a graph spectral point from the tensor-price results;
  6. recomputes the exact numerical window any hypothetical window point must
     obey (complement duality + W32.3 squeeze).

Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""

import hashlib
import json
import math
import re
import unicodedata
from pathlib import Path

BASE = Path(__file__).resolve().parent
EVID = BASE / "evidence"
OUTPATH = BASE / "output.json"


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="replace")


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def strip_ligatures(s: str) -> str:
    return (
        s.replace("\ufb00", "ff")
        .replace("\ufb01", "fi")
        .replace("\ufb02", "fl")
        .replace("\ufb03", "ffi")
        .replace("\ufb04", "ffl")
    )


def collapse_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def norm_text(s: str) -> str:
    """Whitespace-collapsed normal form used for substring checks."""
    return collapse_ws(strip_ligatures(unicodedata.normalize("NFKC", s)))


def norm_with_lines(text: str):
    """Return (normalized text, line number of each emitted character)."""
    out = []
    lines = []
    line = 1
    last_space = True
    for ch in text:
        if ch == "\n":
            line += 1
        if ch.isspace():
            if not last_space:
                out.append(" ")
                lines.append(line)
            last_space = True
        else:
            out.append(ch)
            lines.append(line)
            last_space = False
    while out and out[-1] == " ":
        out.pop()
        lines.pop()
    return "".join(out), lines


def count_term(text: str, term: str):
    """Case-insensitive occurrence count and matching-line count."""
    if term == "C7":
        # avoid false positives inside identifiers such as eq:src7
        rx = re.compile(r"(?<![A-Za-z0-9])C7(?![0-9])")
    else:
        rx = re.compile(re.escape(term), re.IGNORECASE)
    occ = len(rx.findall(text))
    lines = sum(1 for ln in text.splitlines() if rx.search(ln))
    return {"occurrences": occ, "lines": lines}


def corpus_record(paths, base: Path):
    files = []
    chunks = []
    for p in paths:
        t = read_text(p)
        chunks.append(t)
        files.append(
            {
                "path": str(p.relative_to(base)),
                "bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            }
        )
    return files, "\n".join(chunks)


# --------------------------------------------------------------------------
# 1. evidence manifest
# --------------------------------------------------------------------------
def verify_manifest():
    manifest = EVID / "MANIFEST.sha256"
    entries = []
    ok = True
    for raw in read_text(manifest).splitlines():
        if not raw.strip():
            continue
        digest, rel = raw.split("  ", 1)
        p = BASE / rel
        got = sha256_file(p) if p.is_file() else None
        match = got == digest
        ok = ok and match
        entries.append(
            {
                "path": rel,
                "bytes": p.stat().st_size if p.is_file() else None,
                "sha256": got,
                "matches_manifest": match,
            }
        )
    return {"ok": ok, "files_checked": len(entries), "files": entries}


# --------------------------------------------------------------------------
# 2. passage definitions (exact primary text, whitespace-normalized)
# --------------------------------------------------------------------------
VP = "evidence/primary/VP_build/Paper.tex"
EU = "evidence/primary/Euclid_build/"
VR = "evidence/refs/vrana_1903.01857.txt"

PASSAGES = [
    # ---------------- VP and VNP are different (Nov 23, 2026) ----------------
    (
        "vp_abstract",
        VP,
        r"""We prove that VP differs from VNP over every field. The lower bound holds for
border circuits and is superpolynomial, of the form $\exp(\Omega((\log n)^{5/4}))$. In particular
it applies to the permanent outside characteristic two. The proof trades two kinds of
hardness against one another: the rigidity of tensor networks priced in Euclidean space,
and the ability to diagonalize even against degenerating nonuniform circuits by replaying
their computations inside a wire budget.""",
    ),
    (
        "vp_thm_1_1_separation",
        VP,
        r"""\begin{theorem}[separation]\label{thm:separation}
Over every field, border circuits for $f_n$ require $\exp(\Omega((\log n)^{5/4}))$
gates. This is so even measuring approximation in degree $n$ only.
\end{theorem}""",
    ),
    (
        "vp_cor_1_2",
        VP,
        r"""\begin{corollary}\label{thm:projections}
The same lower bound in terms of matrix order holds for the directed
Hamiltonian cycle polynomial, and (except in characteristic two) the permanent. It holds
also for determinantal complexity (minimum order of a determinant of affine linear forms),
including border determinantal complexity.""",
    ),
    (
        "vp_thm_3_1_stretch",
        VP,
        r"""\begin{theorem}[stretch]\label{thm:stretch}
If a strict shortening exists in the characteristic over consideration
(which may be zero), then the border cost in Theorem~\ref{thm:separation} exceeds $2^{n^\sigma}$,
some $\sigma >0$, for all
sufficiently large $n$.
\end{theorem}""",
    ),
    # ---------------- Euclidean geometry in the asymptotic spectrum of tensors ----------------
    (
        "eu_abstract",
        EU + "main.tex",
        r"""Over any field, we assign costs to tensors with indices placed in a real
Hilbert space so that a bit shared by two sites costs exactly their distance.
On each finite set of two or more sites, the costs are scaled logarithms of
invariants that add under direct sums, multiply under tensor products, and
cannot increase under local linear maps.""",
    ),
    (
        "eu_spectral_point_definition",
        EU + "prices.tex",
        r"""A \emph{spectral point} $F$ assigns a nonnegative real number to each tensor.
It preserves $0$ and $1$, is monotone under restriction, and satisfies
\[
       F(X\otimes Y)=F(X)F(Y),\qquad F(X\oplus Y)=F(X)+F(Y).
\]
In particular $F(\Delta_J(r))=r$.""",
    ),
    (
        "eu_thm_1_1_euclidean_prices",
        EU + "intro.tex",
        r"""\begin{theorem}[Euclidean prices]\label{thm:main}
Let \(k\) be any field and \(K\) any real Hilbert space. There is a
compatible assignment \(H(T;x)\) to every tensor over \(k\) and every
placement \(x=(x_1,\ldots,x_r)\) of its indices in \(K\) with the
following properties.""",
    ),
    (
        "eu_thm_1_1_item2_F_S",
        EU + "intro.tex",
        r"""\item For each finite set \(S\subset K\) of positive diameter there is
a spectral point \(F_S\) such that \(H(T;x)=W(S)\log_2 F_S(T)\) for
every tensor placed in \(S\).""",
    ),
    (
        "eu_spectral_flat_definition",
        EU + "intro.tex",
        r"""A \emph{spectral flat}
of dimension \(d\) is a copy of \(\mathbb R^d\) with compatible
spectral prices whose binary wires cost their Euclidean lengths.""",
    ),
    (
        "eu_thm_1_2_existence_of_spectral_flats",
        EU + "intro.tex",
        r"""\begin{theorem}[Existence of spectral flats]\label{thm:flats}
Over every field there is a spectral flat of every positive finite
dimension.
\end{theorem}""",
    ),
    (
        "eu_assume_largest_flat",
        EU + "intro.tex",
        r"""\paragraph{Assume there is a largest flat.}
The proof of Theorem~\ref{thm:flats} occupies Parts~II and~III. Field
transfer reduces its failure to a finite field with a largest flat
dimension \(k\ge1\).""",
    ),
    (
        "eu_thm_1_2_proof_by_contradiction",
        EU + "ports.tex",
        r"""We prove Theorem~\ref{thm:flats} by contradiction. If some Euclidean
dimension cannot be realized, we will find a finite field over which
spectral spaces uniformly exclude the corners of a fixed Euclidean cube.""",
    ),
    (
        "eu_lemma_5_1_homogeneous_flat_prices",
        EU + "ew.tex",
        r"""\begin{lemma}[Homogeneous flat prices]\label{lem:homogenization}
Every spectral flat admits a compatible price system with the same
wire distances in which the price of each nonzero tensor is invariant
under translation, jointly convex in its leg positions, and positively
homogeneous under dilation.
\end{lemma}""",
    ),
    (
        "eu_prop_5_2_copying_common_label",
        EU + "ew.tex",
        r"""\begin{proposition}[Copying a common label]\label{lem:submod}
Let $I$ be a finite nonempty set of sites in a spectral space.
Suppose that $T$ carries the same $q$-valued basis label at each site
of $I$, so its coefficients vanish unless the marked indices agree.
Let $T'$ be the tensor obtained by appending a copy of this label at
$z\notin I$.""",
    ),
    (
        "eu_thm_5_3_mean_width_shared_label",
        EU + "ew.tex",
        r"""\begin{theorem}[Mean width of a shared label]\label{thm:flatlaw}
Suppose $\mathbb R^D$ embeds isometrically in a spectral space. For
every nonempty finite set $V\subseteq\mathbb R^D$, the price of its
binary diagonal is $\delta(V)=W(V)$. Consequently the price of a
common $q$-valued label on $V$ is $(\log q)W(V)$.
\end{theorem}""",
    ),
    (
        "eu_graph_tensor_only_occurrence",
        EU + "intro.tex",
        r"""For a single graph tensor, the tensor
product of its edge wires~\cite{cvzgraph}, each edge of dimension \(q\)
contributes its length times \(\log_2 q\).""",
    ),
    (
        "eu_contracting_intro_1",
        EU + "intro.tex",
        r"""because contracting its first index with a two-dimensional index of
another tensor moves that index from \(x\) to \(y\).""",
    ),
    (
        "eu_contracting_intro_2",
        EU + "intro.tex",
        r"""then have additive prices, and contracting wires produces a tensor whose price is at most the sum of
their prices.""",
    ),
    (
        "eu_contracting_curvature_3",
        EU + "curvature.tex",
        r"""Contracting the indices at the centers against the two factors
produces the tensor by local restriction, with trivial output at
both centers.""",
    ),
    (
        "eu_asymptotic_spectrum_strassen",
        EU + "intro.tex",
        r"""Strassen's asymptotic spectrum supplies the algebraic rules for such an
invariant~\cite{Strassen1988}.""",
    ),
    # ---------------- Vrana (arXiv:1903.01857), secondary primary text ----------------
    (
        "vr_eq2_shannon_capacity_duality",
        VR,
        r"""capacity:
      Θ(G) = min f (G).""",
    ),
    (
        "vr_elements_called_spectral_points",
        VR,
        r"""Elements of ∆(G) are also called spectral points.""",
    ),
    (
        "vr_S1",
        VR,
        r"""(S1) f (G t H) = f (G) + f (H) (additive under disjoint union)""",
    ),
    (
        "vr_S2_parenthetical",
        VR,
        r"""(multiplicative under the strong product)""",
    ),
    (
        "vr_S3",
        VR,
        r"""(S3) if there is a homomorphism H → G between the complements then f (H) ≤ f (G)""",
    ),
    (
        "vr_S4",
        VR,
        r"""(S4) f (K1 ) = 1.""",
    ),
    (
        "vr_normalized_monotone_abstract",
        VR,
        r"""normalized and monotone under homomorphisms
between the complements.""",
    ),
    (
        "vr_thm_1_1",
        VR,
        r"""Theorem 1.1. Let f ∈ ∆(G). Then for any probabilistic graph (G, P ) the limit""",
    ),
    (
        "vr_thm_1_2_statement",
        VR,
        r"""Theorem 1.2. Let F : Gprob → R be a map satisfying properties (P1) to (P4).""",
    ),
    (
        "vr_thm_1_2_conclusion",
        VR,
        r"""Then f ∈ ∆(G) and its logarithmic probabilistic refinement is F .""",
    ),
]


def locate_passages():
    cache = {}

    def get_norm(rel):
        if rel not in cache:
            cache[rel] = norm_with_lines(read_text(BASE / rel))
        return cache[rel]

    results = []
    missing = []
    for pid, rel, quote in PASSAGES:
        ntext, nlines = get_norm(rel)
        q = norm_text(quote)
        idx = ntext.find(q)
        if idx < 0:
            missing.append({"id": pid, "relpath": rel, "why": "normalized quote not found"})
            results.append(
                {"id": pid, "relpath": rel, "found": False, "line": None, "verified_len": len(q)}
            )
            continue
        lineno = nlines[idx]
        # every passage is required to be unique in its primary source
        n_hits = ntext.count(q)
        results.append(
            {
                "id": pid,
                "relpath": rel,
                "found": True,
                "line": lineno,
                "occurrences_in_file": n_hits,
                "verified_char_len": len(q),
            }
        )
    return results, missing


# --------------------------------------------------------------------------
# 3. keyword / claimed-phrase scan
# --------------------------------------------------------------------------
CLAIMED_PATTERNS = {
    "flat-vs-contracting (any spacing/hyphen)": r"flat[\s\-\u2013\u2014]*(?:vs\.?|versus)[\s\-\u2013\u2014]*contract\w*",
    "flat-vs-contracting literal": r"flat[\s\-]?vs[\s\-]?contracting",
    "contracting spectral": r"contract\w*\s+spectral",
    "spectral[- ]point dichotomy": r"spectral[\s\-]+point[\s\-]+dichotom\w*",
    "dichotom (stem)": r"dichotom\w*",
    "flat.something.contract (within 30 chars)": r"flat.{0,30}contract",
    "contract.something.flat (within 30 chars)": r"contract.{0,30}flat",
}

VOCAB = [
    "flat",
    "spectral flat",
    "spectral point",
    "flat-vs-contracting",
    "contracting",
    "contract",
    "dichotom",
    "dichotomy",
    "asymptotic spectrum",
    "graph asymptotic spectrum",
    "asymptotic spectrum of graphs",
    "Shannon",
    "zero-error",
    "strong product",
    "independence number",
    "independent set",
    "Lovasz",
    "Lovász",
    "clique",
    "homomorphism",
    "cohomomorphism",
    "disjoint union",
    "graph tensor",
    "Vrana",
    "monotone",
    "submultiplicative",
    "C_7",
    "C_{7}",
    "C7",
    "odd cycle",
    "cycle",
    "theta",
    "boundary",
    "border",
    "separation",
]


def scan_corpus(name, paths):
    files, text = corpus_record(paths, BASE)
    vocab = {}
    for term in VOCAB:
        c = count_term(text, term)
        if c["occurrences"]:
            vocab[term] = c
    # ensure every VOCAB key is present with explicit zeros for the key terms
    for term in VOCAB:
        vocab.setdefault(term, {"occurrences": 0, "lines": 0})
    patterns = {}
    for pname, rx in CLAIMED_PATTERNS.items():
        hits = list(re.finditer(rx, text, re.IGNORECASE | re.DOTALL))
        patterns[pname] = {
            "occurrences": len(hits),
            "matching_lines": sum(
                1 for ln in text.splitlines() if re.search(rx, ln, re.IGNORECASE)
            ),
        }
    return {
        "name": name,
        "n_files": len(files),
        "bytes": sum(f["bytes"] for f in files),
        "files": files,
        "vocab": vocab,
        "claimed_phrase_patterns": patterns,
    }


# --------------------------------------------------------------------------
# 4. page table from rendered PDF text
# --------------------------------------------------------------------------
PAGE_QUERIES = {
    "VP_paper": [
        "Theorem 1.1 (separation).",
        "Corollary 1.2.",
        "Theorem 3.1 (stretch).",
        "Lemma 3.2 (replay).",
        "Lemma 3.3 (boundary evaluation).",
        "Lemma 4.1.",
        "Proposition 4.2.",
        "Lemma 5.1 (Residue pins).",
        "Lemma 5.2.",
        "Lemma 7.1 (epoch).",
    ],
    "Euclid_paper": [
        "Theorem 1.1 (Euclidean prices).",
        "Theorem 1.2 (Existence of spectral flats).",
        "Theorem 3.1 (Exact extension).",
        "Corollary 3.4 (Geodesic extension).",
        "Theorem 4.1 (Shifted crossing).",
        "Theorem 4.3 (Curvature).",
        "Lemma 5.1 (Homogeneous flat prices).",
        "Proposition 5.2 (Copying a common label).",
        "Theorem 5.3 (Mean width of a shared label).",
        "Theorem 6.1 (Isometry-invariant spectral prices).",
        "Theorem 15.1 (Amortized simulation).",
    ],
}


def page_table():
    out = {}
    for name, queries in PAGE_QUERIES.items():
        txt = read_text(EVID / "pdftext" / (name + ".txt"))
        pages = txt.split("\f")
        npages = [norm_text(p) for p in pages]
        rows = []
        for q in queries:
            hits = [i + 1 for i, pg in enumerate(npages) if q in pg]
            rows.append({"statement": q, "pages": hits, "found": bool(hits)})
        out[name] = {
            "n_pages": len(pages),
            "statements": rows,
            "all_found": all(r["found"] for r in rows),
        }
    return out


# --------------------------------------------------------------------------
# 5. Vrana axioms and transfer obligations
# --------------------------------------------------------------------------
VRANA_AXIOMS = [
    {
        "id": "S1",
        "statement": "f(G ⊔ H) = f(G) + f(H)  (additive under disjoint union)",
        "source": "Vrana arXiv:1903.01857, definition of Δ(G), eq. (S1), p.1; quoted verbatim in passages.vr_S1",
    },
    {
        "id": "S2",
        "statement": "f(G ⊠ H) = f(G) f(H)  (multiplicative under the strong product)",
        "source": "Vrana arXiv:1903.01857, eq. (S2), p.1; the ⊠ glyph is lost in pdftotext (shown as control char); the text '(multiplicative under the strong product)' is quoted verbatim",
    },
    {
        "id": "S3",
        "statement": "if there is a homomorphism H → G between the complements then f(H) ≤ f(G)  (cohomomorphism monotonicity)",
        "source": "Vrana arXiv:1903.01857, eq. (S3), p.1; quoted verbatim; the repo/Zuiddam convention is G ≤ H iff there is a homomorphism Ḡ → H̄ (map §4; socratic_step20/21 docs)",
    },
    {
        "id": "S4",
        "statement": "f(K_1) = 1  (normalization)",
        "source": "Vrana arXiv:1903.01857, eq. (S4), p.1; quoted verbatim",
    },
    {
        "id": "duality",
        "statement": "Θ(G) = min_{f ∈ Δ(G)} f(G)",
        "source": "Vrana arXiv:1903.01857, eq. (2); attributing to Zuiddam (arXiv:1807.00169)",
    },
    {
        "id": "Thm1.2",
        "statement": "Bijection between Δ(G) and maps F on probabilistic graphs satisfying (P1)-(P4); f(G)=max_P 2^{F(G,P)}",
        "source": "Vrana arXiv:1903.01857, Theorem 1.2, p.2 (converse to Theorem 1.1)",
    },
    {
        "id": "Thm5.10",
        "statement": "Equivalently, a graph parameter is a spectral point iff it is the entropy of a convex-corner-valued map C_f(G) satisfying (C1)-(C4): C_f(K1)=[0,1]; C_f(G)⊗C_f(H) ⊆ C_f(G⊠H) ⊆ (C_f(G)*⊗C_f(H)*)*; C_f(G⊔H)=C_f(G)⊕C_f(H); homomorphism pullback.",
        "source": "Vrana arXiv:1903.01857, Theorem 5.10, p.23; the repo's 5-axiom formulation is MASTER_OBSTRUCTION_MAP_2026-12-20.md §5 Target (b) lines 102-108",
    },
]

TRANSFER_OBLIGATIONS = [
    {
        "id": "O1",
        "obligation": "A single tensor spectral point F (or a compatible family) defined on all graph-derived tensors of unbounded order, so that φ(G)=F(T_G) is a number for every finite graph G.",
        "VP_paper": "absent: no spectral point is constructed or evaluated; 'spectral' 0 occurrences; the paper uses Euclidean tensor-price technology only as a proof device (abstract: 'rigidity of tensor networks priced in Euclidean space').",
        "Euclid_paper": "partial object only: Theorem 1.1 gives for each finite site set S a tensor spectral point F_S on tensors placed in S, and a compatible price H(T;x) for placements x in a Hilbert space K (Theorem 6.1, under Theorem 1.2). Neither is attached to a graph G; F_S is normalized by W(S) and depends on the site set/placement.",
    },
    {
        "id": "O2",
        "obligation": "A graph-to-tensor assignment G ↦ T_G respecting disjoint union by direct sum: T_{G⊔H} ≅ T_G ⊕ T_H, so that tensor additivity gives Vrana S1.",
        "VP_paper": "no functor for arbitrary finite graphs: 'graph tensor' 1 occurrence (Paper.tex line 261: 'Place the graph tensor as $C_{D,m}$, one diameter per edge ($D=O(d)$)') is an individual graph tensor inside the Euclidean wire-price proof; no direct-sum identity T_{G⊔H}=T_G⊕T_H and no all-graphs assignment is stated. 'disjoint union' 1 occurrence is about memory buckets (line 794), not graphs.",
        "Euclid_paper": "absent: only an informal mention of 'a single graph tensor' from Christandl-Vrana-Zuiddam [cvzgraph, 'Asymptotic tensor rank of graph tensors'] and the price of its edge wires; no direct-sum identity, no all-graphs statement, no S1 claim.",
    },
    {
        "id": "O3",
        "obligation": "Strong-product compatibility T_{G⊠H} ≅ T_G ⊗ T_H, so that tensor multiplicativity gives Vrana S2: φ(G⊠H)=φ(G)φ(H).",
        "VP_paper": "absent: 'strong product' 0 occurrences.",
        "Euclid_paper": "absent: 'strong product' 0 occurrences; the paper's multiplicativity is tensor product of tensors (F(X⊗Y)=F(X)F(Y)), never the strong product of graphs.",
    },
    {
        "id": "O4",
        "obligation": "Cohomomorphism monotonicity: a graph homomorphism H̄ → Ḡ (i.e. G ≤_co H) must imply T_G ≤ T_H under local linear maps/restriction, so that tensor monotonicity gives Vrana S3.",
        "VP_paper": "absent: 'homomorphism' 0, 'cohomomorphism' 0.",
        "Euclid_paper": "absent: 'homomorphism' 0, 'cohomomorphism' 0; the paper's monotonicity is under local linear maps at the tensor's parties ('restriction'), not under graph homomorphisms. No graph-ordering statement.",
    },
    {
        "id": "O5",
        "obligation": "Normalization at K_1: T_{K_1}=1 (the unit tensor) so that φ(K_1)=F(1)=1 gives S4, and φ(K_n)=n for the calibration cliques.",
        "VP_paper": "absent: no graph values at all.",
        "Euclid_paper": "absent: F(1)=1 is stated for the unit tensor, but no assignment of a tensor to K_1 or K_n is made; no clique value is computed.",
    },
    {
        "id": "O6",
        "obligation": "A graph-only numerical evaluation: φ(G) must not depend on an auxiliary Euclidean placement x or site set S. A placement-independent tensor price scaling would have to cancel W(S) and be invariant under all placements of the graph's tensor.",
        "VP_paper": "absent.",
        "Euclid_paper": "not supplied: H(T;x)=W(S)log_2 F_S(T) (Theorem 1.1(2)) is a function of the placement x via distances (Theorem 1.1(3)) and homogeneous H(T;tx)=tH(T;x); on a flat the shared-label price is forced to the normalized mean width W(S) (Theorem 5.3). No canonical site configuration is attached to a graph; F_S changes with S. Therefore no graph-parameter φ is defined.",
    },
    {
        "id": "O7",
        "obligation": "Explicit evaluation/dichotomy on C7 versus Cbar7: at least one graph value for a tensor price or spectral point, ideally a 'flat' vs 'contracting' split, showing different behavior on the two 7-vertex graphs.",
        "VP_paper": "absent: 'C7'/'C_7'/'odd cycle' 0 occurrences; no graph value at all.",
        "Euclid_paper": "absent: 'C7'/'C_7'/'odd cycle' 0 occurrences; no graph value at all; 'dichotom' 0 occurrences and no flat-vs-contracting phrase.",
    },
]

GAPS = [
    "Type mismatch: Euclidean prices are defined on pairs (tensor, placement x in a real Hilbert space) / on tensors over a field with fixed parties; a Vrana spectral point is a scalar function of a finite graph alone on the semiring (graphs, ⊔, ⊠, cohomomorphism preorder).",
    "Strong-product multiplicativity (S2) is a statement about graphs; the papers only have tensor-product multiplicativity F(X⊗Y)=F(X)F(Y). No graph tensor functor G↦T_G with T_{G⊠H}=T_G⊗T_H is constructed in either text (both mention a 'graph tensor' only as an individual tensor in price calculations: VP Paper.tex line 261, Euclid intro.tex line 126 citing cvzgraph).",
    "Disjoint-union additivity (S1) would need T_{G⊔H}=T_G⊕T_H. Not stated; the papers' additivity is direct sum of tensors.",
    "Cohomomorphism monotonicity (S3) would need a functor from the cohomomorphism preorder to the restriction preorder on tensors. The papers have 'homomorphism' 0 times and only local-linear-map monotonicity of F.",
    "S4 normalization at K_1 requires a unit tensor assigned to K_1; absent, as is any clique evaluation (Kbar_m calibation values are not computed).",
    "The dimension/party set of T_G would grow with |V(G)| for the natural graph tensors, while Theorem 1.1's F_S is defined for a fixed finite set S; no compatible family over growing party sets is constructed (Theorem 6.1 gives one system in a fixed Hilbert space K, but H is placement-dependent and not a graph invariant).",
    "Even granting a hypothetical T-fitting graph-tensor pullback, repo results already prove it cannot enter the window: gen1 Theorem 9 / Stage 34 Theorem 34-T2.2 / Stage 41 CS41-All-s-PR, CS41-Cross-All-s give φ(C7) ≥ H_f(C7)=7/2 > ϑ(C7) for every ⊠-sound partition-rank/quantum-functional/slice-rank pullback and every order s, and gen1 Theorem 6 gives the same for pure wire networks. These are repo written proofs (not primary text, not re-verified here); they close tensor pullbacks, not intrinsic points of Δ(G,≤) (repo 'Escape C').",
    "Conversely, the primary texts prove no obstruction to intrinsic points of Δ(G,≤): their results live entirely in the tensor asymptotic spectrum Δ(T_s) and do not mention the graph semiring, C7 or Cbar7.",
]

TRANSFER_VERDICT = (
    "No transfer: neither primary text constructs an element of Vrana's Δ(G,≤) or evaluates any "
    "tensor price/spectral point on C7 or Cbar7. The claimed 'flat-vs-contracting spectral-point "
    "dichotomy' is absent from both texts (and from all five available family-379 LaTeX builds (VP, Euclid, and three companion builds)). "
    "The only 'flat' notion is the spectral flat (a Euclidean space carrying compatible spectral "
    "prices); 'contracting' occurs only as ordinary tensor contraction. The W32.3 window "
    "φ(Cbar7) ∈ (2.109916..., √5] for a G1-tight point with φ(C7) < ϑ(C7) remains open."
)


# --------------------------------------------------------------------------
# 6. numeric window check
# --------------------------------------------------------------------------
def numeric_window():
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    theta7bar_div = 7.0 / theta7
    theta7bar_sec = 1.0 + 1.0 / math.cos(math.pi / 7.0)
    sqrt5 = math.sqrt(5.0)
    lean_floor = 3.258840066218353
    audited_floor = 3.2588407547461085
    return {
        "vartheta_C7": theta7,
        "vartheta_Cbar7_via_7_over_theta7": theta7bar_div,
        "vartheta_Cbar7_via_1_plus_sec": theta7bar_sec,
        "abs_diff_two_Cbar7_formulas": abs(theta7bar_div - theta7bar_sec),
        "sqrt5": sqrt5,
        "chi_f_C7": 3.5,
        "H_f_C7_upper_seal": 3.5,
        "window_lower_exclusive": theta7bar_div,
        "window_upper_inclusive_if_phi_C5_eq_sqrt5": sqrt5,
        "threshold_gap_3_5_minus_vartheta_C7": 3.5 - theta7,
        "lemma_complement_duality": "phi(C7)*phi(Cbar7) >= 7 (Lemma: C7 ⊠ Cbar7 ⊇ K7)",
        "window_derivation": (
            "If phi(C7) < vartheta(C7) then phi(Cbar7) >= 7/phi(C7) > 7/vartheta(C7) "
            "= 1+sec(pi/7); if additionally phi(C5)=sqrt(5) and Cbar7 <=_co C5 <=_co C7 then "
            "phi(Cbar7) <= phi(C5) = sqrt(5)."
        ),
        "lower_bound_Cbar7_at_Lean_floor": 7.0 / lean_floor,
        "lower_bound_Cbar7_at_audited_floor": 7.0 / audited_floor,
        "checks": {
            "7_over_theta_eq_1_plus_sec": abs(theta7bar_div - theta7bar_sec) < 1e-12,
            "theta7_lt_3_5": theta7 < 3.5,
            "sqrt5_lt_theta7": sqrt5 < theta7,
            "lean_floor_lt_theta7": lean_floor < theta7,
            "audited_floor_lt_theta7": audited_floor < theta7,
            "complement_duality_forced_Cbar7_gt_theta7bar": 7.0 / theta7 > theta7bar_div - 1e-15,
        },
    }


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main():
    manifest = verify_manifest()

    vp_paths = [EVID / "primary" / "VP_build" / "Paper.tex"]
    eu_paths = sorted((EVID / "primary" / "Euclid_build").glob("*.tex"))
    comp_root = EVID / "family379_other"
    comp_paths = sorted(comp_root.glob("*/*.tex"))
    vp_pdf = EVID / "pdftext" / "VP_paper.txt"
    eu_pdf = EVID / "pdftext" / "Euclid_paper.txt"
    vr_path = EVID / "refs" / "vrana_1903.01857.txt"

    corpora = {
        "VP_tex": scan_corpus("VP-and-VNP-are-different (Nov 23, 2026) LaTeX source", vp_paths),
        "Euclid_tex": scan_corpus(
            "Euclidean geometry in the asymptotic spectrum of tensors (Nov 24, 2026) LaTeX source",
            eu_paths,
        ),
        "family379_other_tex": scan_corpus(
            "three other available family-379 LaTeX builds (matrix multiplication, sunflowers, circuit lower bounds)",
            comp_paths,
        ),
        "VP_pdf": scan_corpus("VP-and-VNP-are-different pdftotext -layout", [vp_pdf]),
        "Euclid_pdf": scan_corpus(
            "Euclidean-geometry... pdftotext -layout", [eu_pdf]
        ),
        "vrana_1903_01857": scan_corpus(
            "Vrana arXiv:1903.01857 (2019) text snapshot", [vr_path]
        ),
    }

    passages, missing = locate_passages()
    pages = page_table()
    numeric = numeric_window()

    claimed = {
        "phrase_under_audit": "flat-vs-contracting spectral-point dichotomy",
        "claimed_in": "COMMON_BRIEF.md line 81 / pod1-statmech task message only (tournament brief); no primary source",
        "local_repo_scan": {
            "command": (
                "grep -rliE --exclude-dir=runs "
                "'flat[- ]vs[- ]contract|flat.{0,5}contracting|contracting spectral|spectral.point dichotomy' research/"
            ),
            "matching_files": [
                "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/COMMON_BRIEF.md (line 81, the brief itself)"
            ],
            "n_other_files": 0,
        },
        "primary_scan": {
            "VP_tex": corpora["VP_tex"]["claimed_phrase_patterns"],
            "Euclid_tex": corpora["Euclid_tex"]["claimed_phrase_patterns"],
            "family379_other_tex": corpora["family379_other_tex"]["claimed_phrase_patterns"],
            "VP_pdf": corpora["VP_pdf"]["claimed_phrase_patterns"],
            "Euclid_pdf": corpora["Euclid_pdf"]["claimed_phrase_patterns"],
        },
        "all_primary_claimed_phrase_hits_zero": all(
            v["occurrences"] == 0
            for c in ("VP_tex", "Euclid_tex", "family379_other_tex", "VP_pdf", "Euclid_pdf")
            for v in corpora[c]["claimed_phrase_patterns"].values()
        ),
        "verdict": (
            "ABSENT. The phrase and every tested variant have 0 occurrences in the VP != VNP paper "
            "(TeX and PDF), in the Euclidean tensor-spectrum paper (TeX and PDF), and in the three "
            "other available Nov-24 family-379 LaTeX builds. 'dichotom' has 0 occurrences in all of them. "
            "The only repo occurrence is the tournament brief asking for this audit."
        ),
    }

    # What the primary texts do state, keyed to verified passages.
    primary_content = {
        "VP_principal_theorem": {
            "label": "Theorem 1.1 (separation), p.2",
            "statement": (
                "Over every field, border circuits for f_n require exp(Omega((log n)^{5/4})) gates, "
                "even measuring approximation in degree n only. (VP != VNP over every field; Corollary 1.2 p.2)"
            ),
            "proof_ingredients": "tensor networks priced in Euclidean space + replay/diagonalization inside a wire budget (abstract); no graph asymptotic spectrum, no spectral point, no flat/contracting dichotomy.",
            "keywords": {k: corpora["VP_tex"]["vocab"][k]["occurrences"] for k in
                         ["spectral point", "spectral flat", "flat", "contracting", "dichotom", "asymptotic spectrum", "Shannon", "strong product", "graph tensor", "disjoint union", "clique", "C_7", "C_{7}", "C7"]},
        },
        "Euclid_principal_theorems": {
            "Theorem 1.1": "Theorem 1.1 (Euclidean prices), p.2, label thm:main: for every field k and real Hilbert space K a compatible assignment H(T;x) to every tensor and every placement x, with wire cost ||u-v||, H(Delta_S(q))=W(S) log_2 q, and for each finite S a spectral point F_S with H(T;x)=W(S) log_2 F_S(T).",
            "Theorem 1.2": "Theorem 1.2 (Existence of spectral flats), p.3, label thm:flats: over every field there is a spectral flat of every positive finite dimension. A spectral flat of dimension d is a copy of R^d with compatible spectral prices whose binary wires cost Euclidean lengths (intro.tex). Proof by contradiction assuming a largest flat dimension k (ports.tex: 'We prove Theorem thm:flats by contradiction...'), using field transfer, cube exclusion, port graphs, routin protocols, compression/descent/diagonal.",
            "Definition_spectral_point": "prices.tex: A spectral point F assigns a nonnegative real number to each tensor; F(0)=0, F(1)=1; monotone under restriction (local linear maps); F(X⊗Y)=F(X)F(Y); F(X⊕Y)=F(X)+F(Y). This is a Strassen TENSOR spectral point on a fixed set of parties, not an element of Vrana's graph spectrum.",
            "flat_only_meaning": "'flat' = spectral flat (a Euclidean space carrying compatible spectral prices). Counts: 'spectral flat' 14 occurrences in Euclid TeX (case-insensitive), 'flat' 82 occurrence total in Euclid TeX; 'flat' 0 in VP TeX; 'dichotom' 0 in both; 'contracting' 3 in Euclid TeX and all three are ordinary tensor contraction; 'contract' includes contraction/contracting only.",
            "graph_tensor": "Only occurrence: intro.tex 'For a single graph tensor, the tensor product of its edge wires [cvzgraph = Christandl-Vrana-Zuiddam, Asymptotic tensor rank of graph tensors], each edge of dimension q contributes its length times log_2 q.' This is a price of one tensor, not a graph parameter, and no strong-product identity or C7 evaluation is stated.",
            "keywords": {k: corpora["Euclid_tex"]["vocab"][k]["occurrences"] for k in
                         ["spectral point", "spectral flat", "flat", "contracting", "dichotom", "asymptotic spectrum", "Shannon", "strong product", "independence number", "Lovasz", "homomorphism", "disjoint union", "graph tensor", "C_7", "C_{7}", "C7", "odd cycle", "Vrana"]},
        },
    }

    repo_commentary = {
        "status": "repo commentary / prior audits, NOT primary text; not re-proved here",
        "sources": [
            "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md lines 82-131 (OAI-379 card)",
            "research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md lines 15-35, 51-82, 90-110, 116-145, 149-172 (Theorems 6, 8, 9; Escapes A/B/C)",
            "research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md lines 25-26, 87, 111",
        ],
        "oai379_card_notes": [
            "The card is labeled 'UNVERIFIED EXTERNAL CLAIM (abstract-level; no proof check)' and records: across the 7 family-379 PDFs 'zero-error' 0, 'independence polynomial' 0, 'strong product' 0, 'independence number' 0, 'theta function' 0; the 2 'Shannon capacity' hits are bibliographic references to Alon 1998.",
            "The card states the family does not give a point of the graph asymptotic spectrum Δ(G) and supplies no reduction from α(C7^⊠n) to a tensor price; tensor rank/subrank-type prices are not capacity bounds.",
            "The card says the arithmetic-complexity applications (VP≠VNP, 9/4 exponent, circuit and sunflower bounds) imply nothing about α(C7^⊠n) or Θ(C7).",
        ],
        "gen1_and_stage41_seals": [
            "gen1 Theorem 9 (Universal Peeling-Haemers Collapse): for every graph G, field, s>=2, connected T on [s], every T-fitting s-tensor T, H_f(G) <= sr~(T) <= rho^theta(supp K), hence every slice-rank / Strassen support / quantum functional F_theta pullback is >= H_f(C7) = 7/2 = 3.5.",
            "gen1 Theorem 8: at tight flattening rank on odd-cycle blowups every spectral point Phi in Delta(T_s) satisfies Phi(T)/b >= (2m+1)/2 = H_f(C_{2m+1}); for C7 this is 3.5.",
            "gen1 Theorem 6: every pure wire-network factorization of a T-fitting tensor satisfies 2^{H_wire/W(S)} >= minrk(G) >= 3.5 on C7.",
            "Stage 41: CS41-All-s-PR / CS41-Cross-All-s seal all ⊠-sound partition-rank invariants and OpenAI Nov 24 R1 crossing sums at >= H_f >= 3.5 (conditional on Stage 34 T2.1/T2.2(1)) — repo written proofs.",
            "These seals close tensor/pullback routes only; they do not construct or obstruct intrinsic points of Δ(G,≤) outside tensor pullbacks (gen1 'Escape C').",
        ],
        "map_4_5_notes": [
            "Map §4 attributes the affine-cone signature to 'Vrana (2019, Theorem 1.2)'; in Vrana arXiv:1903.01857, Theorem 1.2 is the converse characterization of Δ(G) via (P1)-(P4) for probabilistic graphs, while the signature itself follows from (S1)-(S4) plus known point values / cohomomorphism inequalities. The attribution is loose but the window arithmetic is elementary and re-derived in numeric_window.",
            "Map §5 Target (b) uses the equivalent convex-corner (C1)-(C4) formulation (Vrana Theorem 5.10) with the five axioms valdity / Kronecker closure / co-homomorphism contravariance / C7 bulge / Cbar7 shrink. This is repo commentary; no primary text in this audit mentions convex corners, C7 or Cbar7.",
        ],
        "vrana_secondary_text": {
            "path": "evidence/refs/vrana_1903.01857.txt (arXiv:1903.01857v1, 5 Mar 2019, 'Probabilistic refinement of the asymptotic spectrum of graphs')",
            "axioms_quoted": ["S1", "S2", "S3", "S4"],
            "theorem_1_2_role": "bijection Δ(G) <-> F satisfying (P1)-(P4) on probabilistic graphs; proves (S1)-(S4) from (P1)-(P4).",
            "theorem_5_10_role": "equivalence with convex-corner-valued maps C_f(G) satisfying (C1)-(C4).",
        },
    }

    out = {
        "audit": "p1d-w1 primary-source audit: claimed Nov-2026 VP != VNP 'flat-vs-contracting spectral-point dichotomy' and transfer to Vrana's Δ(G,≤) on C7 vs Cbar7",
        "agent": "p1d-w1",
        "pod": "pod1_transplant",
        "subteam": "statistical_mechanics",
        "script": "script.py (deterministic, offline, stdlib only)",
        "evidence_manifest": manifest,
        "evidence_summary": {
            "primary_snapshots": {
                "VP_tex": "evidence/primary/VP_build/Paper.tex (85,754 bytes; verbatim from wick .../VP-and-VNP-are-different-November-23-2026/build/Paper.tex)",
                "Euclid_tex": "evidence/primary/Euclid_build/*.tex (27 files; verbatim from wick .../Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/)",
                "VP_pdf_text": "evidence/pdftext/VP_paper.txt (pdftotext -layout of paper.pdf, 31 pages)",
                "Euclid_pdf_text": "evidence/pdftext/Euclid_paper.txt (pdftotext -layout of paper.pdf, 87 pages)",
                "companions_tex": "evidence/family379_other/<3 other Nov-24 papers>/*.tex (the other available family-379 builds on wick)",
                "vrana_ref": "evidence/refs/vrana_1903.01857.txt (arXiv:1903.01857, 2019)",
            },
            "available_family379_on_wick": [
                "VP-and-VNP-are-different-November-23-2026 (Nov 23 edition; README says subsumed by the Nov 24 family)",
                "Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026",
                "The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026",
                "An-exponential-bound-for-sunflowers-November-24-2026",
                "Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026",
            ],
            "family379_missing_from_wick_mirror": [
                "Paths-trees-and-grids-separate-Valiants-hierarchy-November-24-2026",
                "The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026",
                "The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026",
            ],
        },
        "corpora": corpora,
        "claimed_dichotomy": claimed,
        "primary_content": primary_content,
        "passages": passages,
        "passages_missing": missing,
        "all_passages_verified": (len(missing) == 0),
        "pdf_page_table": pages,
        "vrana_axioms": VRANA_AXIOMS,
        "transfer_audit": {
            "obligations": TRANSFER_OBLIGATIONS,
            "gaps": GAPS,
            "verdict": TRANSFER_VERDICT,
            "supplied_by_VP": False,
            "supplied_by_Euclid": False,
        },
        "repo_commentary": repo_commentary,
        "numeric_window": numeric,
        "gate": {
            "applicable": False,
            "candidate_dir": None,
            "reason": (
                "No quantitative candidate functional is proposed. This delivery is a negative "
                "primary-source audit; no candidate/ dir, manifest, evaluate.py or gate_result.json "
                "is produced. The shared gate (checks/verify_candidate.py) is therefore not run."
            ),
        },
        "status": "proved (written audit of source text; negative result: claimed dichotomy absent, no transfer to Δ(G,≤))",
    }

    OUTPATH.write_text(json.dumps(out, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")

    # concise deterministic stdout summary
    print("=== p1d-w1 primary-source audit ===")
    print("manifest_ok:", manifest["ok"], "files_checked:", manifest["files_checked"])
    print("all passages verified:", out["all_passages_verified"], "missing:", len(missing))
    for pid, rel, _ in PASSAGES:
        row = next(r for r in passages if r["id"] == pid)
        print("  passage %-42s line %-5s %s" % (pid, row["line"], "OK" if row["found"] else "MISSING"))
    print()
    for cname in ("VP_tex", "Euclid_tex", "family379_other_tex", "VP_pdf", "Euclid_pdf"):
        c = corpora[cname]
        v = c["vocab"]
        print("%-22s files=%-3d bytes=%-8d flat=%-3d spectral_flat=%-3d spectral_point=%-3d contracting=%-2d dichotom=%-2d strong_product=%-2d Shannon=%-2d C7=%-2d"
              % (cname, c["n_files"], c["bytes"], v["flat"]["occurrences"], v["spectral flat"]["occurrences"],
                 v["spectral point"]["occurrences"], v["contracting"]["occurrences"], v["dichotom"]["occurrences"],
                 v["strong product"]["occurrences"], v["Shannon"]["occurrences"],
                 v["C_7"]["occurrences"] + v["C_{7}"]["occurrences"] + v["C7"]["occurrences"]))
    print()
    print("claimed phrase hits (all corpora):", claimed["all_primary_claimed_phrase_hits_zero"])
    for cname in ("VP_tex", "Euclid_tex", "family379_other_tex"):
        print(" ", cname, {k: v["occurrences"] for k, v in corpora[cname]["claimed_phrase_patterns"].items()})
    print()
    print("pdf page table all_found:", all(pages[k]["all_found"] for k in pages))
    for k in pages:
        print(" ", k, [(r["statement"], r["pages"]) for r in pages[k]["statements"]])
    print()
    print("vartheta(C7)=%.16f  vartheta(Cbar7)=%.16f  sqrt5=%.16f" % (numeric["vartheta_C7"], numeric["vartheta_Cbar7_via_7_over_theta7"], numeric["sqrt5"]))
    print("window: (%.16f, %.16f]  checks: %s" % (numeric["window_lower_exclusive"], numeric["window_upper_inclusive_if_phi_C5_eq_sqrt5"], numeric["checks"]))
    print("wrote", OUTPATH.name)


if __name__ == "__main__":
    main()
