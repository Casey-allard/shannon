# Source status for the Mergen odd-cycle preprint

Date checked: 2026-12-20 (America/New_York).

## Working public page

- URL: https://www.gokhanmergen.com/agentic-information-theory/papers/entanglement-assisted-zero-error-odd-cycles.html
- Title: *Entanglement-Assisted Zero-Error Capacity of Odd-Cycle Strong Products and State-Weighted Orthogonal Packings*
- Author: Gökhan Mergen.
- Page status: **Verified Note Preprint**, Dec 17, 2026; 3 review rounds; updated Dec 19, 2026.
- Page says the work was AI-agent performed under human direction, main results validated by machine-checked Lean 4 proofs or certified numerical computation and independent AI referees, no separate human review; full manuscripts are pending institutional review.
- The supplied URL ending in `-review.html` is **404 Not Found** (checked 2026-12-20). The non-review URL above is the only related sitemap entry.

## Public manuscript availability

- Linked PDF: `.../entanglement-assisted-zero-error-odd-cycles.pdf` (downloaded; 5 PDF pages).
- Its last page says: “End of preview. This preview shows the first 4 of 25 pages of the manuscript. The full manuscript is pending institutional review.”
- A GitHub API search of the public website repository `gokhanmergen/gokhanmergen.github.io` found only the HTML page and a PDF first added in commit `730aad273225e9278f7422efe0c2d0be762786ee` with message “Agentic Information Theory: add 4-page preview PDFs and Preview buttons”. No earlier/full PDF, `.tex`, `.lean`, `.zip`, or code link is present. The author's public GitHub account exposes only the website repo and two unrelated repos.
- Sitemap (`https://www.gokhanmergen.com/agentic-information-theory/sitemap.xml`) contains no review page or proof artifact for this paper.
- Web archive CDX returned no captures for the review URL or PDF (2026-12-20).
- arXiv API searches by title, author, and phrase found no arXiv record.

## What the accessible preview states

It claims, under arbitrary finite-dimensional shared states and general POVMs:

- a trace-norm alternation criterion for odd-cycle strong products;
- `alpha*(C_n^{boxtimes 2}) <= (n^2 - 9)/4` for all odd `n >= 7`, with exact evaluations
  `alpha*(C_7^{boxtimes 2}) = 10` and `alpha*(C_9^{boxtimes 2}) = 18`;
- an “unbounded polynomial deficit below the Lovász theta function”:
  `alpha*(C_n^{boxtimes k}) <= vartheta(C_n)^k - (6/25) n^{k-2}/2^k`
  for all integers `k >= 3` and odd `n >= 6k` (note: `n=7,k=3` does **not** satisfy `n >= 6k`; this theorem does not directly bound `C_7^3`);
- nine certified exclusions on higher powers and asymmetric products (Table II, not visible in preview);
- a fractional clique-cover product reduction `alpha*(G boxtimes H) <= chi_bar_f(G) alpha_*^frac(H)`;
- `beta*(C_{2k+1}) = 2 < vartheta(C_{2k+1})` and other `beta* < vartheta` separations;
- high-level method: a unitary Cauchy–Schwarz estimate, Powers–Størmer inequality for “generically indefinite clique remainders”, and a Hamming-distance decomposition of the Lovász Gram slack retaining within-clique cross terms.

The preview contains **no theorem proof, lemma statements, or definitions of the intermediate operators**, and only summary formulas in the introductory prose/contribution list. Therefore the exact meaning of “indefinite remainder,” the operator `R_B`, its dimension `d_B`, and the halved clique-defect step **cannot be verified from the public manuscript**. The proof reconstruction must be treated as a reconstruction, not as a check of the author's unavailable proof.

## Files

- `sources/paper_page.html` — SHA-256 `8e4f33429914c759f40b671f764ccadd3f48a95187e85de74878343f38884ebd`
- `sources/paper_preview.pdf` — SHA-256 `e2eb9e02ebf84805fa54539c089f46b8b35e159d0b5b57d8bd3d50fa6a7dee35`
- `sources/paper_preview.txt` — extracted text (pypdf; some glyph/font warnings, so verify quotes against the PDF when exact symbols matter).
