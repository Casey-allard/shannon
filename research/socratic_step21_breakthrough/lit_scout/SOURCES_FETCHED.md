# Sources actually fetched — lit-scout, 2026-12-16 (America/New_York)

Every entry below returned HTTP 200 to `web_fetch` or `curl` in this session. Search-result snippets are **not** cited as evidence; where a fact comes from a search snippet it was re-checked on a fetched page.

## 1. Living record (most important)

| URL | Fetched | Content |
|---|---|---|
| https://teorth.github.io/optimizationproblems/constants/9a.html | 15:14–15:16 ET, 16 Dec (2 fetches, full page 57,636 chars) | Tao et al. Optimization Constants, `9a` Shannon capacity of the 7-cycle. Upper bounds only 7/2 and ϑ; latest lower entries LT2026 … NW2026-9a; NW replay note 16 Dec 2026. |

## 2. arXiv abstract pages (`https://arxiv.org/abs/<id>`)

- 2612.15316 (Yinan Li) · 2610.20775 (Mghirbi–Douglas) · 2611.34664 (Vrana–Zuiddam) · 2609.26050 (Samorodnitsky) · 2608.20287 (Gay–Jeronimo–Liu)
- 2610.09900 (Misawa) · 2501.04854 (Coregliano et al.) · 2610.21263 (Salmon) · 2609.03736 (Salmon) · 2612.18146 (Tseng–Yu)
- 2612.24294 (Chen et al.) · 2507.09811 (Csonka) · 2510.16151 (Abiad–Dalfó–Fiol) · 2608.06573 (Sason) · 2509.24600 (Lavi–Sason)
- 2512.05357 (Luchnikov–Wittebol–Zuiddam) · 2604.01386 (Alman–Li–Pratt) · 2509.14489 (Alman–Li) · 2404.16763 (de Boer–Buys–Zuiddam)
- 2506.14654 (Buys–Polak–Zuiddam) · 2604.18065 (Chatzinikolaou et al.) · 2602.23520 (Simas) · 2603.07501 (Hu–Zhou–Bu) · 2611.38525 (Zhou)
- 2502.14165 (Okada) · 2402.10025 (Zhu) · 2407.02281 (Charpenay–Le Treust–Roumy) · 2609.31223 · 2607.25023 (Narang–Tang) · 2305.01459 (Charpenay et al.) · 2505.07778 (Sason)

## 3. arXiv HTML pages read (for context / grep; truncated at 100,000 chars by web_fetch)

https://arxiv.org/html/2610.20775 · 2611.34664 · 2501.04854 · 2608.20287 · 2612.18146 · 2610.21263 · 2609.03736 · 2612.24294

## 4. arXiv API queries

`https://export.arxiv.org/api/query?search_query=...` (all fetched; full queries in `SEARCH_LOG.md`): `all:"Shannon capacity"` (44 entries, 2024–2026), `all:"asymptotic spectrum" AND all:graphs` (13), `all:"fractional Haemers"` (8), `all:"Haemers bound"` (13), `all:"Delsarte" AND all:"linear programming"` (30), `all:"Lasserre" AND all:codes` (11), `all:"Shannon capacity" AND all:odd cycle` (15), `all:"weighted pentagon"` (0), `all:"projective rank"` (30), `all:"complementary graph entropy"` (2), plus `id_list=` batches for abstracts.

## 5. Zenodo (API records unless noted)

| URL | Content |
|---|---|
| https://zenodo.org/records/21867329 (API 21867329) | Frisina, asymptotic binary Delsarte LP < second MRRW (9 Aug 2026) |
| https://zenodo.org/api/records/21867679 | Frisina, certified 0.0864 ceiling (9 Aug 2026) |
| https://zenodo.org/api/records/23599648 | Chen–Zhu–Long, cutting-plane exact-size code bounds (23 Oct 2026) |
| https://zenodo.org/api/records/22972847 | Oktiabrev, PS code has exactly eight private pairs (26 Sep 2026) |
| https://zenodo.org/api/records/22727904 | Stavriianov, α(C₇^⊠6)≥1129 (12 Sep 2026) |
| https://zenodo.org/api/records/22727882 | Stavriianov, recursion-tree lower bound 3.25883436… (12 Sep 2026) |
| https://zenodo.org/api/records/24562494 | SMC, EA zero-error capacity counterexample to Li–Zuiddam Conj. 19 (26 Nov 2026) |

## 6. Other fetched pages

- https://hexagonmath.org/2612.00226 — Tomar, *Euclidean prices for tensors and graphs* v5 (2 Dec 2026); PDF `https://hexagonmath.org/pdf/2612.00226v5` downloaded.
- https://github.com/chang233333/entanglement-assisted-zero-error-capacity — repo landing page; README via `https://raw.githubusercontent.com/chang233333/entanglement-assisted-zero-error-capacity/main/README.md`.
- `spectral_synth/refs/wz_survey.txt` (wick) — Wigderson–Zuiddam survey text (downloaded by another seat; quoted, not fetched by me).
- `spectral_synth/refs/2610.20775.txt` (wick) — another seat's copy; I downloaded my own copies in `/tmp/lit_scout_wick/`.

## 7. PDFs downloaded on wick and text-extracted (`/tmp/lit_scout_wick/`)

`2610.20775 2612.24294 2501.04854 2608.20287 2612.18146 2610.21263 2609.03736 2611.34664 2612.15316 2507.09811 2510.16151 2602.23520 tomar` (PDF, `pdftotext -layout`, 49k–349k chars each). Grep for `C_7|C7|7-cycle|seven-cycle|odd cycle|Shannon` → 0 hits in all new coding papers; only 2510.16151 and 2507.09811 mention odd cycles/C7 (as context).

## 8. Read from the repo (not external fetch)

`00_BRIEF.md`; `00_REVIEW/{README,REVIEW_AND_INGESTION_PLAN,STATE_SYNTHESIS,ATTACK_PLAN}.md`; Stage 37 `external_literature/LIBRARY_INDEX.md`, `new_processes/01_YINAN_LI_OP_AND_SPECTRUM_INTERPOLATION.md`, `STAGE37_REPORT.md`; Step 19 `blackboard/literature_round1.md`, `blackboard/r3_literature_weighted_pentagon.md`; `docs/OPEN_PROBLEMS.md` §8; `memory/WORKING_STATE.md`; archive_search hits; `spectral_synth/refs/wz_survey.txt`.
