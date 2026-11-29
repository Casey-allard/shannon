#!/usr/bin/env python3
"""Deterministic generator for `ShannonC7/Pow6Lower.lean` (`α(C_7^{⊠6}) ≥ 1,109`)."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

DEFAULT_WITNESS = Path(
    "/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json"
)
DEFAULT_OUT = Path(__file__).resolve().parents[2] / "ShannonC7" / "Pow6Lower.lean"


def build_trie_expr(words: list[tuple[int, ...]], depth: int) -> str:
    if not words:
        return ".empty"
    if depth == 0:
        return ".leaf"
    buckets: list[list[tuple[int, ...]]] = [[] for _ in range(7)]
    for w in words:
        buckets[w[0]].append(w[1:])
    children = " ".join(build_trie_expr(b, depth - 1) for b in buckets)
    return f"(.node {children})"


def verify_independent_6d(words: list[tuple[int, ...]]) -> None:
    if len(set(words)) != len(words):
        raise ValueError("Duplicate words found in witness")
    for w in words:
        if len(w) != 6 or any(c < 0 or c >= 7 for c in w):
            raise ValueError(f"Invalid 6-tuple in witness: {w}")
    n = len(words)
    for i in range(n):
        wi = words[i]
        for j in range(i + 1, n):
            wj = words[j]
            if all((wi[k] - wj[k]) % 7 in (0, 1, 6) for k in range(6)):
                raise ValueError(f"Conflict between {wi} and {wj}")


def generate_pow6_lean(witness_path: Path, out_path: Path) -> None:
    data = json.loads(witness_path.read_text(encoding="utf-8"))
    words = sorted({tuple(int(c) for c in w) for w in data["words"]})
    if int(data.get("d", 6)) != 6 or len(words) != 1109:
        raise ValueError(f"Expected d=6, size=1109 witness; got d={data.get('d')}, len={len(words)}")
    verify_independent_6d(words)

    slices: list[list[tuple[int, ...]]] = [[] for _ in range(7)]
    for w in words:
        slices[w[0]].append(w[1:])

    lines: list[str] = [
        "import ShannonC7.CycleC7",
        "import ShannonC7.TrieVerifier",
        "",
        "/-!",
        "# Sixth-Power Lower Bound (`α(C₇^⊠6) ≥ 1,109`)",
        "",
        "Pure-kernel Lean 4 certification of the `1,109`-word independent set `best_d6_1109`",
        "in `strongPowPi (SimpleGraph.cycleGraph 7) 6` (`367 × 3 = 1,101`, `+8` words),",
        "represented as a `Trie7 6` partitioned into 7 `Trie7 5` coordinate-0 slices.",
        "-/",
        "",
        "namespace ShannonC7",
        "",
    ]

    for i in range(7):
        expr = build_trie_expr(slices[i], 5)
        lines.append(f"private def d6_1109_Slice{i} : Trie7 5 := {expr}")
        lines.append("")

    slice_args = " ".join(f"d6_1109_Slice{i}" for i in range(7))
    lines.extend(
        [
            f"def d6_1109_Trie : Trie7 6 := .node {slice_args}",
            "",
        ]
    )

    for i in range(7):
        lines.append(
            f"private theorem d6_1109_slice{i}_indep : d6_1109_Slice{i}.isIndep = true := rfl"
        )
    lines.append("")
    for i in range(7):
        j = (i + 1) % 7
        lines.append(
            f"private theorem d6_1109_disj_{i}{j} : d6_1109_Slice{i}.disjoint d6_1109_Slice{j} = true := rfl"
        )
    lines.extend(
        [
            "",
            "theorem d6_1109_Trie_isIndep : d6_1109_Trie.isIndep = true :=",
            "  Trie7.isIndep_node",
            "    d6_1109_slice0_indep d6_1109_slice1_indep d6_1109_slice2_indep d6_1109_slice3_indep",
            "    d6_1109_slice4_indep d6_1109_slice5_indep d6_1109_slice6_indep",
            "    d6_1109_disj_01 d6_1109_disj_12 d6_1109_disj_23 d6_1109_disj_34",
            "    d6_1109_disj_45 d6_1109_disj_56 d6_1109_disj_60",
            "",
            "theorem d6_1109_Trie_card : d6_1109_Trie.card = 1109 := rfl",
            "",
            "/-- Pure-kernel certification of `α(C₇^⊠6) ≥ 1,109` (surpassing `3 × 367 = 1,101`). -/",
            "theorem alpha_c7_pow6_ge_1109 :",
            "    1109 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 6).indepNum := by",
            "  rw [← d6_1109_Trie_card]",
            "  exact Trie7.card_le_cycleGraph7_indepNum d6_1109_Trie_isIndep",
            "",
            "end ShannonC7",
            "",
        ]
    )

    out_path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate ShannonC7/Pow6Lower.lean")
    parser.add_argument("--witness", type=Path, default=DEFAULT_WITNESS)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    generate_pow6_lean(args.witness, args.out)
    print(f"Generated {args.out} ({args.out.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
