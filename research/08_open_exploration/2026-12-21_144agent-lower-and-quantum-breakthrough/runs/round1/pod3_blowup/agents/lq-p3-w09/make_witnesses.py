#!/usr/bin/env python3
"""Emit the explicit d=5 base witness and compact generators / manifest.
Run after decode_base_and_seed.py and exact_ledger.py."""
import hashlib
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as fh:
        return json.load(fh)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


def write_json(name, obj):
    path = os.path.join(HERE, name)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1)
    return path


def main():
    base = load("base_data.json")
    rules = load("paper_rules.json")
    ledger = load("ledger_output.json")
    cert = load("certificate_recheck.json")
    Mstar = ledger["profile_checks"]["M_star"]["computed"]

    # 1) Explicit d=5 witness: canonical 8-private-pair PS 367 set (used by the paper).
    d5 = {
        "witness_id": "lq-p3-w09-d5-M367-canonical-PS",
        "kind": "discrete_z7",
        "d": 5,
        "claimed_M": 367,
        "points": base["canonical_PS_I5"],
        "source": {
            "pod": "pod3_blowup",
            "agent": "lq-p3-w09",
            "method": "decoded from read-only public repo trie ShannonC7/SmallPowers.lean polakSchrijver367Trie; private pairs and all gadget axioms recomputed in decode_base_and_seed.py",
        },
        "notes": "Canonical 8-private-pair Polak-Schrijver 367 code. This is the base code of Tandon arXiv:2608.30273; it is NOT the campaign seed seeds/d5_M367.txt (overlap only 10/367). Valid independent set but root 3.257866 < baseline 3.2588407547.",
    }
    p_d5 = write_json("witness_d5_M367_canonicalPS.json", d5)

    # 2) Compact generator for G10 main code I10 (134,753 words in Z7^10).
    gen10 = {
        "representation": "compact_generator",
        "witness_id": "lq-p3-w09-d10-M134753-I10-compact",
        "kind": "discrete_z7",
        "d": 10,
        "claimed_M": 134753,
        "beats_baseline": False,
        "source": {"pod": "pod3_blowup", "agent": "lq-p3-w09",
                   "method": "Gao product Gao(G5,G5) of the decoded canonical PS base gadget"},
        "base_data_file": "base_data.json",
        "base_data_sha256": sha256(os.path.join(HERE, "base_data.json")),
        "expansion": {
            "rule": "S_2a / Gao binary product",
            "components": [
                ["B5", "B5", "359*359"],
                ["R5", "X05", "8*322"],
                ["PH5", "XH5", "8*26"],
                ["PV5", "XV5", "8*19"],
                ["X05", "R5", "322*8"],
                ["XH5", "PV5", "26*8"],
                ["XV5", "PH5", "19*8"],
            ],
            "encoding": "concatenate (a,b) with a,b in sorted 5D base sets; M=sum of product sizes=134753",
        },
        "verifier": "decode_base_and_seed.py + verify_certificates_from_base.py (block-lemma exact separation)",
        "root": "134753^(1/10) = 3.258020... < 3.2588407547461085 (does not beat baseline)",
    }
    p_g10 = write_json("generator_d10_M134753_I10.json", gen10)

    # 3) Compact generator for G15^het main code (49,495,055 words in Z7^15).
    gen15 = {
        "representation": "compact_generator",
        "witness_id": "lq-p3-w09-d15-M49495055-I15het-compact",
        "kind": "discrete_z7",
        "d": 15,
        "claimed_M": 49495055,
        "beats_baseline": False,
        "source": {"pod": "pod3_blowup", "agent": "lq-p3-w09",
                   "method": "HetGao(G10,G5)[(X10,J+,J+);X5] main code (= ordinary Gao(G10,G5) code)"},
        "base_data_file": "base_data.json",
        "base_data_sha256": sha256(os.path.join(HERE, "base_data.json")),
        "expansion": {
            "rule": "Gao binary product of 10D G10 with 5D G5",
            "components": [
                ["B10", "B5", "129601*359"], ["R10", "X05", "5152*322"],
                ["P10H", "XH5", "5152*26"], ["P10V", "XV5", "5152*19"],
                ["X10_0", "R5", "105709*8"], ["X10_H", "PV5", "14490*8"],
                ["X10_V", "PH5", "14490*8"],
            ],
            "encoding": "concatenate (u10,v5) in sorted blocks; verified size 49495055",
        },
        "verifier": "verify_certificates_from_base.py builds the identical 10D blocks and checks separations/cardinalities",
        "root": "49495055^(1/15) = 3.25775... < baseline",
    }
    p_g15 = write_json("generator_d15_M49495055_I15het.json", gen15)

    # 4) Compact generator for the full d=500 construction.
    gen500 = {
        "representation": "compact_generator",
        "witness_id": "lq-p3-w09-d500-Mstar-compact",
        "kind": "discrete_z7",
        "d": 500,
        "claimed_M": Mstar,
        "beats_baseline": False,
        "source": {"pod": "pod3_blowup", "agent": "lq-p3-w09",
                   "method": "Tandon arXiv:2608.30273 Theorem 2 heterogeneous BPZ construction, independently re-verified"},
        "components": {
            "base_gadget": "G5 profile (367,8,367,322,26,19), coordinates in base_data.json",
            "Jplus": "J+ = (T x T)(I10) with the 8 exchanges of Appendix B.1; C1=q10=27488",
            "certs": cert["certificates"],
            "n6": ledger["profile_checks"]["n6"]["computed"],
            "n11": ledger["profile_checks"]["n11"]["computed"],
            "n8": ledger["profile_checks"]["n8"]["computed"],
            "n25": ledger["profile_checks"]["n25"]["computed"],
            "terminal_code": "K_4a applied to four copies of n25",
            "M_star": Mstar,
        },
        "construction_files": ["paper_rules.json", "exact_ledger.py", "ledger_output.json",
                               "verify_certificates_from_base.py", "certificate_recheck.json"],
        "verification": "all 10 BPZ rules admissible, all 3 terminal codes valid, all 22 printed profile checks match, all C1-C4/q10/q15 recomputed exactly from raw base sets",
        "root": ledger["root"]["decimal_root_100"],
        "baseline_relation": ledger["baseline_comparison"]["exact_statement"],
    }
    p_g500 = write_json("generator_d500_Mstar.json", gen500)

    manifest = []
    for path, d, M, kind, rep, beats in [
        (p_d5, 5, 367, "discrete_z7", "materialized", False),
        (p_g10, 10, 134753, "discrete_z7", "compact_generator", False),
        (p_g15, 15, 49495055, "discrete_z7", "compact_generator", False),
        (p_g500, 500, int(Mstar), "discrete_z7", "compact_generator", False),
    ]:
        manifest.append({"path": os.path.relpath(path, HERE), "sha256": sha256(path),
                         "d": d, "M": M, "kind": kind,
                         "beats_baseline": beats, "representation": rep})
    write_json("witness_manifest.json", manifest)
    print("wrote witnesses/generators and witness_manifest.json")
    for m in manifest:
        print(m["path"], m["sha256"][:16], "d=", m["d"], "M=", m["M"], m["representation"])


if __name__ == "__main__":
    main()
