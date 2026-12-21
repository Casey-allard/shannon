#!/usr/bin/env python3
"""T4-ENTROPY-FOURIER evaluator (Species 1, numerical-only candidate).

Genuine all-d quantity derived from the entropy + global Fourier/clique
theorem attempt:

    m_d(I) = (1/d) [ log(7^d) - H(X) - d log 2 ]
           = log(7/2) - (1/d) log |I|          (nats per coordinate),

where X is uniform on the finite independent set I subset Z_7^d (so
H(X) = log |I|).  Equivalently m_d = delta_d - log 2, where delta_d is the
volume/Shannon entropy deficit per coordinate.

Proved all-d (elementary, Lemma L1 of theorem_attempt.md): for every
independent set I in C7^{boxtimes d}, |I| <= (7/2)^d, hence m_d(I) >= 0.
Proof: the 2^d-cliques a+{0,1}^d are hit at most once by I, so
y = 1_{0,1}^d * x is 0/1 and 2^d |I| = sum_a y(a) <= 7^d; equivalently the
clique Parseval identity (1/7^d) sum_chi |xhat|^2 W(chi) = 2^d |I| with
W >= 0 has principal term (4/7)^d |I|^2 <= 2^d |I|.

Target (OPEN, not proved): a uniform lower bound m_d(I) > log(7/(2 vartheta))
= 0.0535010809... for all d,I would give |I| <= rho^d with
rho = (7/2) e^{-m} < vartheta(C7) = 3.3176672073940954 and hence Theta(C7) <
vartheta(C7).  This evaluator only reports finite-level NUMERICAL values of
the all-d quantity m_d on the corrected benchmark (d4=108, d5=367, d6=1118,
d7=3670/3686); no all-d upper bound below vartheta is proved.

Prints one species1 JSON object on stdout and nothing else.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

CANDIDATE_ID = "T4-ENTROPY-FOURIER"
SPECIES = "species1"
METRIC_NAME = "entropy_clique_slack_per_coordinate"
DIRECTION = "higher_is_better"
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
LOG7 = math.log(7.0)
LOG2 = math.log(2.0)
TARGET_DEFICIT = LOG7 - math.log(THETA)
TARGET_CLIQUE_SLACK = TARGET_DEFICIT - LOG2

TXT_D4 = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"
TXT_D5 = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt"
TXT_D7_3686 = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt"
JSON_D7_3670 = "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
REL_D6_1118 = "runs/round1/pod4_witness/data/d6_stage25_1118.txt"


def _find_up(rel_probe: str) -> Path:
    here = Path(__file__).resolve()
    probe = Path(rel_probe)
    for base in [here.parent, *here.parents]:
        if (base / probe).is_file():
            return base
    raise SystemExit(f"cannot locate root containing {rel_probe}")


def _count_txt_lines(path: Path, d: int) -> int:
    n = 0
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            toks = s.split()
            if len(toks) != d:
                raise SystemExit(f"bad coordinate line in {path}")
            n += 1
    return n


def _size_of(rel: str, kind: str, d: int, root: Path, campaign: Path) -> int:
    if kind == "json3670":
        with open(root / rel, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise SystemExit("3670 JSON seed header mismatch")
        return int(obj["size"])
    if kind == "d6_1118":
        return _count_txt_lines(campaign / rel, d)
    return _count_txt_lines(root / rel, d)


def main() -> int:
    root = _find_up(TXT_D4)
    campaign = _find_up(REL_D6_1118)
    specs = [
        {"name": "M108_d4", "d": 4, "kind": "txt", "rel": TXT_D4},
        {"name": "M367_d5", "d": 5, "kind": "txt", "rel": TXT_D5},
        {"name": "M1118_d6", "d": 6, "kind": "d6_1118", "rel": REL_D6_1118},
        {"name": "M3670_d7", "d": 7, "kind": "json3670", "rel": JSON_D7_3670},
        {"name": "M3686_d7", "d": 7, "kind": "txt", "rel": TXT_D7_3686},
    ]
    per_code = []
    by_d: dict[int, list[float]] = {}
    for sp in specs:
        d = int(sp["d"])
        m_size = _size_of(sp["rel"], sp["kind"], d, root, campaign)
        delta = LOG7 - math.log(m_size) / d
        slack = delta - LOG2
        per_code.append({
            "name": sp["name"],
            "d": d,
            "M": m_size,
            "rate_M_root": m_size ** (1.0 / d),
            "entropy_deficit_per_coordinate_delta_nats": delta,
            "entropy_clique_slack_per_coordinate_m_nats": slack,
            "target_gap_log_theta_over_rate_nats": math.log(THETA) - math.log(m_size) / d,
        })
        by_d.setdefault(d, []).append(slack)
    values = {f"d{d}": min(v) for d, v in sorted(by_d.items())}
    baselines = {f"d{d}": (3.0 / 7.0) ** d for d in (4, 5, 6, 7)}
    out = {
        "species": SPECIES,
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": DIRECTION,
        "units": "nats_per_coordinate",
        "values": values,
        "baselines_(3/7)^d": baselines,
        "beats_local_decay": {f"d{d}": bool(values[f"d{d}"] > baselines[f"d{d}"]) for d in (4, 5, 6, 7)},
        "definition": "m_d(I) = log(7/2) - (1/d) log |I| = (1/d)(log(7^d) - H(X) - d log 2), X uniform on I; margin M_d = min over corrected-benchmark staged records at d.",
        "all_d_proved_lower_bound": "m_d(I) >= 0 for every independent set I in C7^{boxtimes d} (2^d-clique bound |I| <= (7/2)^d; equivalently clique Parseval identity with W>=0).",
        "open_target": "uniform m_d(I) > log(7/(2 vartheta)) = %.12f for all d,I would imply Theta(C7) < vartheta(C7); NOT proved." % TARGET_CLIQUE_SLACK,
        "target_deficit_log7_over_vartheta_nats": TARGET_DEFICIT,
        "target_clique_slack_log7_over_2vartheta_nats": TARGET_CLIQUE_SLACK,
        "per_code": per_code,
        "proof_status": "numerical only: the all-d target inequality is NOT proved; only the elementary lower bound m_d >= 0 is proved. Finite-level values on the corrected benchmark (d6 M=1118) are not a Theta(C7) bound.",
        "relation_to_round1": "m_d = round-1 P3-SIZE-ENTROPY volume_entropy_deficit_per_coord delta_d minus log 2; same scalar information on records, now evaluated on corrected d6 M=1118 benchmark and paired with the all-d clique lower bound proof. Not a new obstruction bound.",
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
