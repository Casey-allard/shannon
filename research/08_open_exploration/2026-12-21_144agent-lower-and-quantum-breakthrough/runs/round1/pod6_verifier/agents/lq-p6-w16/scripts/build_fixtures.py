#!/usr/bin/env python3
"""Build the w16 fixture manifests/captures under the agent directory.

Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/build_fixtures.py

All files written stay under this agent's directory (fixtures/generated/...).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import pod5_evidence as pe  # noqa: E402


def main() -> int:
    root = HERE.parent.resolve()
    lean_bin = pe.DEFAULT_LEAN.resolve()
    gen = root / "fixtures" / "generated"
    gen.mkdir(parents=True, exist_ok=True)

    cases = {
        "good": {
            "source": (
                "import Init\n\n"
                "namespace W16Good\n"
                "theorem no_axioms : True := trivial\n"
                "theorem uses_em (p : Prop) : p ∨ ¬p := Classical.em p\n"
                "theorem uses_quotsound {α : Type} (r : α → α → Prop) (a b : α) (h : r a b) :\n"
                "    Quot.mk r a = Quot.mk r b := Quot.sound h\n"
                "end W16Good\n"
            ),
            "declarations": [
                "W16Good.no_axioms",
                "W16Good.uses_em",
                "W16Good.uses_quotsound",
            ],
            "expect_pass": True,
            "expect_error_substrings": [],
        },
        "bad_sorry": {
            "source": "import Init\ntheorem bad : False := by sorry\n",
            "declarations": ["bad"],
            "expect_pass": False,
            "expect_error_substrings": [
                "forbidden_axioms",
                "sorryAx",
                "sorry_warning",
                "forbidden_token",
            ],
        },
        "bad_axiom": {
            "source": "import Init\naxiom cheat : False\ntheorem bad : False := cheat\n",
            "declarations": ["bad"],
            "expect_pass": False,
            "expect_error_substrings": ["forbidden_axioms", "cheat", "forbidden_token"],
        },
        "bad_native_decide": {
            "source": "import Init\ntheorem bad : 2 + 2 = 4 := by native_decide\n",
            "declarations": ["bad"],
            "expect_pass": False,
            "expect_error_substrings": ["forbidden_axioms", "native_decide", "forbidden_token"],
        },
        "bad_import": {
            "source": "import Lean\ntheorem t : True := trivial\n",
            "declarations": ["t"],
            "expect_pass": False,
            "expect_error_substrings": ["imports", "Init"],
        },
        "bad_init_name": {
            "source": "import Init\ntheorem my_trivial : True := trivial\n",
            "declarations": ["Nat.add"],
            "expect_pass": False,
            "expect_error_substrings": ["not_introduced_by_source"],
        },
        "bad_hidden_axiom": {
            "source": "import Init\naxiom hidden : False\ntheorem good : True := trivial\n",
            "declarations": ["good"],
            "expect_pass": False,
            "expect_error_substrings": ["forbidden_token", "axiom"],
        },
        "bad_capture": {
            "source": "import Init\ntheorem good : True := trivial\n",
            "declarations": ["good"],
            "expect_pass": False,
            "expect_error_substrings": ["stdout_capture"],
            "tamper_stdout": True,
        },
        "good_duplicate_print": {
            "source": "import Init\ntheorem good : True := trivial\n#print axioms good\n",
            "declarations": ["good"],
            "expect_pass": True,
            "expect_error_substrings": [],
        },
        "good_open_namespace": {
            "source": "import Init\nnamespace OpenNs\ntheorem z : True := trivial\n",
            "declarations": ["OpenNs.z"],
            "expect_pass": True,
            "expect_error_substrings": [],
        },
    }

    expected: dict[str, dict[str, object]] = {}
    for name, spec in cases.items():
        rel = f"fixtures/generated/{name}/{name}.lean"
        src_path = root / rel
        src_path.parent.mkdir(parents=True, exist_ok=True)
        src_path.write_text(spec["source"], encoding="utf-8")
        manifest, captures = pe.build_manifest_data(
            root=root,
            source_rel=rel,
            declarations=list(spec["declarations"]),
            agent="lq-p6-w16-fixture",
            module_name=name,
            capture_dir_rel=f"fixtures/generated/{name}",
            lean_bin=lean_bin,
            notes=f"w16 fixture: {name}",
        )
        for crel, content in captures.items():
            cp = root / crel
            cp.parent.mkdir(parents=True, exist_ok=True)
            cp.write_bytes(content)
        if spec.get("tamper_stdout"):
            sp = root / manifest["modules"][0]["stdout"]["path"]
            sp.write_bytes(sp.read_bytes() + b"\n")
        mpath = root / f"fixtures/generated/{name}/manifest.json"
        mpath.write_text(
            json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        expected[name] = {
            "expect_pass": spec["expect_pass"],
            "expect_error_substrings": spec["expect_error_substrings"],
            "manifest": f"fixtures/generated/{name}/manifest.json",
        }

    (gen / "EXPECTED.json").write_text(
        json.dumps(expected, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps({"built": list(cases), "root": str(root)}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
