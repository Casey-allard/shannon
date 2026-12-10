"""Reconstruct each exact side inventory at the start of cycle five."""

import hashlib
import json
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
STAGE = HERE.parents[1]
PREVIOUS = HERE.parent / "cycle4_physical"
ADD_FILE = STAGE / "synth/cycle4_review/physical_rows.json"
EDIT_FILE = PREVIOUS / "physical_changes.json"
sys.path.insert(0, str(PREVIOUS))
from search_replacement import Baseline
from terminal import Terminal


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class Start(Baseline):
    def __init__(self, ahmed, sparks):
        super().__init__(ahmed, sparks)
        self.cycle4 = json.loads(EDIT_FILE.read_text())
        self.extended = json.loads(ADD_FILE.read_text())
        assert sha(EDIT_FILE) == "e73e1a0fdb0d4ee55ad867ff57a231a27458c5b85ec51550dc85583671d9c361"
        assert sha(ADD_FILE) == self.cycle4["appendSHA256"]
        for name, entry in self.cycle4["books"].items():
            self.side[name] = tuple(entry["side"])

    def rows(self, name):
        keys, words = super().rows(name)
        mapping = {key: i for i, key in enumerate(keys)}
        if len(words) > len(keys):
            assert len(words) == len(keys) + 1
            keys.append((2, 0))
        for src, row, slot, drop, add in self.cycle4["books"][name]["originalRowEdits"]:
            i = mapping[src, row]
            w = words[i]
            old = set(self.phys[w[slot]])
            assert drop in old and add not in old
            replacement = self.factor((old - {drop}) | {add})
            words[i] = w[:slot] + (replacement,) + w[slot + 1:]
        for i, row in enumerate(self.extended["rows"].get(name, ())):
            keys.append((3, i))
            words.append(tuple(self.factor(self.extended["factors"][f]) for f in row))
        assert len(keys) == len(words)
        return keys, words
