#!/usr/bin/env python3
"""Deterministic emitter for the final Phase-9 submission.json (template preserved)."""
import os,shutil,json
HERE=os.path.dirname(os.path.abspath(__file__)); ROOTDIR=os.path.join(HERE,"..")
shutil.copyfile(os.path.join(ROOTDIR,"submission_template.json"),os.path.join(ROOTDIR,"submission.json"))
d=json.load(open(os.path.join(ROOTDIR,"submission.json")))
print("wrote",len(d["candidates"]),"candidates",len(d["errata_and_scope_notes"]),"errata")
