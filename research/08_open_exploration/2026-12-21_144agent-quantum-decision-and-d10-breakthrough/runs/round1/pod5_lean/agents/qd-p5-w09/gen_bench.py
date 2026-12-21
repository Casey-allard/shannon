#!/usr/bin/env python3
"""Quick kernel-speed benchmark generator (not a deliverable)."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[8]
G = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json"
g = json.loads(G.read_text())
I = [tuple(x) for x in g["I"]]
here = Path(__file__).resolve().parent


def lit5(p):
    return "mk5 " + " ".join(str(v) for v in p)


head = """import Init
set_option maxRecDepth 1000000
namespace W09

abbrev P5 := Fin 5 → Fin 7

def mk5 (a b c d e : Fin 7) : P5 := fun i =>
  match i.val with
  | 0 => a | 1 => b | 2 => c | 3 => d | _ => e

def cycB (a b : Nat) : Bool :=
  let d := if a ≤ b then b - a else a - b
  d ≤ 1 || 6 ≤ d

def confB (x y : P5) : Bool :=
  cycB (x 0).val (y 0).val && cycB (x 1).val (y 1).val && cycB (x 2).val (y 2).val &&
  cycB (x 3).val (y 3).val && cycB (x 4).val (y 4).val

def allNoConf (x : P5) : List P5 → Bool
  | [] => true
  | y :: ys => (!confB x y) && allNoConf x ys

def indepB : List P5 → Bool
  | [] => true
  | x :: xs => allNoConf x xs && indepB xs

"""
body = "def I : List P5 := [\n" + ",\n".join("  " + lit5(p) for p in I) + "\n]\n\n"
tail = "theorem I_indep : indepB I = true := by decide\nend W09\n"
(here / "bench1.lean").write_text(head + body + tail)
print("wrote bench1.lean")
