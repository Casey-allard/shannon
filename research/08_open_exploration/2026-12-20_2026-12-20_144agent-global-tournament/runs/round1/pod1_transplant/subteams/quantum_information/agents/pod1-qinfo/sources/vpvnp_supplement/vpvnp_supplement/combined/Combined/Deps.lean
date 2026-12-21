/-
Copyright (c) 2026 Stefan Szeider. All rights reserved.
Released under the Apache License, Version 2.0 (see LICENSE_OAI or LICENSE_ANTHROPIC, the same text).
SPDX-License-Identifier: Apache-2.0
Author: Stefan Szeider
This file was developed with Claude Code.
-/
import Combined.AllSizes
import Paper.Fields

/-!
The constant-level dependencies of the four all-sizes theorems on the ported Anthropic development.

For a root constant the command computes the transitive closure of the constants occurring in its type and value,
with the same rules as `#print axioms` (`Lean.CollectAxioms`): the type of every constant, the value of every
definition, theorem and opaque constant, and the constructors of every inductive type. It walks into Mathlib, core
and OpenAI's files as well (so that the axioms can be compared with `#print axioms`), but lists only the constants
of `Nc`, `Ov`, `Paper` and `NS1` by module.

The contracting case: the Paper modules whose header names a section of the contracting case (Appendices F to K of
the paper: "The contracting case: unitriangular groups", subsection "Lengths", "Exchange identities", "Networks are
sums of thin trees", "Cutting computations", proof of Proposition prop:pieces, "One scale is all scales", proof of
Lemma lem:circuit), and as a second criterion every Anthropic module in the import closure of those Paper modules
that is not in the import closure of the Paper modules of Appendices A to E.
Not part of the library roots. Run with `lake env lean Combined/Deps.lean`.
-/

open Lean Elab Command

namespace Combined.Deps

def anthropicRoots : List String := ["Nc", "Ov", "Paper", "NS1"]
def libs : List String := ["Nc", "Ov", "Paper", "NS1", "Explicit", "Bridge", "Combined", "OAI"]

/-- Paper modules of the contracting case (Appendices F to K), by their header lines. -/
def contractingPaper : List Name :=
  [`Paper.Groups, `Paper.Lengths, `Paper.Laws, `Paper.Tower, `Paper.Tree, `Paper.Heavy, `Paper.HeavyProg,
   `Paper.Pieces, `Paper.Cuts, `Paper.Runnet, `Paper.Universal, `Paper.UniversalSteps, `Paper.Circuit,
   `Paper.CircuitPhi, `Paper.LowDeg, `Paper.LowDegChains, `Paper.Next, `Paper.NoAcc, `Paper.Postpone,
   `Paper.Scales]

/-- Paper modules of Appendices A to E (both cases, and the flat case), by their header lines. -/
def flatSidePaper : List Name :=
  [`Paper.Tensors, `Paper.Gauges, `Paper.Extension, `Paper.Prices, `Paper.Transfer, `Paper.Identity,
   `Paper.States, `Paper.Crossing, `Paper.Curvature, `Paper.Means, `Paper.Fan, `Paper.Toolkit,
   `Paper.Alternative, `Paper.Flat, `Paper.Grids]

def moduleOf (env : Environment) (c : Name) : Option Name :=
  (env.getModuleIdxFor? c).map fun idx => env.header.moduleNames[idx.toNat]!

def libOf (m : Name) : String :=
  let r := m.getRoot.toString
  if libs.contains r then r else "Mathlib+core"

/-- The closure of `root` under the rules of `Lean.CollectAxioms`. -/
def closure (env : Environment) (root : Name) : Std.HashSet Name := Id.run do
  let mut seen : Std.HashSet Name := {}
  let mut todo : Array Name := #[root]
  while !todo.isEmpty do
    let c := todo.back!
    todo := todo.pop
    if seen.contains c then continue
    seen := seen.insert c
    let some ci := env.find? c | continue
    todo := todo ++ ci.type.getUsedConstants
    match ci with
    | .defnInfo d => todo := todo ++ d.value.getUsedConstants
    | .thmInfo d => todo := todo ++ d.value.getUsedConstants
    | .opaqueInfo d => todo := todo ++ d.value.getUsedConstants
    | .inductInfo d => todo := todo ++ d.ctors.toArray
    | _ => pure ()
  return seen

/-- The import closure of a list of modules. -/
def importClosure (env : Environment) (mods : List Name) : Std.HashSet Name := Id.run do
  let idxOf : Std.HashMap Name Nat := Id.run do
    let mut h : Std.HashMap Name Nat := {}
    for i in [0:env.header.moduleNames.size] do
      h := h.insert env.header.moduleNames[i]! i
    return h
  let mut seen : Std.HashSet Name := {}
  let mut todo : Array Name := mods.toArray
  while !todo.isEmpty do
    let m := todo.back!
    todo := todo.pop
    if seen.contains m then continue
    seen := seen.insert m
    let some i := idxOf[m]? | continue
    for imp in env.header.moduleData[i]!.imports do
      todo := todo.push imp.module
  return seen

def sortNames (a : Array Name) : Array Name := a.qsort (fun x y => x.toString < y.toString)

def isAnthropic (m : Name) : Bool := anthropicRoots.contains m.getRoot.toString

def summary (env : Environment) (label : String) (cl : Std.HashSet Name)
    (contrOnly : Std.HashSet Name) : IO (Array Name) := do
  let mut consts : Std.HashMap String Nat := {}
  let mut mods : Std.HashMap String (Std.HashSet Name) := {}
  let mut perMod : Std.HashMap Name Nat := {}
  let mut axioms : Array Name := #[]
  let mut nomod : Nat := 0
  for c in cl.toArray do
    if let some (.axiomInfo _) := env.find? c then axioms := axioms.push c
    match moduleOf env c with
    | none => nomod := nomod + 1
    | some m =>
      let l := libOf m
      consts := consts.insert l (consts.getD l 0 + 1)
      mods := mods.insert l ((mods.getD l {}).insert m)
      if isAnthropic m then perMod := perMod.insert m (perMod.getD m 0 + 1)
  IO.println s!"== {label}"
  IO.println s!"TOTAL_CONSTANTS\t{cl.size}"
  IO.println s!"CONSTANTS_WITHOUT_MODULE\t{nomod}"
  IO.println "LIB\tconstants\tmodules"
  for l in libs ++ ["Mathlib+core"] do
    IO.println s!"LIB\t{l}\t{consts.getD l 0}\t{(mods.getD l {}).size}"
  IO.println s!"AXIOMS_WALK\t{sortNames axioms}"
  let used := sortNames (perMod.toArray.map (·.1))
  IO.println s!"ANTHROPIC_MODULES_USED\t{used.size}"
  for m in used do
    let tag := if contractingPaper.contains m then "\tCONTRACTING_PAPER"
      else if contrOnly.contains m then "\tCONTRACTING_ONLY_CONE" else ""
    IO.println s!"USED\t{m}\t{perMod.getD m 0}{tag}"
  let nContr := (used.filter fun m => contractingPaper.contains m).size
  let nCone := (used.filter fun m => contrOnly.contains m).size
  IO.println s!"USED_CONTRACTING_PAPER_MODULES\t{nContr}"
  IO.println s!"USED_CONTRACTING_ONLY_CONE_MODULES\t{nCone}"
  return used

elab "#deps_report" : command => do
  let env ← getEnv
  let allAnth := sortNames (env.header.moduleNames.filter isAnthropic)
  let contrCone := importClosure env contractingPaper
  let flatCone := importClosure env flatSidePaper
  let contrOnly : Std.HashSet Name :=
    Std.HashSet.ofList (allAnth.toList.filter fun m => contrCone.contains m && !flatCone.contains m)
  IO.println s!"ANTHROPIC_MODULES_IN_ENV\t{allAnth.size}"
  IO.println s!"CONTRACTING_PAPER_MODULES\t{contractingPaper.length}\t{contractingPaper}"
  IO.println s!"FLATSIDE_PAPER_MODULES\t{flatSidePaper.length}\t{flatSidePaper}"
  let co := sortNames contrOnly.toArray
  IO.println s!"CONTRACTING_ONLY_CONE\t{co.size}"
  for m in co do IO.println s!"CONE\t{m}"
  let roots : List Name :=
    [`Combined.perm_all, `Combined.hc_all, `Combined.perm_approx_all, `Combined.hc_approx_all]
  let probes : List Name :=
    [`Paper.lem_circuit, `Paper.lem_circuit_perm, `Paper.lem_circuit_phi, `Paper.prop_universal,
     `Paper.thm_alt, `Paper.thm_contracting, `Paper.Contracting, `Paper.thm_poincare, `Paper.thm_allfields,
     `Paper.prop_flat_rate, `Paper.thm_flat_rate, `Paper.rate_of_projection, `Paper.Flat]
  for p in probes do
    IO.println s!"EXISTS\t{p}\t{if env.contains p then "yes" else "NO"}"
  let mut union : Std.HashSet Name := {}
  let mut usedUnion : Std.HashSet Name := {}
  let mut cls : Array (Name × Std.HashSet Name) := #[]
  for r in roots do
    let cl := closure env r
    cls := cls.push (r, cl)
    union := cl.fold (init := union) fun s c => s.insert c
    let used ← summary env r.toString cl contrOnly
    usedUnion := used.foldl (init := usedUnion) fun s m => s.insert m
  discard <| summary env "UNION of the four" union contrOnly
  let notUsed := allAnth.filter fun m => !usedUnion.contains m
  IO.println s!"ANTHROPIC_MODULES_NOT_USED_BY_UNION\t{notUsed.size}"
  for m in notUsed do IO.println s!"NOTUSED\t{m}"
  IO.println "PROBE\tname\tperm_all\thc_all\tperm_approx_all\thc_approx_all"
  for p in probes do
    let cols := cls.map fun (_, cl) => if cl.contains p then "yes" else "no"
    IO.println s!"PROBE\t{p}\t{"\t".intercalate cols.toList}"
  -- Paper constants used by the union, with modules.
  let paperUsed := sortNames (union.toArray.filter fun c =>
    match moduleOf env c with | some m => m.getRoot == `Paper | none => false)
  IO.println s!"PAPER_CONSTANTS_USED_BY_UNION\t{paperUsed.size}"
  for c in paperUsed do IO.println s!"PAPERCONST\t{c}\t{(moduleOf env c).getD .anonymous}"
  -- Contrast and positive control.
  let clA := closure env `Paper.thm_allfields
  discard <| summary env "CONTRAST Paper.thm_allfields" clA contrOnly
  IO.println "PROBE_CONTRAST\tname\tPaper.thm_allfields"
  for p in probes do
    IO.println s!"PROBE_CONTRAST\t{p}\t{if clA.contains p then "yes" else "no"}"

end Combined.Deps

set_option maxHeartbeats 0 in
#deps_report

#print axioms Combined.perm_all
#print axioms Combined.hc_all
#print axioms Combined.perm_approx_all
#print axioms Combined.hc_approx_all
#print axioms Paper.thm_allfields
