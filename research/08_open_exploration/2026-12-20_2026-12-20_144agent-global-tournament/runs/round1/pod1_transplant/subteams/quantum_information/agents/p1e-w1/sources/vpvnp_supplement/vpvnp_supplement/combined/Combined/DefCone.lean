/-
Copyright (c) 2026 Stefan Szeider. All rights reserved.
Released under the Apache License, Version 2.0 (see LICENSE_OAI or LICENSE_ANTHROPIC, the same text).
SPDX-License-Identifier: Apache-2.0
Author: Stefan Szeider
This file was developed with Claude Code.
-/
import Combined.Main

/-!
The definitional cone of the final statements inside Anthropic's files, for `port_diff.py`.

Starting from the constants in the types of T1 to T5, the command follows the constants in the type of every
declaration it meets and in the value of every definition (and the constructors of every inductive type), and
keeps those declared in a module of `Nc`, `Ov`, `Paper` or `NS1`. For each it prints
`CONE <name> <module> <first line> <last line>`, the source range of the declaration (for an auxiliary declaration
without a range, such as `match_1`, that of the nearest enclosing name with one).
Run with `lake env lean Combined/DefCone.lean`.
-/

open Lean Elab Command

namespace Combined.DefCone

def anthropicRoots : List String := ["Nc", "Ov", "Paper", "NS1"]

def moduleOf (env : Environment) (c : Name) : Option Name :=
  (env.getModuleIdxFor? c).map fun idx => env.header.moduleNames[idx.toNat]!

elab "#def_cone " ids:ident* : command => do
  let env ← getEnv
  let mut todo : Array Name := #[]
  for id in ids do
    let n ← liftCoreM <| realizeGlobalConstNoOverloadWithInfo id
    let some ci := env.find? n | throwError "unknown constant {n}"
    todo := todo ++ ci.type.getUsedConstants
  let mut seen : NameSet := {}
  let mut found : Array (Name × Name) := #[]
  while !todo.isEmpty do
    let c := todo.back!
    todo := todo.pop
    if seen.contains c then continue
    seen := seen.insert c
    let some mod := moduleOf env c | continue
    unless anthropicRoots.contains mod.getRoot.toString do continue
    found := found.push (c, mod)
    let some ci := env.find? c | continue
    todo := todo ++ ci.type.getUsedConstants
    match ci with
    | .defnInfo d => todo := todo ++ d.value.getUsedConstants
    | .opaqueInfo d => todo := todo ++ d.value.getUsedConstants
    | .inductInfo d => todo := todo ++ d.ctors.toArray
    | .ctorInfo d => todo := todo.push d.induct
    | _ => pure ()
  let sorted := found.qsort (fun a b => a.1.toString < b.1.toString)
  for (c, mod) in sorted do
    let mut n := c
    let mut r ← findDeclarationRanges? n
    while r.isNone && !n.getPrefix.isAnonymous do
      n := n.getPrefix
      r ← findDeclarationRanges? n
    match r, moduleOf env n with
    | some rg, some m => IO.println s!"CONE\t{c}\t{m}\t{rg.range.pos.line}\t{rg.range.endPos.line}"
    | _, _ => IO.println s!"NORANGE\t{c}\t{mod}"
  IO.println s!"TOTAL\t{sorted.size}"

end Combined.DefCone

#def_cone Combined.perm_explicit Combined.hc_explicit Combined.perm_approx_explicit Combined.hc_approx_explicit
  Combined.flat_of_flats
