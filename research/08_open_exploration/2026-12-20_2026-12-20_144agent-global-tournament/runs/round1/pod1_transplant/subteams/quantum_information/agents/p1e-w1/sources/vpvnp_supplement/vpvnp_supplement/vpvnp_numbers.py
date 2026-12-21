# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
# License: MIT. Copyright (c) 2026 Stefan Szeider.
"""Recomputes the derived numbers printed in the note "Combining Anthropic's proof of VP != VNP with OpenAI's
spectral flats" (vpvnp_note.pdf), in note order, and rechecks the counts, hashes and log values that the
note and the supplement README take from files.

The script does not read the note: the printed values are typed into it by hand, and their agreement with
the PDF was checked by reading. Exact integer and rational arithmetic only. One line per check: place,
printed value, computed value, ok or FAIL. The last line is ALL OK only if every check passed; the exit
code is 1 otherwise.

Files read. In the supplement archive they are next to this script; in the project repository the script
lies in vpvnp_note/ and reads ../combined/ and ../e10_bridge/cluster_logs/.
  combined/                         the Lean project (sources, PORTING.md, DEPS.txt, cluster_logs/)
  stage1_logs/result.txt, build.sbatch, progress.log   log, job script and progress log of the build of
                                    OpenAI's library (job 943519)
  anthropic_build_logs/result.txt   log of the build of Anthropic's original development (job 961395)

Run: uv run vpvnp_numbers.py [--original PATH]
  --original PATH   the folder vp-vnp/ of anthropics/formal-math at commit
                    11b6c7e3c927df2658f513b6b68ea7f8929c62c5; the 43 changed lines and the 17 changed files
                    are then also recounted by a line-by-line comparison with the ported files.
"""
import difflib
import hashlib
import re
import sys
from datetime import datetime
from fractions import Fraction
from pathlib import Path

FAILS = []
HERE = Path(__file__).resolve().parent


def check(place, printed, computed, cond, planted=False):
    """One check. With planted=True the printed value is a planted error and the check passes only if
    the comparison fails (a negative control through the same path)."""
    ok = (not cond) if planted else cond
    note = (" (planted error detected)" if ok else " (planted error NOT detected)") if planted else ""
    print(f"{'ok  ' if ok else 'FAIL'}  {place}: printed {printed}; computed {computed}{note}", flush=True)
    if not ok:
        FAILS.append(f"{place}: printed {printed}, computed {computed}{note}")


def first_existing(*cands):
    for c in cands:
        if c.exists():
            return c
    return cands[0]


COMBINED = first_existing(HERE / "combined", HERE.parent / "combined")
STAGE1 = first_existing(HERE / "stage1_logs", HERE.parent / "e10_bridge" / "cluster_logs")
ANTH_BUILD = first_existing(HERE / "anthropic_build_logs" / "result.txt",
                            HERE.parent / "e10_bridge" / "cluster_logs" / "anthropic" / "result.txt")


def kv(path):
    """key=value pairs of a result log (several pairs per line)."""
    out = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        for m in re.finditer(r"(\w+)=(\S+)", line):
            out.setdefault(m.group(1), m.group(2))
    return out

D = 1600 ** 2  # the denominator 1600^2 in the exponent (log2 m)^(4/3) / 1600^2


def sci(n, digits=3):
    """n > 0 as mantissa with `digits` significant digits and exponent, exact (round half up)."""
    e = len(str(n)) - 1
    scaled = Fraction(n, 10 ** (e - digits + 1))
    r = int(scaled + Fraction(1, 2))
    s = str(r)
    return f"{s[0]}.{s[1:]}e{e}"


# ---------------------------------------------------------------------------------------------------------
# Arithmetic. Write L = log2 m > 0. The bound is 2^(L^(4/3)/D). For L = c^3 with c > 0 rational the
# exponent is c^4/D, so the comparisons below are exact at cubes, and the ratio exponent / L = L^(1/3)/D is
# increasing in L. Hence: bound > m^2  <=>  L^(1/3) > 2D  <=>  L > (2D)^3.
# ---------------------------------------------------------------------------------------------------------

def exponent_at_cube(c):
    """The exponent L^(4/3)/1600^2 at L = c^3, exact."""
    c = Fraction(c)
    return c ** 4 / D


def crossover_m2():
    """Abstract and Section 3: the bound exceeds m^2 exactly when log2 m > (2*1600^2)^3."""
    return (2 * D) ** 3


def crossover_agrees(ours, toledo):
    """The printed crossover: ours with three significant digits, Toledo's audit page with two."""
    c = crossover_m2()
    return sci(c) == ours and sci(c, 2) == toledo


def permanent_variables(m):
    """The set of variables (i, j) that occur in the m x m permanent over the integers (brute force)."""
    from itertools import permutations
    monomials = {}
    for sigma in permutations(range(m)):
        key = tuple(sorted((sigma[i], i) for i in range(m)))
        monomials[key] = monomials.get(key, 0) + 1
    occurring = set()
    for key, coeff in monomials.items():
        if coeff != 0:
            occurring.update(key)
    return occurring, monomials


# Abstract and Section 3: the crossover for m^2, the same number in both places, and the value on
# C. Toledo's audit page (reference [5]), which gives it with two significant digits.
c2 = crossover_m2()
check("Abstract and Section 3, (2*1600^2)^3 (ours 1.34e20, Toledo's page 1.3e20)", "1.34e20, 1.3e20",
      f"{c2} = {sci(c2)}, {sci(c2, 2)}", crossover_agrees("1.34e20", "1.3e20"))
check("Section 3, the m^2 crossover is the cube of 2*1600^2", "(2*1600^2)^3",
      f"exponent at L=(2D)^3 is {exponent_at_cube(2 * D)}, 2L = {2 * c2}",
      exponent_at_cube(2 * D) == 2 * c2)
check("Section 3, bound vs m^2 on both sides of the crossover", "exceeds m^2 exactly when L > (2D)^3",
      "L=(2D-1)^3: below, L=(2D+1)^3: above",
      exponent_at_cube(2 * D - 1) < 2 * Fraction(2 * D - 1) ** 3
      and exponent_at_cube(2 * D + 1) > 2 * Fraction(2 * D + 1) ** 3)

# Section 3: every one of the m^2 variables occurs in the permanent
ok_vars = True
for m in range(1, 7):
    occ, mons = permanent_variables(m)
    ok_vars &= len(occ) == m * m and all(c == 1 for c in mons.values())
check("Section 3, each of the m^2 variables occurs with coefficient 1 (m = 1..6)", "m^2 variables",
      "brute force over all permutations", ok_vars)

# ---------------------------------------------------------------------------------------------------------
# Section 4: counts taken from the files of combined/.
# ---------------------------------------------------------------------------------------------------------

def lines_of(p):
    return p.read_bytes().count(b"\n")


ANTHROPIC_LIBS = ("Nc", "Paper", "NS1", "Ov")


def anthropic_files():
    return sorted(p for lib in ANTHROPIC_LIBS for p in (COMBINED / lib).rglob("*.lean"))


af = anthropic_files()
check("Section 4, ported modules of Anthropic's development", "319", len(af), len(af) == 319)
per_lib = {lib: len(list((COMBINED / lib).rglob("*.lean"))) for lib in ANTHROPIC_LIBS}
check("Section 4, ported modules by library (all of Nc, Ov, NS1; the 43 files under Paper/)",
      "Nc 236, Paper 43, NS1 29, Ov 11", per_lib, per_lib == {"Nc": 236, "Paper": 43, "NS1": 29, "Ov": 11})
check("Section 4, the top-level file Paper.lean is not ported", "absent",
      "absent" if not (COMBINED / "Paper.lean").exists() else "present", not (COMBINED / "Paper.lean").exists())
ab = kv(ANTH_BUILD)
ab_total = sum(int(ab.get(f"oleans_{k}", "0")) for k in ("Nc", "Ov", "Paper", "NS1", "Statement", "Challenge", "Solution"))
check("Section 4, modules of Anthropic's development (build of the original, job 961395)", "323",
      f"local_oleans={ab.get('local_oleans')}, by library sum {ab_total}, Paper {ab.get('oleans_Paper')}",
      ab.get("local_oleans") == "323" and ab_total == 323 and ab.get("oleans_Paper") == "44"
      and ab.get("commit") == "11b6c7e3c927df2658f513b6b68ea7f8929c62c5")
nl = sum(lines_of(p) for p in af)
check("Section 4, their lines", "72,705", f"{nl:,}", nl == 72705)
thr = lines_of(COMBINED / "Explicit" / "Thresholds.lean")
check("PORTING.md, the cone with Explicit/Thresholds.lean", "320 modules, 72,880 lines",
      f"{len(af) + 1} modules, {nl + thr:,} lines", len(af) + 1 == 320 and nl + thr == 72880)


def porting_rows():
    """Rows of the two tables of PORTING.md: (file, kind)."""
    rows = []
    text = (COMBINED / "PORTING.md").read_text(encoding="utf-8")
    for line in text.splitlines():
        if not line.startswith("| ") or line.startswith("| File") or line.startswith("|---"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) == 5:  # first table: File | Line | Original | New | Reason
            where = cells[1]
            if "definition" in where:
                kind = "definition"
            elif "proof of" in where:
                kind = "proof"
            elif "statement" in where:
                kind = "statement"
            else:
                kind = "?"
        elif len(cells) == 6:  # second table: File | Line | Original | New | Kind | Reason
            kind = cells[4]
        else:
            continue
        rows.append((cells[0], kind))
    return rows


rows = porting_rows()
kinds = {k: sum(1 for _, kk in rows if kk == k) for k in ("proof", "statement", "definition")}
files = {f for f, _ in rows}
check("Section 4, changed lines (rows of the tables of PORTING.md)", "43", len(rows), len(rows) == 43)
check("Section 4, files with changes", "17", len(files), len(files) == 17)
check("Section 4, changed lines by kind", "27 proof, 14 statement, 2 definition", kinds,
      kinds == {"proof": 27, "statement": 14, "definition": 2} and sum(kinds.values()) == len(rows))


def diff_original(orig):
    """Line-by-line comparison of the ported Anthropic files with the original folder."""
    changed_lines, changed_files, orig_lines = 0, 0, 0
    for p in af:
        rel = p.relative_to(COMBINED)
        q = orig / rel
        a = q.read_text(encoding="utf-8").splitlines()
        b = p.read_text(encoding="utf-8").splitlines()
        orig_lines += lines_of(q)
        n = sum(max(i2 - i1, j2 - j1) for tag, i1, i2, j1, j2 in
                difflib.SequenceMatcher(None, a, b, autojunk=False).get_opcodes() if tag != "equal")
        if n:
            changed_files += 1
            changed_lines += n
    return changed_lines, changed_files, orig_lines


if "--original" in sys.argv:
    orig = Path(sys.argv[sys.argv.index("--original") + 1]).resolve()
    cl, cf, ol = diff_original(orig)
    check("Section 4, changed lines and files recounted against the original", "43 lines in 17 files, 72,705 lines",
          f"{cl} lines in {cf} files, original {ol:,} lines", (cl, cf, ol) == (43, 17, 72705))
    # Modules of the original: the .lean files of the seven libraries of its lakefile (Nc, Ov, Paper, NS1 with
    # their root files, if any, and Statement, Challenge, Solution); scripts/ is not a library.
    libs = ("Nc", "Ov", "Paper", "NS1", "Statement", "Challenge", "Solution")
    omods = {str(p.relative_to(orig)) for lib in libs for p in
             list((orig / lib).rglob("*.lean")) + ([orig / f"{lib}.lean"] if (orig / f"{lib}.lean").exists() else [])}
    pmods = {str(p.relative_to(COMBINED)) for p in af}
    check("Section 4, 319 of the 323 modules, all except four top-level files (recounted against the original)",
          "323, missing Paper.lean Statement.lean Challenge.lean Solution.lean",
          f"{len(omods)}, missing {' '.join(sorted(omods - pmods))}",
          len(omods) == 323 and pmods <= omods
          and omods - pmods == {"Paper.lean", "Statement.lean", "Challenge.lean", "Solution.lean"})
else:
    print("note  the comparison with the original folder was not run (option --original PATH)")

OURS = {"Bridge/CaseOne.lean": 158, "Explicit/Thresholds.lean": 175, "Combined/Main.lean": 61,
        "Combined/AllSizes.lean": 270, "cluster_step/Combined/Final.lean": 131}
got = {k: lines_of(COMBINED / k) for k in OURS}
check("Section 4, lines of our five files", OURS, got, got == OURS)

oai = sorted((COMBINED / "OAI").rglob("*.lean"))
check("README, OpenAI files copied unchanged into combined/OAI/", "93", len(oai), len(oai) == 93)

manifest = (COMBINED / "lake-manifest.json").read_text(encoding="utf-8")
toolchain = (COMBINED / "lean-toolchain").read_text(encoding="utf-8").strip()
mrev = re.search(r'"rev":\s*"([0-9a-f]{40})",\s*"name":\s*"mathlib"', manifest)
check("Section 4, Mathlib revision", "d13f23b723b8a846827a245b89c10fc7d3f11612",
      mrev.group(1) if mrev else None, bool(mrev) and mrev.group(1) == "d13f23b723b8a846827a245b89c10fc7d3f11612")
check("Section 4, Lean version", "4.34.1", toolchain, toolchain == "leanprover/lean4:v4.34.1")
porting = (COMBINED / "PORTING.md").read_text(encoding="utf-8")
ok_src = ("11b6c7e3c927df2658f513b6b68ea7f8929c62c5" in porting and "Lean v4.33.1" in porting
          and "3344da59991ed94f9ba711217b29c1d760badfa6" in (COMBINED / "NOTICE_OAI.md").read_text(encoding="utf-8"))
check("Section 4, commits of the two developments, Lean 4.33.1 of Anthropic's",
      "11b6c7e3..., 3344da59..., 4.33.1", "found in PORTING.md and NOTICE_OAI.md", ok_src)

s1 = kv(STAGE1 / "result.txt")
s2 = kv(COMBINED / "cluster_logs" / "combined2_result.txt")
check("README, Slurm job numbers of the two builds", "943519, 962912", f"{s1.get('job')}, {s2.get('job')}",
      s1.get("job") == "943519" and s2.get("job") == "962912")
check("Section 4, modules of OpenAI's library (olean files after the build, job 943519)", "18,768",
      s1.get("oai_oleans"), s1.get("oai_oleans") == "18768" and s1.get("build_exit") == "0")
secs = int(s1.get("build_seconds", "0"))
check("Section 4 and README, build step of OpenAI's library: one run of 16 hours, 57,818 s", "16 hours, 57,818 s",
      f"{secs:,} s = {secs // 3600} h {secs % 3600 // 60} min", secs // 3600 == 16 and secs == 57818)
wall = (datetime.fromisoformat(s1.get("done", "")) - datetime.fromisoformat(s1.get("start", ""))).total_seconds()
check("README, wall time of job 943519", "16 h 15 min", f"{int(wall)} s = {round(wall / 60) // 60} h {round(wall / 60) % 60} min",
      round(wall / 60) == 16 * 60 + 15)
sb = (STAGE1 / "build.sbatch").read_text(encoding="utf-8")
cpus = re.search(r"^#SBATCH -c (\d+)", sb, re.M)
memreq = re.search(r"^#SBATCH --mem=(\S+)", sb, re.M)
check("Section 4 and README, CPUs and memory allocated to job 943519", "64 CPUs, 256 GB",
      f"-c {cpus.group(1) if cpus else None}, --mem={memreq.group(1) if memreq else None}, node {s1.get('node')}",
      bool(cpus) and cpus.group(1) == "64" and bool(memreq) and memreq.group(1) == "256G" and s1.get("node") == "b501")
check("README, disk use and peak of the cgroup memory counter of job 943519", "141 GB, 228 GB",
      f"{s1.get('du_build')}, {s1.get('mem_peak')}", s1.get("du_build") == "141G" and s1.get("mem_peak") == "228G")


def tail_hours(k):
    """Hours from the first progress line with at least 18,768 - k OpenAI modules to the end of the build."""
    end = datetime.fromisoformat(s1.get("end", ""))
    for line in (STAGE1 / "progress.log").read_text(encoding="utf-8").splitlines():
        m = re.match(r"(\S+) oai_oleans=(\d+)", line)
        if m and int(m.group(2)) >= 18768 - k:
            return (end - datetime.fromisoformat(m.group(1))).total_seconds() / 3600
    return None


h170, h70 = tail_hours(170), tail_hours(70)
check("README, the last 170 and the last 70 modules of job 943519 (progress.log)", "about 10 h, about 7.5 h",
      f"{h170:.2f} h, {h70:.2f} h" if h170 and h70 else None,
      h170 is not None and h70 is not None and 9.5 <= h170 <= 10.5 and 7.25 <= h70 <= 7.75)

s2 = kv(COMBINED / "cluster_logs" / "combined2_result.txt")
check("Section 4, final build (job 962912): modules of ours built, others rebuilt", "324, 0",
      f"{s2.get('ours_built_lines')}, {s2.get('non_ours_rebuilt_lines')}",
      s2.get("ours_built_lines") == "324" and s2.get("non_ours_rebuilt_lines") == "0" and s2.get("build_exit") == "0")
check("README, build time and CPUs of the final build", "810 s, 32 CPUs",
      f"{s2.get('build_seconds')} s, {s2.get('cpus')} CPUs", s2.get("build_seconds") == "810" and s2.get("cpus") == "32")
check("Section 4, sorry warnings and error lines of the final build", "0, 0",
      f"{s2.get('sorry_warnings')}, {s2.get('error_lines')}",
      s2.get("sorry_warnings") == "0" and s2.get("error_lines") == "0")
blog = (COMBINED / "cluster_logs" / "combined2_build.log").read_text(encoding="utf-8").splitlines()
bl_built = sum(1 for l in blog if re.search(r"\] Built (Nc|Ov|NS1|Paper|Explicit|Bridge|Combined)\.", l))
bl_other = sum(1 for l in blog if re.search(r"\] (Built|Building) ", l)
               and not re.search(r"\] (Built|Building) (Nc|Ov|NS1|Paper|Explicit|Bridge|Combined)(\.| )", l))
bl_sorry = sum(1 for l in blog if "declaration uses 'sorry'" in l)
bl_warn = [l for l in blog if l.startswith("warning:")]
bl_depr = sum(1 for l in bl_warn if "deprecated" in l.lower())
check("README, counts recomputed from combined2_build.log (built, others, sorry; warning lines, deprecations)",
      "324, 0, 0; 1,428, 1,327", f"{bl_built}, {bl_other}, {bl_sorry}; {len(bl_warn):,}, {bl_depr:,}",
      (bl_built, bl_other, bl_sorry, len(bl_warn), bl_depr) == (324, 0, 0, 1428, 1327))
check("README, sorry warnings of the build of Anthropic's original (job 961395)", "5, all from Challenge.lean",
      f"sorry_lines_total={ab.get('sorry_lines_total')}",
      ab.get("sorry_lines_total") == "5"
      and re.search(r"^\s*5 Challenge\.lean$", ANTH_BUILD.read_text(encoding="utf-8"), re.M) is not None)
check("Section 4, the ported modules and our files add up to the final build", "319 + 5 = 324",
      len(af) + len(OURS), len(af) + len(OURS) == 324)

ax = (COMBINED / "cluster_logs" / "combined2_axioms.txt").read_text(encoding="utf-8")
axl = re.findall(r"^'([\w.]+)' depends on axioms: \[(.*)\]$", ax, re.M)
check("Section 4 and README, each of the ten theorems of Final.lean with the axioms propext, Classical.choice, Quot.sound", "10",
      f"{len(axl)} axiom lines", len(axl) == 10 and all(a == "propext, Classical.choice, Quot.sound" for _, a in axl)
      and "Combined.perm_all_every_field" in {n for n, _ in axl})



def deps_sections(path):
    """DEPS.txt (output of Combined/Deps.lean): global values and, per '== NAME' section, its tab-separated values."""
    glob, secs, cur = {}, {}, None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("== "):
            cur = line[3:].strip()
            secs[cur] = {}
            continue
        parts = line.split("\t")
        if len(parts) >= 2 and re.fullmatch(r"[A-Z_]+", parts[0]) and parts[1].isdigit():
            (secs[cur] if cur else glob).setdefault(parts[0], int(parts[1]))
    return glob, secs


dg, ds = deps_sections(COMBINED / "DEPS.txt")
roots = ["Combined.perm_all", "Combined.hc_all", "Combined.perm_approx_all", "Combined.hc_approx_all"]
union = ds.get("UNION of the four", {})
check("Section 4, ported modules used by the four bounds (DEPS.txt, union)", "64 of 319",
      f"{union.get('ANTHROPIC_MODULES_USED')} of {dg.get('ANTHROPIC_MODULES_IN_ENV')}",
      union.get("ANTHROPIC_MODULES_USED") == 64 and dg.get("ANTHROPIC_MODULES_IN_ENV") == 319 == len(af)
      and all(r in ds for r in roots))
zero = all(ds[s].get("USED_CONTRACTING_PAPER_MODULES") == 0 and ds[s].get("USED_CONTRACTING_ONLY_CONE_MODULES") == 0
           for s in roots + ["UNION of the four"] if s in ds)
check("Section 4, no module of the contracting case in the four bounds (both criteria)", "0",
      "0 in each of the four and in the union" if zero else "nonzero", zero and all(r in ds for r in roots))
con = ds.get("CONTRAST Paper.thm_allfields", {})
n_contr = (dg.get("CONTRACTING_PAPER_MODULES") or 0) + (dg.get("CONTRACTING_ONLY_CONE") or 0)
check("Section 4, the walk finds all 197 modules of the contracting case in Paper.thm_allfields (control)", "197",
      f"{con.get('USED_CONTRACTING_PAPER_MODULES')} + {con.get('USED_CONTRACTING_ONLY_CONE_MODULES')} used"
      f" of {dg.get('CONTRACTING_PAPER_MODULES')} + {dg.get('CONTRACTING_ONLY_CONE')} = {n_contr}",
      con.get("USED_CONTRACTING_PAPER_MODULES") == dg.get("CONTRACTING_PAPER_MODULES") == 20
      and con.get("USED_CONTRACTING_ONLY_CONE_MODULES") == dg.get("CONTRACTING_ONLY_CONE") == 177
      and n_contr == 197)
walk_ax = re.findall(r"^AXIOMS_WALK\t(.*)$", (COMBINED / "DEPS.txt").read_text(encoding="utf-8"), re.M)
print_ax = re.findall(r"^'([\w.]+)' depends on axioms: \[(.*)\]$", (COMBINED / "DEPS.txt").read_text(encoding="utf-8"), re.M)
check("README, the axioms collected by the walk equal those of #print axioms (control)",
      "Classical.choice, Quot.sound, propext", f"{len(walk_ax)} walk sets, {len(print_ax)} #print axioms lines",
      len(walk_ax) == 6 and all(w == "#[Classical.choice, Quot.sound, propext]" for w in walk_ax)
      and len(print_ax) == 5 and all(sorted(a.split(", ")) == ["Classical.choice", "Quot.sound", "propext"]
                                     for _, a in print_ax))

# The sources compiled in job 962912 are the files of this supplement (sha256 logged by the job).
logged = dict(re.findall(r"^sha256 (\S+)=([0-9a-f]{64})$",
                         (COMBINED / "cluster_logs" / "combined2_result.txt").read_text(encoding="utf-8"), re.M))
local = {"Combined/Final.lean": "cluster_step/Combined/Final.lean"}
ok_hash = len(logged) == 7
for k, v in logged.items():
    ok_hash &= hashlib.sha256((COMBINED / local.get(k, k)).read_bytes()).hexdigest() == v
check("README, seven of the files compiled in job 962912 are the files here (logged sha256 values)", "identical",
      f"{len(logged)} logged values compared", ok_hash)

# ---------------------------------------------------------------------------------------------------------
# Negative controls: planted errors must be detected.
# ---------------------------------------------------------------------------------------------------------
check("control: the wrong formula 1600^6 (crossover with m in place of m^2) does not give the printed 1.34e20",
      "not 1.34e20", sci(1600 ** 6), sci(1600 ** 6) != "1.34e20")
check("control: a wrong printed crossover through the path of the crossover check", "1.43e20, 1.3e20",
      f"{sci(c2)}, {sci(c2, 2)}", crossover_agrees("1.43e20", "1.3e20"), planted=True)
k0, v0 = next(iter(logged.items()))
planted = (COMBINED / local.get(k0, k0)).read_bytes() + b"\n"
check("control: a file with one added newline does not match its logged sha256", "mismatch",
      k0, hashlib.sha256(planted).hexdigest() != v0)

if FAILS:
    print(f"{len(FAILS)} FAILED")
    for f in FAILS:
        print("  FAIL " + f)
    sys.exit(1)
print("ALL OK")
