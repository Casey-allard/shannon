#!/bin/bash
#SBATCH -p cpu-fast
#SBATCH -J oai-combined2
#SBATCH -w b501
#SBATCH -n 1
#SBATCH -c 32
#SBATCH --mem=160G
#SBATCH -t 12:00:00
#SBATCH -o /home1/szeider/oai_flats/logs/%x-%j.out
# Combined step: compile Combined.Final (permanent and HC bounds with explicit thresholds, approximating versions,
# Paper.Flat K, each discharged with OAI.Hierarchy.prime_flats) inside a COPY of the tree built by job 943519
# (openai/math lean/ @ 3344da5, Lean 4.34.1), then print axioms. Second run (adds Combined.AllSizes); copy of combined.sbatch (job 962038).
# The original tree b501:/scratch/szeider/943519/lean is only read.
set -u
P=/home1/szeider/oai_flats
LOG=$P/logs
RES=$LOG/combined2_result.txt
BLOG=$LOG/combined2_build.log
PLOG=$LOG/combined2_progress.log
AX=$LOG/combined2_axioms.txt
SRC_SCRATCH=/scratch/szeider/943519/lean
SRC_SRC=$P/combined_src2.tar.gz
export PATH=$HOME/.elan/bin:$PATH
export LEAN_NUM_THREADS=32
export GIT_TERMINAL_PROMPT=0
T00=$SECONDS
OURS='Nc|Ov|NS1|Paper|Explicit|Bridge|Combined'

{ echo "job=$SLURM_JOB_ID node=$(hostname) start=$(date -Is) tmp=${SLURM_TMPDIR:-unset} cpus=${SLURM_CPUS_PER_TASK:-unset}"; } > "$RES"
: > "$PLOG"

# Own scratch copy only; remove it on exit (it is a copy).
if [ -z "${SLURM_TMPDIR:-}" ] || [ "$SLURM_TMPDIR" != "/scratch/szeider/$SLURM_JOB_ID" ]; then
  echo "ERROR: unexpected SLURM_TMPDIR=${SLURM_TMPDIR:-unset}; refusing to run" >> "$RES"; exit 2
fi
cleanup() {
  cd / || return
  if [ "$SLURM_TMPDIR" = "/scratch/szeider/$SLURM_JOB_ID" ]; then
    rm -rf "/scratch/szeider/$SLURM_JOB_ID"
    echo "own_tmp_removed=$(ls -d "/scratch/szeider/$SLURM_JOB_ID" 2>&1)" >> "$RES"
  fi
}
trap cleanup EXIT
B=$SLURM_TMPDIR/lean

# ---- copy the built tree
ok_tree() { [ -f "$1/.lake/build/lib/lean/OAI/Hierarchy/PrimeFlats.olean" ] && [ -f "$1/.lake/build/lib/lean/OAI/Hierarchy/PaperBounds.olean" ] && [ -f "$1/lakefile.lean" ]; }
T0=$SECONDS
if ok_tree "$SRC_SCRATCH"; then
  echo "tree_used=scratch $(hostname):$SRC_SCRATCH" >> "$RES"
  tar -C "$(dirname "$SRC_SCRATCH")" -cf - lean | tar -C "$SLURM_TMPDIR" -xf -
  echo "copy_status=${PIPESTATUS[*]} copy_seconds=$((SECONDS-T0))" >> "$RES"
else
  echo "ERROR: built tree $SRC_SCRATCH incomplete or missing ($(ls -d "$SRC_SCRATCH" 2>&1))" >> "$RES"
  exit 3
fi
if ! ok_tree "$B"; then echo "ERROR: copied tree at $B lacks PrimeFlats/PaperBounds oleans" >> "$RES"; exit 3; fi
echo "copy_du=$(du -sh "$B" | cut -f1) df_avail=$(df -hP "$SLURM_TMPDIR" | awk 'NR==2{print $4}')" >> "$RES"

# ---- state of the copy before adding our sources (expected: none of our dirs, no lean_lib of ours)
for d in Nc Ov NS1 Paper Explicit Bridge Combined; do
  if [ -e "$B/$d" ]; then echo "WARNING: copy already contains $d/ ; moved to $d.pre (own copy)" >> "$RES"; mv "$B/$d" "$B/$d.pre"; fi
done
echo "preexisting_ours_lean_lib_lines=$(grep -cE "^lean_lib +($OURS)( |$)" "$B/lakefile.lean")" >> "$RES"
echo "lakefile_lines_before=$(wc -l < "$B/lakefile.lean")" >> "$RES"

# ---- add the sources and the lean_lib entries (copy only)
tar -C "$B" -xzf "$SRC_SRC"
echo "src_untar_exit=$? src_tar_sha256=$(sha256sum "$SRC_SRC" | cut -d' ' -f1)" >> "$RES"
for d in Nc Ov NS1 Paper Explicit Bridge Combined; do echo "files_$d=$(find "$B/$d" -name '*.lean' | wc -l)"; done | tr '\n' ' ' >> "$RES"; echo >> "$RES"
for f in Combined/AllSizes.lean Combined/Final.lean Combined/Main.lean Explicit/Thresholds.lean Bridge/CaseOne.lean Nc/Rate/Defs.lean Nc/Flag/Cases.lean; do
  echo "sha256 $f=$(sha256sum "$B/$f" | cut -d' ' -f1)" >> "$RES"
done
# Entries exactly as in the header of the new Combined/Final.lean.
cat >> "$B/lakefile.lean" <<'EOF'

lean_lib Ov where
  globs := #[`Ov.+]
lean_lib NS1 where
  globs := #[`NS1.+]
lean_lib Nc where
  globs := #[`Nc.+]
lean_lib Paper where
  globs := #[`Paper.+]
lean_lib Explicit where
  roots := #[`Explicit.Thresholds]
lean_lib Bridge where
  roots := #[`Bridge.CaseOne]
lean_lib Combined where
  roots := #[`Combined.Main, `Combined.AllSizes, `Combined.Final]
EOF
echo "lakefile_lines_after=$(wc -l < "$B/lakefile.lean")" >> "$RES"

# ---- build, with a watchdog against a rebuild of OpenAI's library or of packages
cd "$B" || exit 1
lake --version >> "$RES" 2>&1
THRESH=20
count_other() { grep -E '\] (Built|Building) ' "$BLOG" | grep -cvE "\] (Built|Building) ($OURS)(\.| )"; }
count_ours()  { grep -cE "\] Built ($OURS)\." "$BLOG"; }
T1=$SECONDS
setsid lake build +Combined.Final > "$BLOG" 2>&1 &
LPID=$!
STOPPED=0
LASTP=-300
while kill -0 "$LPID" 2>/dev/null; do
  sleep 30
  el=$((SECONDS-T1))
  other=$(count_other)
  if [ $((el-LASTP)) -ge 300 ]; then
    echo "$(date -Is) el=${el}s ours_built=$(count_ours) non_ours_built_or_building=$other errors=$(grep -c 'error' "$BLOG") last=$(grep -E '\] (Built|Building) ' "$BLOG" | tail -1 | cut -c1-120)" >> "$PLOG"
    LASTP=$el
  fi
  if [ "$el" -le 1800 ] && [ "$other" -gt "$THRESH" ]; then
    kill -TERM -- -"$LPID" 2>/dev/null; sleep 10; kill -KILL -- -"$LPID" 2>/dev/null
    STOPPED=1; break
  fi
done
wait "$LPID"; BUILD_EXIT=$?
echo "build_exit=$BUILD_EXIT build_seconds=$((SECONDS-T1)) end=$(date -Is)" >> "$RES"
for l in Nc Ov NS1 Paper Explicit Bridge Combined OAI; do echo "built_$l=$(grep -cE "\] Built $l\." "$BLOG")"; done | tr '\n' ' ' >> "$RES"; echo >> "$RES"
echo "non_ours_rebuilt_lines=$(count_other) ours_built_lines=$(count_ours) replayed_lines=$(grep -c 'Replayed ' "$BLOG")" >> "$RES"
echo "network_lines_in_build_log=$(grep -ciE 'cloning|fetching|downloading|git clone' "$BLOG")" >> "$RES"
echo "sorry_warnings=$(grep -c "declaration uses 'sorry'" "$BLOG") error_lines=$(grep -c 'error' "$BLOG")" >> "$RES"
echo "progress_final $(date -Is) ours_built=$(count_ours) non_ours=$(count_other) exit=$BUILD_EXIT" >> "$PLOG"
if [ "$STOPPED" -eq 1 ]; then
  echo "STOPPED: lake was rebuilding modules outside ours (more than $THRESH within 30 min); build killed" >> "$RES"
  echo "elapsed_seconds=$((SECONDS-T00)) done=$(date -Is)" >> "$RES"
  exit 4
fi

# ---- axioms
AX_EXIT=na
if [ "$BUILD_EXIT" -eq 0 ]; then
  cat > "$B/CombinedCheck.lean" <<'EOF'
import Combined.Final

set_option pp.fullNames true
set_option pp.numericTypes true

#check @Combined.flats_every_field
#check @Combined.flat_every_field
#check @Combined.perm_explicit_every_field
#check @Combined.hc_explicit_every_field
#check @Combined.perm_approx_explicit_every_field
#check @Combined.hc_approx_explicit_every_field
#check @Combined.perm_all_every_field
#check @Combined.hc_all_every_field
#check @Combined.perm_approx_all_every_field
#check @Combined.hc_approx_all_every_field
#print axioms Combined.flats_every_field
#print axioms Combined.flat_every_field
#print axioms Combined.perm_explicit_every_field
#print axioms Combined.hc_explicit_every_field
#print axioms Combined.perm_approx_explicit_every_field
#print axioms Combined.hc_approx_explicit_every_field
#print axioms Combined.perm_all_every_field
#print axioms Combined.hc_all_every_field
#print axioms Combined.perm_approx_all_every_field
#print axioms Combined.hc_approx_all_every_field
EOF
  T2=$SECONDS
  lake env lean CombinedCheck.lean > "$AX" 2>&1
  AX_EXIT=$?
  echo "axioms_exit=$AX_EXIT axioms_seconds=$((SECONDS-T2))" >> "$RES"
fi
echo "elapsed_seconds=$((SECONDS-T00)) done=$(date -Is)" >> "$RES"
[ "$BUILD_EXIT" -eq 0 ] && [ "$AX_EXIT" = "0" ] && exit 0
exit 1
