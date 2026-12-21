#!/bin/bash
#SBATCH -p cpu-fast
#SBATCH -J oai-flats
#SBATCH -n 1
#SBATCH -c 64
#SBATCH --mem=256G
#SBATCH -t 2-00:00:00
#SBATCH --constraint=genoa|bc5
#SBATCH -o /home1/szeider/oai_flats/logs/%x-%j.out
# Stage 1: build OAI.Hierarchy.PrimeFlats and OAI.Hierarchy.PaperBounds of
# openai/math lean/ @ 3344da5 on node-local disk, then print axioms.
# Submit with: sbatch --export=ALL,QUOTA_USED_G=<used G at submit> build.sbatch
set -u
P=/home1/szeider/oai_flats
LOG=$P/logs
RES=$LOG/result.txt
export PATH=$HOME/.elan/bin:$PATH
export LEAN_NUM_THREADS=64
B=$SLURM_TMPDIR/lean
QUOTA_USED_G=${QUOTA_USED_G:-250}

{ echo "job=$SLURM_JOB_ID node=$(hostname) start=$(date -Is) tmp=$SLURM_TMPDIR"
  echo "quota_used_at_submit_G=$QUOTA_USED_G"; } > "$RES"

# cgroup memory files (v2) of the job, for the progress lines
cg=$(awk -F: '$1=="0"{print $3}' /proc/self/cgroup)
jobcg=/sys/fs/cgroup$(echo "$cg" | sed -E 's#(job_[0-9]+).*#\1#')
memof() { if [ -r "$jobcg/$1" ]; then echo $(( $(cat "$jobcg/$1") / 1073741824 ))G; else echo na; fi; }

# ---- stage the prepared tree onto node-local disk
T0=$SECONDS
tar -C "$P/repo" -cf - lean | tar -C "$SLURM_TMPDIR" -xf -
echo "copy_status=${PIPESTATUS[*]} copy_seconds=$((SECONDS-T0))" >> "$RES"
echo "tmp_after_copy=$(du -sh "$B" | cut -f1) df_avail=$(df -hP "$SLURM_TMPDIR" | awk 'NR==2{print $4}')" >> "$RES"
cp "$P/Axioms.lean" "$B/Axioms.lean"

# ---- progress loop (every 5 minutes)
(
  while true; do
    n=$(find "$B/.lake/build/lib/lean/OAI" -name '*.olean' 2>/dev/null | wc -l)
    last=$(grep -oE '\[[0-9]+/[0-9]+\]' "$LOG/build.log" 2>/dev/null | tail -1)
    echo "$(date -Is) oai_oleans=$n lake=$last load=$(cut -d' ' -f1-3 /proc/loadavg) tmp_avail=$(df -hP "$SLURM_TMPDIR" | awk 'NR==2{print $4}') mem_cur=$(memof memory.current) mem_peak=$(memof memory.peak)"
    sleep 300
  done
) >> "$LOG/progress.log" 2>&1 &
PROG=$!

# ---- build
cd "$B" || exit 1
lake --version >> "$RES" 2>&1
T1=$SECONDS
lake build +OAI.Hierarchy.PrimeFlats +OAI.Hierarchy.PaperBounds > "$LOG/build.log" 2>&1
BUILD_EXIT=$?
echo "build_exit=$BUILD_EXIT build_seconds=$((SECONDS-T1)) end=$(date -Is)" >> "$RES"
echo "network_lines_in_build_log=$(grep -ciE 'cloning|fetching|downloading|git clone' "$LOG/build.log")" >> "$RES"

# ---- axioms
if [ "$BUILD_EXIT" -eq 0 ]; then
  lake env lean Axioms.lean > "$LOG/axioms.txt" 2>&1
  echo "axioms_exit=$?" >> "$RES"
fi

kill "$PROG" 2>/dev/null
echo "$(date -Is) final oai_oleans=$(find "$B/.lake/build/lib/lean/OAI" -name '*.olean' | wc -l) mem_peak=$(memof memory.peak)" >> "$LOG/progress.log"
echo "oai_oleans=$(find "$B/.lake/build/lib/lean/OAI" -name '*.olean' | wc -l) all_oleans=$(find "$B/.lake" -name '*.olean' | wc -l)" >> "$RES"
SIZE_G=$(du -s -BG "$B" | cut -f1 | tr -d G)
echo "du_build=$(du -sh "$B" | cut -f1) du_oai_build=$(du -sh "$B/.lake/build" | cut -f1) mem_peak=$(memof memory.peak)" >> "$RES"

# ---- save the tree for stage 2 (conservative: uncompressed size + 30 G must fit)
FREE_G=$((250 - QUOTA_USED_G))
if [ "$SIZE_G" -lt 40 ] && [ $((SIZE_G + 30)) -le "$FREE_G" ]; then
  T2=$SECONDS
  tar -C "$SLURM_TMPDIR" -cf - lean | zstd -q -T16 -3 -o "$P/build.tar.zst.part"
  st="${PIPESTATUS[*]}"
  if [ "$st" = "0 0" ] && zstd -q -t "$P/build.tar.zst.part"; then
    mv "$P/build.tar.zst.part" "$P/build.tar.zst"
    echo "tarball=$P/build.tar.zst size=$(du -sh "$P/build.tar.zst" | cut -f1) tar_seconds=$((SECONDS-T2))" >> "$RES"
    cd / && rm -rf "$SLURM_TMPDIR/lean" && echo "scratch_removed=$(ls -d "$SLURM_TMPDIR/lean" 2>&1)" >> "$RES"
  else
    echo "tarball_failed status=$st; build kept at $(hostname):$B (partial file $P/build.tar.zst.part)" >> "$RES"
  fi
else
  echo "no_tarball size_G=$SIZE_G free_est_G=$FREE_G; build kept at $(hostname):$B" >> "$RES"
fi
echo "done=$(date -Is)" >> "$RES"
