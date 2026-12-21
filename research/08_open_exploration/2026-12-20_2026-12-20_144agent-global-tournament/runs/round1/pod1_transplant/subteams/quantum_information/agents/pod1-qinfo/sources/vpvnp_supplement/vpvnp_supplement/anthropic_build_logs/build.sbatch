#!/bin/bash
#SBATCH -p cpu-fast
#SBATCH -J vpvnp-build
#SBATCH -n 1
#SBATCH -c 32
#SBATCH --mem=128G
#SBATCH -t 12:00:00
#SBATCH -o /home1/szeider/vpvnp_anthropic/logs/%x-%j.out
# Kernel check of anthropics/formal-math vp-vnp @ 11b6c7e: lake build (default targets) on node-local
# disk, then PrintAxioms.lean (theirs) and OurAxioms.lean (ours).
set -u
P=/home1/szeider/vpvnp_anthropic
LOG=$P/logs
RES=$LOG/result.txt
export PATH=$HOME/.elan/bin:$PATH
export LEAN_NUM_THREADS=${SLURM_CPUS_PER_TASK:-32}
B=$SLURM_TMPDIR/vp-vnp
T_ALL=$SECONDS

{ echo "job=$SLURM_JOB_ID node=$(hostname) start=$(date -Is) tmp=$SLURM_TMPDIR cpus=$LEAN_NUM_THREADS"
  echo "commit=$(git -C "$P/repo" rev-parse HEAD)"; } > "$RES"

cg=$(awk -F: '$1=="0"{print $3}' /proc/self/cgroup)
jobcg=/sys/fs/cgroup$(echo "$cg" | sed -E 's#(job_[0-9]+).*#\1#')
memof() { if [ -r "$jobcg/$1" ]; then echo $(( $(cat "$jobcg/$1") / 1073741824 ))G; else echo na; fi; }
locals() { find "$B/.lake/build/lib/lean" -name '*.olean' 2>/dev/null | wc -l; }

# ---- stage the prepared tree onto node-local disk
T0=$SECONDS
tar -C "$P/repo" -cf - vp-vnp | tar -C "$SLURM_TMPDIR" -xf -
echo "copy_status=${PIPESTATUS[*]} copy_seconds=$((SECONDS-T0))" >> "$RES"
echo "tmp_after_copy=$(du -sh "$B" | cut -f1) df_avail=$(df -hP "$SLURM_TMPDIR" | awk 'NR==2{print $4}')" >> "$RES"
cp "$P/OurAxioms.lean" "$B/OurAxioms.lean"

# ---- progress loop (every 5 minutes)
(
  while true; do
    last=$(grep -oE '\[[0-9]+/[0-9]+\]' "$LOG/build.log" 2>/dev/null | tail -1)
    echo "$(date -Is) local_oleans=$(locals) lake=$last load=$(cut -d' ' -f1-3 /proc/loadavg) mem_cur=$(memof memory.current) mem_peak=$(memof memory.peak)"
    sleep 300
  done
) >> "$LOG/progress.log" 2>&1 &
PROG=$!

# ---- build (default targets, as the README says)
cd "$B" || exit 1
lake --version >> "$RES" 2>&1
lean --version >> "$RES" 2>&1
T1=$SECONDS
lake build > "$LOG/build.log" 2>&1
BUILD_EXIT=$?
echo "build_exit=$BUILD_EXIT build_seconds=$((SECONDS-T1)) end=$(date -Is)" >> "$RES"
echo "network_lines_in_build_log=$(grep -ciE 'cloning|fetching|downloading|git clone' "$LOG/build.log")" >> "$RES"
echo "sorry_warnings_by_file:" >> "$RES"
grep -E "declaration uses 'sorry'|declaration uses \`sorry\`|uses sorry" "$LOG/build.log" \
  | grep -oE '[A-Za-z0-9_/]+\.lean' | sort | uniq -c >> "$RES"
echo "sorry_lines_total=$(grep -ciE 'sorry' "$LOG/build.log")" >> "$RES"
echo "warning_lines_total=$(grep -c 'warning' "$LOG/build.log") error_lines_total=$(grep -c 'error' "$LOG/build.log")" >> "$RES"

# ---- axioms
T2=$SECONDS
lake env lean scripts/PrintAxioms.lean > "$LOG/axioms_theirs.txt" 2>&1
echo "axioms_theirs_exit=$? seconds=$((SECONDS-T2))" >> "$RES"
T3=$SECONDS
lake env lean OurAxioms.lean > "$LOG/axioms_ours.txt" 2>&1
echo "axioms_ours_exit=$? seconds=$((SECONDS-T3))" >> "$RES"

kill "$PROG" 2>/dev/null
echo "$(date -Is) final local_oleans=$(locals) mem_peak=$(memof memory.peak)" >> "$LOG/progress.log"
echo "local_oleans=$(locals) all_oleans=$(find "$B/.lake" -name '*.olean' | wc -l)" >> "$RES"
for d in Nc Ov Paper NS1 Statement Challenge Solution; do
  echo "oleans_$d=$(find "$B/.lake/build/lib/lean" -path "*lib/lean/$d*" -name '*.olean' 2>/dev/null | wc -l)" >> "$RES"
done
echo "du_build=$(du -sh "$B" | cut -f1) du_local_build=$(du -sh "$B/.lake/build" | cut -f1) mem_peak=$(memof memory.peak)" >> "$RES"
echo "sha256 of sources as built:" >> "$RES"
( cd "$B" && sha256sum Ov/Core/Tensor.lean Nc/Flag/Cases.lean Nc/Price/Basic.lean Paper/Rate.lean Paper/Alternative.lean ) >> "$RES" 2>&1

# ---- save the tree if under 15 G
SIZE_G=$(du -s -BG "$B" | cut -f1 | tr -d G)
if [ "$SIZE_G" -lt 15 ]; then
  T4=$SECONDS
  tar -C "$SLURM_TMPDIR" -cf - vp-vnp | zstd -q -T16 -3 -o "$P/build.tar.zst.part"
  st="${PIPESTATUS[*]}"
  if [ "$st" = "0 0" ] && zstd -q -t "$P/build.tar.zst.part"; then
    mv "$P/build.tar.zst.part" "$P/build.tar.zst"
    echo "tarball=$P/build.tar.zst size=$(du -sh "$P/build.tar.zst" | cut -f1) tar_seconds=$((SECONDS-T4))" >> "$RES"
    cd / && rm -rf "$SLURM_TMPDIR" && echo "scratch_removed=$(ls -d "$SLURM_TMPDIR" 2>&1)" >> "$RES"
  else
    echo "tarball_failed status=$st; build kept at $(hostname):$B (partial file $P/build.tar.zst.part)" >> "$RES"
  fi
else
  echo "no_tarball size_G=$SIZE_G; build kept at $(hostname):$B" >> "$RES"
fi
echo "elapsed_seconds=$((SECONDS-T_ALL)) done=$(date -Is)" >> "$RES"
