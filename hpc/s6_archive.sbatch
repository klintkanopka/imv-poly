#!/bin/bash
# s6_archive.sbatch -- S6 wrap-up, task D: pack the S6 task files and logs
# ($S6_TASKS, /scratch/$USER/imv-poly/tasks_s6) into one verified tarball in the
# lab folder, as hpc/archive.sbatch did for stage 1 (submitted by
# hpc/s6_wrapup_submit.sh archive, which sets DEST and S6_TASKS):
#   1. a checksum of every file is taken from the source (NAME.files.sha256);
#   2. the folder is packed into DEST/NAME.tar.gz (written as .part, then renamed);
#   3. the tarball is read back: its regular files are counted and every
#      file's checksum is recomputed from the archive and compared with step 1;
#   4. the tarball's own checksum is written to NAME.tar.gz.sha256.
# One line goes to DEST/archive_status.txt: name, ok or FAIL, files in the
# source, files in the tarball, files whose checksum differs. An existing
# tarball is never overwritten. Nothing is removed from scratch.
#SBATCH --job-name=imv-s6-archive
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -uo pipefail
source hpc/config.sh
STATUS="$DEST/archive_status.txt"
WORK="$SCRATCH_BASE/tmp/archive-$SLURM_JOB_ID"
mkdir -p "$WORK"
export LC_ALL=C

name="tasks_s6_$(date +%Y%m%d)"; src="$S6_TASKS"
parent="$(dirname "$src")"; base="$(basename "$src")"; tarball="$DEST/$name.tar.gz"
echo "== $name: $src -> $tarball ($(date '+%F %T'))"
if [ -e "$tarball" ]; then
  echo "$tarball exists; not overwritten"
  echo "$name FAIL exists - -" >> "$STATUS"; exit 1
fi
( cd "$parent" && find "$base" -type f -print0 | sort -z | xargs -0 -r sha256sum ) > "$DEST/$name.files.sha256"
n_src=$(wc -l < "$DEST/$name.files.sha256")
if ! tar -C "$parent" -czf "$tarball.part" "$base"; then
  echo "tar failed for $name"; rm -f "$tarball.part"
  echo "$name FAIL $n_src tar-failed -" >> "$STATUS"; exit 1
fi
mv "$tarball.part" "$tarball"
n_tar=$(tar -tzvf "$tarball" | grep -c '^-')
tar -xzf "$tarball" --to-command='printf "%s  %s\n" "$(sha256sum | cut -d" " -f1)" "$TAR_FILENAME"' \
  | sort > "$WORK/$name.tar.sha256"
n_bad=$(sort "$DEST/$name.files.sha256" | comm -3 - "$WORK/$name.tar.sha256" | wc -l)
( cd "$DEST" && sha256sum "$name.tar.gz" > "$name.tar.gz.sha256" )
if [ "$n_src" -gt 0 ] && [ "$n_src" -eq "$n_tar" ] && [ "$n_bad" -eq 0 ]; then
  echo "$name ok $n_src $n_tar $n_bad" >> "$STATUS"
else
  echo "$name FAIL $n_src $n_tar $n_bad" >> "$STATUS"
fi
echo "$name: $n_src files in source, $n_tar in tarball, $n_bad checksum mismatches ($(du -h "$tarball" | cut -f1))"
rm -rf "$WORK"
cat "$STATUS"
! grep -q FAIL "$STATUS"
