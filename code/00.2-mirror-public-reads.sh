#!/bin/bash
# Mirror public reads to gannet as full-quality .sra files, verified by MD5.
#
#   00.2-mirror-public-reads.sh <locations.tsv> <parallel> <BIOPROJECT> [<BIOPROJECT> ...]
#
# Runs ON gannet (it has wget and md5sum), so no compute node is involved.
# <locations.tsv> is metadata/sra_locations.tsv from the repo: run, bioproject,
# bytes, md5 and the AWS Open Data link, as given by NCBI's SRA locator.
# AWS delivers ~23 MB/s per connection to gannet; ENA FASTQ gave under 1 MB/s,
# which is why .sra is mirrored and FASTQ is made at the compute node
# (fasterq-dump) when a project is analysed.
#
# Projects are taken in the order given. A run enters
# raw/<BIOPROJECT>/mirror_manifest.tsv only after its MD5 matches NCBI's; the
# dashboard counts runs from that ledger. Safe to rerun: runs already in the
# ledger are skipped and partial downloads resume.
ROOT=/volume1/v1_web/project-nama-cush/raw
LOC=${1:?locations.tsv}; PAR=${2:?parallel downloads}; shift 2

fetch_one() {   # run bytes md5 url
  run=$1; md5=$3; url=$4; f=$run.sra
  grep -q -P "^$run\t" mirror_manifest.tsv && return 0
  for try in 1 2 3; do
    wget -q -c -O "$f" "$url"
    if [ "$(md5sum "$f" | cut -d' ' -f1)" = "$md5" ]; then
      printf '%s\t%s\t%s\t%s\t%s\n' "$run" "$f" "$(stat -c %s "$f")" "$md5" "$(date +%F)" >> mirror_manifest.tsv
      return 0
    fi
    echo "$(date '+%F %T') md5 mismatch $f (try $try)" >> mirror.log
    rm -f "$f"
  done
  echo "$(date '+%F %T') FAILED $f" >> mirror.log
}
export -f fetch_one

for P in "$@"; do
  mkdir -p "$ROOT/$P"; cd "$ROOT/$P" || exit 1
  [ -f mirror_manifest.tsv ] || printf 'run\tfile\tbytes\tmd5\tdate\n' > mirror_manifest.tsv
  awk -F'\t' -v p="$P" '$2==p {print $1, $3, $4, $5}' "$LOC" > files.txt
  echo "$(date '+%F %T') $P: $(wc -l < files.txt) runs to mirror" >> mirror.log
  xargs -P "$PAR" -L 1 bash -c 'fetch_one "$@"' _ < files.txt
  echo "$(date '+%F %T') $P: pass finished, $(( $(wc -l < mirror_manifest.tsv) - 1 )) runs in ledger" >> mirror.log
done
echo "$(date '+%F %T') all projects done"
