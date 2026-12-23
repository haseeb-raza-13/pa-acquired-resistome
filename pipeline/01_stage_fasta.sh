#!/usr/bin/env bash
# Stage 01 - stage the assemblies on the Linux disk, named by isolate ID.
#
# Two reasons this stage exists:
#   1. fastANI, mlst and snippy will not read gzipped input, so the set is decompressed
#      once (~110 GB on ext4) instead of being unpacked repeatedly by every stage.
#   2. Files are renamed from GCA_xxx_PDTyyy_genomic.fna.gz to <PDT isolate id>.fna, so
#      every downstream tool reports a clean sample name that joins to the metadata.

source "$(dirname "$0")/config.sh"
need_dirs

log "=== Stage 01: staging FASTA to $FASTA"
log "source: $FASTA_GZ_SRC"

# PA_SUBSET_N stages only that many isolates (deterministically sampled) - used by
# --test so the whole chain can be exercised without unpacking all 110 GB.
python3 - "$METADATA_CSV" "$FASTA_GZ_SRC" "$FASTA" "$PARALLEL" "${PA_SUBSET_N:-0}" <<'PY'
import csv, gzip, os, random, shutil, sys
from concurrent.futures import ThreadPoolExecutor

meta, src, dest, workers = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
subset_n = int(sys.argv[5])
jobs = []
with open(meta, encoding='utf-8') as fh:
    for r in csv.DictReader(fh):
        jobs.append((r['pdg_isolate_acc'], os.path.join(src, r['fasta_file'])))
if subset_n and subset_n < len(jobs):
    # fixed seed: the same subset every time, so test runs are comparable
    jobs = random.Random(1337).sample(jobs, subset_n)
    print(f'SUBSET MODE: {subset_n} of the full set', flush=True)
print(f'{len(jobs)} assemblies to stage', flush=True)

def stage(job):
    iso, gz = job
    out = os.path.join(dest, iso + '.fna')
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return 'cached'
    if not os.path.exists(gz):
        return f'MISSING SOURCE {gz}'
    tmp = out + '.part'
    try:
        with gzip.open(gz, 'rb') as fin, open(tmp, 'wb') as fout:
            shutil.copyfileobj(fin, fout, 1 << 20)   # full read validates the gzip CRC
        os.replace(tmp, out)
        return 'staged'
    except Exception as e:
        if os.path.exists(tmp):
            os.remove(tmp)
        return f'FAILED {iso}: {e}'

counts = {'staged': 0, 'cached': 0}
problems = []
with ThreadPoolExecutor(max_workers=workers) as ex:
    for i, res in enumerate(ex.map(stage, jobs), 1):
        if res in counts:
            counts[res] += 1
        else:
            problems.append(res)
        if i % 2000 == 0:
            print(f'  {i}/{len(jobs)}', flush=True)

print(f"staged {counts['staged']}, already present {counts['cached']}, problems {len(problems)}")
for p in problems[:10]:
    print('  ', p)
sys.exit(1 if problems else 0)
PY

find "$FASTA" -name '*.fna' -size +0 | sort > "$WORK/genome_list.txt"
log "Stage 01 complete: $(wc -l < "$WORK/genome_list.txt") genomes, $(du -sh "$FASTA" | cut -f1) on disk"
stage_done 01
