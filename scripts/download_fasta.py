"""Download every assembled FASTA (.fna.gz) listed in the isolate CSV.

Files land in fasta/ with the exact name held in the CSV's `fasta_file` column, so the
directory joins back to the dataset on that column (or on `genome_assembly_acc`).

Safe to stop and re-run: a file whose size already matches the CSV is skipped, and a
partial or wrong-sized file is re-fetched. Each download is verified against the byte
size recorded in the dataset before it is accepted.

Usage:  python scripts/download_fasta.py [workers]
Writes fasta_download_manifest.csv (one row per file: path, bytes, status).
"""
import csv
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN_CSV = os.path.join(ROOT, 'P_aeruginosa_global_isolates.csv')
DEST = os.path.join(ROOT, 'fasta')
MANIFEST = os.path.join(ROOT, 'fasta_download_manifest.csv')
UA = {'User-Agent': 'pa-genomics-fasta-fetch/1.0'}

sys.stdout.reconfigure(encoding='utf-8', errors='replace')


def fetch(job):
    """Download one file unless a correct copy already exists. Returns (row, status)."""
    url, path, expect = job['url'], job['path'], job['bytes']
    if os.path.exists(path) and os.path.getsize(path) == expect:
        return job, 'cached'
    tmp = path + '.part'
    for attempt in range(7):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=180) as resp, open(tmp, 'wb') as fh:
                while True:
                    chunk = resp.read(1 << 20)
                    if not chunk:
                        break
                    fh.write(chunk)
            got = os.path.getsize(tmp)
            if got != expect:
                # NCBI served something other than the recorded file - do not accept it.
                os.remove(tmp)
                if attempt == 6:
                    return job, f'size mismatch (got {got}, expected {expect})'
                time.sleep(2 ** attempt)
                continue
            os.replace(tmp, path)
            return job, 'downloaded'
        except Exception as e:
            if os.path.exists(tmp):
                os.remove(tmp)
            if attempt == 6:
                return job, f'error: {type(e).__name__}: {e}'
            time.sleep(min(2 ** attempt, 60))  # NCBI answers bursts with 503; wait it out
    return job, 'error: retries exhausted'


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    os.makedirs(DEST, exist_ok=True)
    rows = list(csv.DictReader(open(IN_CSV, encoding='utf-8')))
    jobs = [{'acc': r['genome_assembly_acc'], 'url': r['fasta_url'],
             'file': r['fasta_file'], 'path': os.path.join(DEST, r['fasta_file']),
             'bytes': int(r['fasta_size_bytes'])} for r in rows]
    total = sum(j['bytes'] for j in jobs)
    print(f'{len(jobs)} FASTA files, {total / 1e9:.2f} GB -> {DEST}', flush=True)

    done = bad = got_bytes = 0
    started = time.time()
    results = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for job, status in ex.map(fetch, jobs):
            done += 1
            got_bytes += job['bytes']
            if not status.startswith(('downloaded', 'cached')):
                bad += 1
                print(f'  FAIL {job["acc"]}: {status}', flush=True)
            results.append((job['file'], job['acc'], job['bytes'], status))
            if done % 250 == 0:
                el = time.time() - started
                rate = got_bytes / el / 1e6
                eta = (total - got_bytes) / max(rate * 1e6, 1) / 60
                print(f'  {done}/{len(jobs)}  {got_bytes / 1e9:.1f}/{total / 1e9:.1f} GB  '
                      f'{rate:.0f} MB/s  ETA {eta:.0f} min  failures {bad}', flush=True)

    with open(MANIFEST, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['fasta_file', 'genome_assembly_acc', 'expected_bytes', 'status'])
        w.writerows(results)

    on_disk = sum(os.path.getsize(os.path.join(DEST, f)) for f in os.listdir(DEST)
                  if f.endswith('.gz'))
    ok = sum(1 for r in results if r[3] in ('downloaded', 'cached'))
    print(f'\nComplete: {ok}/{len(jobs)} files verified, {bad} failed, '
          f'{on_disk / 1e9:.2f} GB on disk in {(time.time() - started) / 60:.1f} min')
    print(f'Manifest -> {MANIFEST}')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
