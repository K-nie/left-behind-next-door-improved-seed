"""Download a file, then append a row to docs/download_log.csv.

Usage: python3 code/acquisition/dl.py MANIFEST_ID URL DEST_DIR [FILE_NAME]

Tries twice. On a second failure, logs the reason in the size_bytes/sha256
columns as FAILED and exits non-zero.
"""
import csv
import datetime
import hashlib
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LOG = os.path.join(ROOT, "docs", "download_log.csv")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def log_row(mid, name, url, size, digest):
    with open(LOG, "a", newline="") as f:
        csv.writer(f).writerow(
            [mid, name, url, datetime.date.today().isoformat(), size, digest])


def log_existing(mid, path, url):
    log_row(mid, os.path.relpath(path, ROOT), url, os.path.getsize(path), sha256(path))


def main():
    mid, url, dest = sys.argv[1:4]
    name = sys.argv[4] if len(sys.argv) > 4 else url.rstrip("/").split("/")[-1]
    dest = os.path.join(ROOT, dest)
    os.makedirs(dest, exist_ok=True)
    out = os.path.join(dest, name)
    err = ""
    for _ in range(2):
        r = subprocess.run(["curl", "-fsSL", "--retry", "2", "-m", "3600", "-o", out, url],
                           capture_output=True, text=True)
        if r.returncode == 0 and os.path.getsize(out) > 0:
            log_existing(mid, out, url)
            print(f"ok {name} {os.path.getsize(out)}")
            return
        err = r.stderr.strip().replace("\n", " ")[:200] or f"curl exit {r.returncode}"
    log_row(mid, os.path.relpath(out, ROOT), url, "FAILED", err)
    print(f"FAILED {name}: {err}")
    sys.exit(1)


if __name__ == "__main__":
    main()
