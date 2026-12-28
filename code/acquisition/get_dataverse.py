"""Download every file in a Dataverse dataset, original format where the
file was ingested, and log each one in docs/download_log.csv.

Usage: python3 code/acquisition/get_dataverse.py MANIFEST_ID BASE_URL PERSISTENT_ID DEST_DIR
"""
import json, os, subprocess, sys
sys.path.insert(0, os.path.dirname(__file__))
import dl

mid, base, pid, dest = sys.argv[1:5]
meta = json.loads(subprocess.run(
    ["curl", "-fsS", "-m", "120", f"{base}/api/datasets/:persistentId/?persistentId={pid}"],
    capture_output=True, text=True, check=True).stdout)
for f in meta["data"]["latestVersion"]["files"]:
    df = f["dataFile"]
    ingested = bool(df.get("originalFileFormat"))
    name = df.get("originalFileName") or df["filename"]
    sub = f.get("directoryLabel", "")
    url = f"{base}/api/access/datafile/{df['id']}" + ("?format=original" if ingested else "")
    r = subprocess.run([sys.executable, os.path.join(os.path.dirname(__file__), "dl.py"),
                        mid, url, os.path.join(dest, sub), name], capture_output=True, text=True)
    print(r.stdout.strip() or r.stderr.strip())
