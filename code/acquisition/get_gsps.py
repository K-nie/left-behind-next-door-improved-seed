"""Download the Ghana Socioeconomic Panel Survey (GSPS) Waves 1-3 from Harvard
Dataverse doi:10.7910/DVN/E5QP0F (CC0). Stata originals are requested with
?format=original. The Dataverse folder structure is kept under
data/raw/ghana/gsps/. Each file is logged in docs/download_log.csv.
"""
import collections, json, os, subprocess, sys
sys.path.insert(0, os.path.dirname(__file__))
import dl

DOI = "doi:10.7910/DVN/E5QP0F"
API = "https://dataverse.harvard.edu/api"
OUT = os.path.join(dl.ROOT, "data/raw/ghana/gsps")

meta = json.loads(subprocess.run(["curl", "-fsS", "-m", "120", f"{API}/datasets/:persistentId/?persistentId={DOI}"],
                                 capture_output=True, text=True, check=True).stdout)
files = meta["data"]["latestVersion"]["files"]
seen = collections.Counter()
for f in files:
    df = f["dataFile"]
    stata = (df.get("originalFileFormat") or "").startswith("application/x-stata")
    name = df.get("originalFileName") or df["filename"]
    if stata and name.endswith(".tab"):
        name = name[:-4] + ".dta"
    sub = f.get("directoryLabel", "").replace("Ghana_Panel_Survey/", "").replace("Ghana_Panel_Survey", "")
    key = (sub, name)
    seen[key] += 1
    if seen[key] > 1:  # same name twice in one folder: keep both, tag with file id
        root, ext = os.path.splitext(name)
        name = f"{root}__id{df['id']}{ext}"
    dest = os.path.join(OUT, sub)
    os.makedirs(dest, exist_ok=True)
    url = f"{API}/access/datafile/{df['id']}" + ("?format=original" if stata else "")
    r = subprocess.run([sys.executable, os.path.join(os.path.dirname(__file__), "dl.py"),
                        "GHA1", url, os.path.relpath(dest, dl.ROOT), name], capture_output=True, text=True)
    print(r.stdout.strip() or r.stderr.strip())
