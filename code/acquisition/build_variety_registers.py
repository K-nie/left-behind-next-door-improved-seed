"""Build data/raw/variety_registers/variety_release_years.csv (manifest SP4).

Reads only the official source files saved under
data/raw/variety_registers/sources/ and writes one row per variety per source.
Run from the project root:

    python code/acquisition/build_variety_registers.py

Needs pdfplumber (tested with 0.11.11) for the KEPHIS PDF. The FAO West African
Catalogue rows are a hand transcription of the PDF tables (columns 1-4) and are
listed below in FAO_ROWS.
"""
import csv
import html
import json
import os
import re

ROOT = os.getcwd()
SRC = os.path.join(ROOT, "data/raw/variety_registers/sources")
OUT = os.path.join(ROOT, "data/raw/variety_registers/variety_release_years.csv")
COLS = ["country", "crop", "variety_name", "synonyms", "release_year",
        "releasing_body", "source_url"]

URL_KEPHIS = "https://www.kephis.org/images/pdf-files/NATIONALVARIETYLISTEDITEDAPRIL2023FINAL.pdf"
URL_FAO_MAIZE = "https://www.fao.org/docrep/pdf/010/i0062e/i0062e02.pdf"
URL_FAO_CASSAVA = "https://www.fao.org/docrep/pdf/010/i0062e/i0062e04.pdf"
URL_CSIR_PDF = ("https://web.archive.org/web/20260515104844/https://csir.org.gh/images/new/"
                "csir_media/forms/newsletter/crop%20varieties%20released%20and%20registered%20in%20ghana.pdf")
URL_CRI_CEREALS = "https://web.archive.org/web/20251212010208/https://cropsresearch.org/seed-catalogue/cereals.php"
URL_CRI_ROOTS = "https://web.archive.org/web/20251212014303/https://cropsresearch.org/seed-catalogue/root_tuber.php"
URL_ETH_ALL = "https://web.archive.org/web/20260307052755/https://ethioseed.moa.gov.et/crop-varieties-all"

rows = []


def add(country, crop, name, syn, year, body, url):
    syn = [s.strip() for s in syn if s and s.strip() and re.search(r"[A-Za-z]", s)]
    seen = []
    for s in syn:
        if norm(s) != norm(name) and norm(s) not in [norm(x) for x in seen]:
            seen.append(s)
    rows.append(dict(country=country, crop=crop, variety_name=name.strip(),
                     synonyms=";".join(seen), release_year=str(year or "").strip(),
                     releasing_body=(body or "").strip(), source_url=url))


def norm(s):
    return re.sub(r"[\s\-_.]", "", s or "").lower()


# ---------------------------------------------------------------- Kenya (KEPHIS)
def kephis():
    import pdfplumber
    pdf = pdfplumber.open(os.path.join(SRC, "KEPHIS_National_Variety_List_April2023.pdf"))

    # Cassava: pages 19-20, ruled table, all rows detected by pdfplumber.
    for pn in (19, 20):
        for t in pdf.pages[pn - 1].extract_tables():
            for r in t:
                c = [re.sub(r"\s+", " ", (x or "")).strip() for x in r]
                m = re.match(r"^(\d+)\.\s*(.+)$", c[0])
                if not m:
                    continue
                yr = c[1] if re.fullmatch(r"(19|20)\d\d", c[1]) else ""
                add("Kenya", "cassava", m.group(2), [], yr, c[2], URL_KEPHIS)

    # Maize: pages 32-117. The first row on each page sits above the ruled
    # table, so rows are rebuilt from word positions using the table's
    # column edges. Columns: 0 variety name/code, 1 official release name,
    # 2 year of release in Kenya, 3 year of release in other countries,
    # 4 owner(s)/licensee.
    def edges_of(t):
        best = max(t.rows, key=lambda r: sum(c is not None for c in r.cells))
        cs = [c for c in best.cells if c]
        return [c[0] for c in cs] + [cs[-1][2]]

    recs = []
    for pn in range(32, 118):
        p = pdf.pages[pn - 1]
        tinfo = [(t.bbox, edges_of(t)) for t in p.find_tables()]
        ws = [w for w in p.extract_words() if w["top"] > 40 and w["bottom"] < p.height - 25]

        def E(w):
            yc = (w["top"] + w["bottom"]) / 2
            inside = [e for b, e in tinfo if b[1] - 2 <= yc <= b[3] + 2]
            if inside:
                return inside[0]
            return min(tinfo, key=lambda be: min(abs(yc - be[0][1]), abs(yc - be[0][3])))[1]

        cw = []
        for w in ws:
            e = E(w)
            xc = (w["x0"] + w["x1"]) / 2
            col = None
            for i in range(len(e) - 1):
                if e[i] - 3 <= xc < e[i + 1] + 3:
                    col = i
                    break
            if col is None:
                col = 0 if xc < e[0] else len(e) - 2
            cw.append(dict(top=w["top"], x0=w["x0"], x1=w["x1"], col=col, t=w["text"],
                           n=len(e) - 1, right=e[min(col + 1, len(e) - 1)]))
        starts = sorted(c["top"] for c in cw
                        if c["col"] == 0 and re.match(r"^\d+\s*\.", c["t"]) and c["x0"] < 60)
        for k, s in enumerate(starts):
            hi = starts[k + 1] - 2 if k + 1 < len(starts) else 1e9
            seg = [c for c in cw if s - 2 <= c["top"] < hi]
            cells, sp = [], []
            for ci in range(max(c["n"] for c in seg)):
                cs = sorted([c for c in seg if c["col"] == ci], key=lambda c: (round(c["top"]), c["x0"]))
                lines = []
                for c in cs:
                    if lines and abs(lines[-1][-1]["top"] - c["top"]) < 3:
                        lines[-1].append(c)
                    else:
                        lines.append([c])
                txt = ""
                spaced = " ".join(" ".join(c["t"] for c in l) for l in lines)
                for li, l in enumerate(lines):
                    part = " ".join(c["t"] for c in l)
                    if li == 0:
                        txt = part
                        continue
                    prev = lines[li - 1][-1]
                    full = prev["x1"] > prev["right"] - 9  # word wrapped at cell edge
                    if (full and re.search(r"[A-Za-z0-9]$", txt)) or txt.endswith("-"):
                        txt += part
                    else:
                        txt += " " + part
                cells.append(txt)
                sp.append(spaced)
            recs.append((cells, sp))

    # Word-wrap joins that the edge rule gets wrong, checked against the PDF.
    fix = {"Lagrotec h early": "Lagrotech early", "SC Duma41": "SC Duma 41", "SC Duma43": "SC Duma 43",
           "Ua Kayongo1": "Ua Kayongo 1", "Ua Kayongo2": "Ua Kayongo 2", "Ua Kayongo3": "Ua Kayongo 3",
           "SC Simba63": "SC Simba 63", "SC Simba65": "SC Simba 65", "SC Duma45": "SC Duma 45",
           "SC Duma47": "SC Duma 47", "SC Duma49": "SC Duma 49", "PAMUKA1": "PAMUKA 1", "PAMUKA2": "PAMUKA 2",
           "KH125-01SG": "KH125-01 SG", "KH125-02MDR": "KH125-02 MDR", "KH125-03SG": "KH125-03 SG",
           "KH125-04PhPR": "KH125-04 PhPR", "KH125-05PhPR": "KH125-05 PhPR", "KH125-06SBR": "KH125-06 SBR",
           "SC DUMA413": "SC DUMA 413", "SC Duma419": "SC Duma 419", "SC Simba649": "SC Simba 649",
           "KISHIN DO PLH 458": "KISHINDO PLH 458", "ETG M 401 FALC ON": "ETG M 401 FALCON",
           "KDH414-06(Ukam ez-2)": "KDH414-06(Ukamez-2)", "KDH414-07(Ukam ez-3)": "KDH414-07(Ukamez-3)",
           "MasenoEH11": "Maseno EH11", "MasenoEH10": "Maseno EH10", "MasenoEH12": "Maseno EH12",
           "MasenoEH14": "Maseno EH14", "KEMBU214": "KEMBU 214", "SC Tembo711": "SC Tembo 711"}

    def f(s):
        s = re.sub(r"\s+", " ", s).strip()
        return fix.get(s, s)

    def alias(name):
        m = re.search(r"\(([^)]*)\)?\s*$", name)
        m2 = re.search(r"[‘']([^’']+)[’']", name)
        out = []
        if m and not re.fullmatch(r"\d+", m.group(1)):
            out.append(m.group(1))
        if m2:
            out.append(m2.group(1))
        return out

    owner_fix = {"A ATF": "AATF", "AA TF": "AATF", "CIM MYT": "CIMMYT", "CIMM YT": "CIMMYT",
                 "KA RI": "KARI", "DS L": "DSL", "ZIMBABW E": "ZIMBABWE", "C YMMIT": "CYMMIT",
                 "A dvanta": "Advanta", "Internationa l": "International", "Developmen t": "Development",
                 "Crookham.c o.": "Crookham.co.", "Agrictural": "Agrictural"}

    def own(x):
        x = re.sub(r"\s+", " ", x).strip()
        for a, b in owner_fix.items():
            x = x.replace(a, b)
        return x

    for c, spc in recs:
        c += [""] * (5 - len(c))
        spc += [""] * (5 - len(spc))
        num = int(re.match(r"^(\d+)", c[0]).group(1))
        code = re.sub(r"^\d+\s*\.\s*", "", c[0])
        if num == 219:  # two numbered rows printed in one table row
            add("Kenya", "maize", "KH500-39A", ["MU01-016"], "2013", "KARI", URL_KEPHIS)
            add("Kenya", "maize", "KH500-40A", ["MU01-009"], "2013", "KARI", URL_KEPHIS)
            continue
        if num == 393:
            add("Kenya", "maize", "SY6250", ["SEG187RC"], "2021", "Syngenta E.A Ltd", URL_KEPHIS)
            add("Kenya", "maize", "SY5054", [], "2021", "Syngenta E.A Limited", URL_KEPHIS)
            continue
        kit = 293 <= num <= 299 or 395 <= num <= 408
        late = num >= 409
        if kit:
            # Crop/kit label in col 0, code in col 1, official name in col 2;
            # the only year sits under "Year of release in other countries".
            code, name, yr = f(c[1]), f(c[2]), ""
        elif late:
            # "Maize (... kit) (CODE)" in col 0, official name in col 1; year
            # printed under "Year of release in other countries" -> left blank.
            m = re.search(r"\(([^()]+)\)\s*$", code) or re.search(r"kit\)\s*(\S.*)$", code)
            code = m.group(1) if m else ""
            name, yr = f(c[1]), ""
        else:
            name = f(c[1]) or f(code)
            code = f(code)
            yr = c[2] if re.fullmatch(r"(19|20)\d\d", c[2].strip()) else ""
        if name == "Maseno Sukari":
            code = ""
        add("Kenya", "maize", name, [code] + alias(name), yr, own(spc[4]), URL_KEPHIS)


# ------------------------------------------- FAO West African Catalogue (2008)
# (variety, synonyms, genetic owner/source as printed, country, year registered)
# Year is filled only when the country column prints "Country (year)" for
# that country alone. Multi-country cells with one trailing year are left blank.
FAO_MAIZE = [
    ("2000 SYN EE-W", [], "IITA-WECAMAN", ["Nigeria"], ""),
    ("8321-18", ["OBA SUPER 1"], "IITA", ["Nigeria"], ""),
    ("8425-8", [], "IITA", ["Nigeria", "Ghana"], ""),
    ("85 TZSR-W", [], "IITA", ["Nigeria"], ""),
    ("8505-4", ["NEW KADUNA"], "IITA", ["Nigeria", "Ghana"], ""),
    ("8522-2", [], "IITA", ["Nigeria"], ""),
    ("8535-23", [], "IITA", ["Nigeria"], ""),
    ("8644-27", ["OBA SUPER 2"], "Premier Seed", ["Ghana", "Nigeria"], ""),
    ("8644-32", [], "IITA", ["Nigeria", "Ghana"], ""),
    ("8813-6", [], "IITA", ["Nigeria"], ""),
    ("8916-3", [], "IITA", ["Nigeria"], ""),
    ("9022-13", ["8322-13"], "IITA", ["Nigeria"], ""),
    ("9333-9B", [], "IITA", ["Nigeria"], ""),
    ("95 TZEE W1", [], "IITA, WECAMAN", ["Nigeria"], ""),
    ("95 TZEE-Y1", [], "IITA, WECAMAN", ["Nigeria"], ""),
    ("9711-5", [], "IITA", ["Nigeria"], ""),
    ("ABELECHI", [], "CRI, SARI", ["Ghana"], ""),
    ("ABUROTIA", [], "CRI, SARI", ["Ghana"], ""),
    ("ART-98", [], "IAR, IITA", ["Nigeria"], "2001"),
    ("CIDABA", [], "CRI, SARI", ["Ghana"], ""),
    ("DADABA", [], "CRI, SARI", ["Ghana"], ""),
    ("DMR ESRW", [], "IITA", ["Nigeria", "Ghana"], ""),
    ("DMR ESR-Y", ["NIELENI"], "IITA", ["Nigeria"], ""),
    ("DMR LSR W", ["DMR", "DMR CSRW"], "IITA", ["Nigeria"], ""),
    ("DMR-LSR-Y", [], "IITA", ["Nigeria"], "1985"),
    ("DOBIDI", [], "CRI, SARI", ["Ghana"], ""),
    ("DODZI", [], "CRI, SARI", ["Ghana"], ""),
    ("DORKE", [], "CRI, SARI", ["Ghana"], "1992"),
    ("EV 9043 DMR-SR", [], "IITA, CIMMYT, IAR", ["Nigeria"], "1985"),
    ("MAMABA", [], "CRI, SARI", ["Ghana"], ""),
    ("NARZH-1", [], "IITA", ["Nigeria"], "1984"),
    ("NARZH-2", [], "IITA", ["Nigeria"], "1984"),
    ("NARZO 23", [], "IITA", ["Nigeria"], "1982"),
    ("NARZO 26", [], "IITA", ["Nigeria"], "1984"),
    ("NARZO 27", [], "IITA", ["Nigeria"], "1984"),
    ("NARZO 28", [], "NCRI", ["Nigeria"], "1985"),
    ("NARZO 30", [], "IITA", ["Nigeria"], "1986"),
    ("OBA TANPA GH", [], "CRI", ["Ghana", "Nigeria"], ""),
    ("OKOMASA", [], "CRI, SARI", ["Ghana"], ""),
    ("PH-2", [], "Premier Seed", ["Nigeria"], "2001"),
    ("PH-3", [], "Premier Seed", ["Nigeria"], "2001"),
    ("PH-6", [], "Premier Seed", ["Nigeria"], "2001"),
    ("POOL 16 DT", [], "IITA-WECAMAN, CIMMYT", ["Nigeria", "Ghana"], ""),
    ("POP 61 QPM", [], "IITA", ["Nigeria"], ""),
    ("SAMMAZ 12", [], "IITA-WECAMAN", ["Nigeria"], "2001"),
    ("SAMMAZ 13", [], "IITA-WECAMAN, IAR", ["Nigeria"], "2001"),
    ("SUWAN I-SR", ["SOWAN 1.SR"], "CIMMYT, IITA", [("Nigeria", "1988"), ("Ghana", "")], None),
    ("SYN 4", [], "IITA", ["Nigeria"], ""),
    ("SYN-W STR", [], "IITA", ["Nigeria"], ""),
    ("SYN-Y STR", [], "IITA", ["Nigeria"], ""),
    ("TZBR Ecdana 3 C2", [], "IITA", ["Nigeria", "Ghana"], ""),
    ("TZE COMPOSITE 3", [], "IITA", ["Nigeria"], ""),
    ("TZE COMPOSITE 5", [], "IITA", ["Nigeria"], ""),
    ("TZEE-W SR BC5", ["TZCG-W SRBC5"], "IITA, WECAMAN", ["Ghana"], ""),
    ("TZEMSR- W", [], "IITA", ["Nigeria"], ""),
    ("TZESR-W x GUA 314", [], "IITA-WECAMAN", ["Nigeria"], ""),
    ("TZL COMPOSITE 1", ["Acr 97 TZL COMPOSITE 1-W", "TZL COMPOSITE"], "IITA", ["Nigeria"], ""),
    ("TZL COMPOSITE 3", ["TZE COMPOSITE 3"], "IITA", ["Nigeria", "Ghana"], ""),
    ("TZMSR-W", [], "IITA", ["Nigeria"], ""),
    ("TZUTSR-W", ["T2 ISTSR-W"], "IITA", ["Nigeria", "Ghana"], ""),
]
FAO_CASSAVA = [
    ("97/3982", [], "CRI", ["Ghana"], "2005"),
    ("97/4414", [], "CRI", ["Ghana"], "2005"),
    ("97/4489", [], "CRI", ["Ghana"], "2005"),
    ("97/4962", [], "CRI", ["Ghana"], "2005"),
    ("ABASA FITAA", [], "CRI", ["Ghana"], "1992"),
    ("GBLEMO DUADE", [], "IITA", [("Ghana", "1992"), ("Nigeria", "")], None),
    ("IFAD", [], "KNUST", ["Ghana"], "2001/2002"),
    ("KOMBO 2", [], "IITA", ["Nigeria"], ""),
    ("NC- SAVANNA", [], "IITA", ["Nigeria"], "1985"),
    ("NC101-OSHE", [], "IITA", ["Nigeria"], "1984"),
    ("NKABON", [], "KNUST", ["Ghana"], "2001/2002"),
    ("NR 41044", [], "NCRI", ["Nigeria"], "1986"),
    ("NR 8082", [], "NCRI", ["Nigeria"], "1986"),
    ("TEKBANKYE", [], "KNUST", ["Ghana"], "1997/1998"),
    ("TMS 30001", [], "IITA", ["Nigeria"], ""),
    ("TMS 30-555", [], "IITA", ["Nigeria"], ""),
    ("UCC 504", [], "CRI", ["Ghana"], ""),
    ("UCC 505", [], "UCC", ["Ghana"], "2005"),
]


def fao():
    for crop, table, url in (("maize", FAO_MAIZE, URL_FAO_MAIZE), ("cassava", FAO_CASSAVA, URL_FAO_CASSAVA)):
        for name, syn, owner, countries, yr in table:
            for c in countries:
                ctry, y = (c if isinstance(c, tuple) else (c, yr))
                add(ctry, crop, name, syn, y, owner, url)


# ------------------------------------------------------------------ Ghana
def ghana():
    # CRI 2019 national catalogue (archived pages): name, commodity, national
    # code, origin/source, applicant, ecology, pedigree/line, year of release,
    # year of registry.
    nonalias = re.compile(r"^(OPV|Hybrid|Single cross hybrid|Propriet\w+( material)?|Landraces?|Mutant)$", re.I)
    for fn, url in (("CRI_Ghana_Catalogue2019_cereals_wayback20251212.html", URL_CRI_CEREALS),
                    ("CRI_Ghana_Catalogue2019_root_tuber_wayback20251212.html", URL_CRI_ROOTS)):
        t = open(os.path.join(SRC, fn), encoding="utf-8", errors="replace").read()
        for r in re.findall(r"<tr[^>]*>(.*?)</tr>", t, flags=re.S):
            c = [re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", x))).strip()
                 for x in re.findall(r"<td[^>]*>(.*?)</td>", r, flags=re.S)]
            if len(c) < 9 or c[1] not in ("Maize", "Cassava"):
                continue
            ped = c[6]
            syn = []
            if ped and not nonalias.match(ped) and not re.search(r"[xX]\s|\sx|X\(|Selection", ped) \
                    and len(ped) <= 25 and not (c[1] == "Maize" and "/" in ped):
                syn = [re.sub(r"\s*/\s*", "/", ped) if c[1] == "Cassava" and not ped.startswith("GAEC") else ped]
            yr = c[7] if re.fullmatch(r"(19|20)\d\d", c[7]) else ""
            add("Ghana", c[1].lower(), c[0], syn, yr, c[4], url)

    # CSIR booklet (PDF, archived): variety names only, no year, no body.
    import subprocess
    txt = subprocess.run(["pdftotext", "-layout",
                          os.path.join(SRC, "CSIR_Crop_Varieties_Released_Registered_Ghana_wayback20260515.pdf"), "-"],
                         capture_output=True, text=True).stdout.splitlines()
    sect = None
    for l in txt:
        if l.startswith("CASSAVA Manihot"):
            sect = "cassava"
        elif re.match(r"^[A-Z][A-Z ]+ [A-Z][a-z]", l) and not l.startswith("CASSAVA") and not l.startswith("MAIZE"):
            sect = None
        if l.startswith("MAIZE Zea"):
            sect = "maize"
        m = re.match(r"^\s*Name of Variety\s*[:\-–]\s*(?:CRI -\s+)?(.+?)\s*:?\s*$", l)
        if sect and m:
            nm = re.sub(r"\s*[-–]\s*", "-", re.sub(r"\s+", " ", m.group(1))).strip()
            add("Ghana", sect, nm, [], "", "", URL_CSIR_PDF)


# --------------------------------------------------------------- Ethiopia
def ethiopia():
    t = open(os.path.join(SRC, "EthioSeed_crop_varieties_all_wayback20260307.html"), encoding="utf-8", errors="ignore").read()
    det_ts = {}
    for l in open(os.path.join(SRC, "ethioseed_details", "snapshots.tsv")):
        vid, ts = l.split()
        det_ts[vid] = ts

    def field(s, label):
        m = re.search(r"\n" + re.escape(label) + r"\s*\n(.*?)\n", s)
        return m.group(1).strip() if m else None

    def year(s):
        m = re.search(r"(\d{4})\s*$", s or "")
        return m.group(1) if m else ""

    def strip_prefix(s):
        s = re.sub(r"^(Maize parental line|Maize|maize|Cassava \(Manihot esculenta\)|Cassava)\s*-?\s*", "", s)
        return s.lstrip(":").strip()

    def is_alias(p):
        return not re.search(r"/|\sx\s|parent|CML|Pool|Pop |White|Yellow|,|^OPV$", p, re.I) \
            and not re.search(r"\d\s*[xX]\s*[A-Za-z]|[A-Za-z]\s+[xX]\s*[A-Za-z0-9]", p)

    def split_name(n):
        """Strip trailing parentheticals (alias or pedigree); return base, aliases."""
        n = n.rstrip(":").strip()
        aliases = []
        while True:
            m = re.match(r"^(.*?\S)\s*:?\s*\(([^()]*(?:\([^()]*\)[^()]*)*)\)?\s*$", n)
            if not m or not m.group(1).strip() or n.endswith("…"):
                break
            inner = m.group(2).strip()
            if is_alias(inner):
                aliases.append(inner)
            n = m.group(1).rstrip(":").strip()
        return n, aliases

    for r in re.findall(r"<tr[^>]*>(.*?)</tr>", t, flags=re.S):
        c = [html.unescape(re.sub(r"<[^>]+>", "", x)).strip() for x in re.findall(r"<td[^>]*>(.*?)</td>", r, flags=re.S)]
        if len(c) < 6 or c[0] not in ("Maize", "Cassava"):
            continue
        vid = re.search(r"details/(\d+)", r).group(1)
        common, yr_txt, maint = c[2], c[3], c[4]
        url = URL_ETH_ALL
        reg = None
        fp = os.path.join(SRC, "ethioseed_details", f"ethioseed_variety_{vid}.html")
        if os.path.exists(fp):
            d = open(fp, encoding="utf-8", errors="ignore").read()
            d = re.sub(r"<script.*?</script>|<style.*?</style>", "", d, flags=re.S)
            s = html.unescape(re.sub(r"<[^>]+>", "\n", d))
            s = re.sub(r"[ \t]+", " ", s)
            s = re.sub(r"\n\s*\n+", "\n", s)
            common = field(s, "Common Name") or common
            reg = field(s, "Registered Variety Name")
            yr_txt = field(s, "Year of Release") or yr_txt
            maint = field(s, "Breeder Seed Maintainer") or maint
            url = f"https://web.archive.org/web/{det_ts[vid]}/https://ethioseed.moa.gov.et/seed-variety-details/{vid}/"
        name = strip_prefix(common)
        if name.endswith("…") and "(" in name and ")" not in name.split("(")[-1]:
            name = name.split(" (")[0].split("(")[0].strip()
        name, syn = split_name(name)
        if reg and reg not in ("None",):
            reg = strip_prefix(reg)
            mid = re.match(r"^(.*?)\s*\(([^()]*)\)\s*\S", reg)
            if mid:  # e.g. "MH141 (WE7210) CML539/WMB0001//WMA20027"
                r2, ra = mid.group(1), ([mid.group(2)] if is_alias(mid.group(2)) else [])
            else:
                r2, ra = split_name(reg)
            r2 = re.sub(r"\s+Hybrid$", "", r2, flags=re.I)
            # registered name only counts as an alias when it is a different name
            nh = lambda z: norm(re.sub(r"\bhybrid\b", "", z, flags=re.I))
            if nh(r2) != nh(name) and not norm(r2).startswith(norm(name) + "("):
                syn.append(r2)
            syn += ra
        maint = "" if (not maint or maint in ("None", "-") or not re.search(r"[A-Za-z]", maint)) else maint
        add("Ethiopia", c[0].lower(), name, syn, year(yr_txt), maint, url)


kephis()
fao()
ghana()
ethiopia()

# Drop exact duplicates within the same source document.
out, seen = [], set()
for r in rows:
    k = tuple(r[c] for c in COLS)
    if k in seen:
        continue
    seen.add(k)
    out.append(r)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=COLS, quoting=csv.QUOTE_MINIMAL)
    w.writeheader()
    w.writerows(out)
print(json.dumps({"rows_before_dedup": len(rows), "rows_written": len(out)}))
