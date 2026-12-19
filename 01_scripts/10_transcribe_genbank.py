#!/usr/bin/env python3
"""
10_transcribe_genbank.py

Verbatim transcription of GenBank records into a spreadsheet. No interpretation.

Design rule: every cell holds the characters that appear on the NCBI record page for
that field. Nothing is capitalised, re-cased, re-punctuated, prefixed or suffixed.
Specifically, and unlike the earlier Biopython version of this script:
  - DEFINITION keeps its trailing period
  - KEYWORDS keeps its trailing period, and keeps a bare "." when that is all there is
  - db_xref keeps the "taxon:" prefix
  - DBLINK entries keep the space after the colon, e.g. "BioProject: PRJNA1077787"
  - the ORGANISM lineage keeps its trailing period
  - a valueless qualifier is written as it is printed, e.g. "/environmental_sample"

Where GenBank wraps one logical value over several indented lines, the lines are
rejoined with a single space, because a spreadsheet cell is one line. That is the only
transformation applied to any value.

Source qualifier columns are discovered from the data: every qualifier that appears in
any record's source feature gets a column, so no field present on any page is dropped.

LOCUS length is read from the esummary JSON, because this flatfile was fetched as a
1-base region and its LOCUS line therefore reports 1 bp. Every other field is read from
the flatfile text.

Usage:
  python 10_transcribe_genbank.py <headers.gb> <esummary_dir> <out_dir>
"""

import sys, os, re, csv, json, glob, datetime

if len(sys.argv) != 4:
    sys.exit("usage: python 10_transcribe_genbank.py <headers.gb> <esummary_dir> <out_dir>")
GB_PATH, ESUM_DIR, OUT_DIR = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT_DIR, exist_ok=True)

# ---------------------------------------------------------------- split into records
text = open(GB_PATH, encoding="utf-8", errors="strict").read()
blocks = [b for b in re.split(r"^//\s*$", text, flags=re.M) if "LOCUS" in b]
print("records in flatfile: %d" % len(blocks))

# ---------------------------------------------------------------- top-level fields
# A GenBank top-level field starts in column 1; its continuation lines are indented.
# Sub-fields of REFERENCE (AUTHORS, TITLE, JOURNAL, PUBMED) start in column 3.
TOP = re.compile(r"^([A-Z][A-Z0-9_' ]*?)\s{2,}(.*)$")

def top_fields(block):
    """Return {FIELD: verbatim value with wrapped lines rejoined by one space}."""
    out, cur = {}, None
    for line in block.splitlines():
        if not line.strip():
            continue
        if line[0] != " ":
            m = TOP.match(line)
            if m:
                cur = m.group(1).strip()
                out.setdefault(cur, []).append(m.group(2).rstrip())
            else:                      # a field with no value on its own line
                cur = line.strip()
                out.setdefault(cur, []).append("")
        elif cur is not None and line.startswith(" " * 12):
            out[cur].append(line.strip())
        else:
            cur = None                 # indented sub-field such as "  ORGANISM"
    return {k: " ".join(p for p in v if p != "").strip() for k, v in out.items()}

def ref_sub(ref_text, name):
    """Value of a reference sub-field.

    GenBank indents AUTHORS, TITLE, JOURNAL, REMARK and CONSRTM by two spaces but
    PUBMED by three, so the pattern allows two or three. Continuation lines are
    indented 12 spaces and are rejoined with a single space.
    """
    m = re.search(r"^ {2,3}%s\s+(.*(?:\n {12,}.*)*)" % re.escape(name), ref_text, re.M)
    if not m:
        return ""
    return " ".join(l.strip() for l in m.group(1).splitlines()).strip()

def references(block):
    """Every REFERENCE block of a record, in page order, verbatim."""
    parts = re.split(r"^(?=REFERENCE   )", block, flags=re.M)[1:]
    out = []
    for i, raw in enumerate(parts, 1):
        raw = re.split(r"^(?=COMMENT |FEATURES |ORIGIN|CONTIG)", raw, flags=re.M)[0]
        out.append({
            "reference_number": str(i),
            "authors":          ref_sub(raw, "AUTHORS"),
            "consrtm":          ref_sub(raw, "CONSRTM"),
            "title":            ref_sub(raw, "TITLE"),
            "journal":          ref_sub(raw, "JOURNAL"),
            "pubmed":           ref_sub(raw, "PUBMED"),
            "remark":           ref_sub(raw, "REMARK"),
        })
    return out

def organism_lineage(block):
    """ORGANISM is one line; the indented lines beneath it are the lineage."""
    m = re.search(r"^  ORGANISM  (.*)((?:\n {12,}.*)*)", block, re.M)
    if not m:
        return "", ""
    name = m.group(1).strip()
    lineage = " ".join(l.strip() for l in m.group(2).splitlines() if l.strip())
    return name, lineage

def source_blocks(block):
    """Every source feature in the record, in page order.

    A record can carry more than one source feature. AY526355 is one: source 1 is the
    cloning vector and source 2 is the Sindbis insert. Reading only the first would
    silently drop the second, so all of them are returned.
    """
    return re.findall(r"^     source {10,}.*?(?=^     \S|^ORIGIN|^CONTIG|\Z)",
                      block, re.M | re.S)

QUAL = re.compile(r'/([A-Za-z_0-9]+)(?:="((?:[^"]|"")*)"|=([^\n]*)|)(?=\s*\n|\s*$)')

def quals_of(sb):
    """{qualifier: verbatim value} for one source feature.

    A valueless qualifier such as /focus maps to the literal '/focus', which is how it
    is printed on the page.
    """
    if not sb:
        return {}
    body = sb.split("\n", 1)[1] if "\n" in sb else ""
    # rejoin wrapped qualifier values: a continuation line does not start with '/'
    joined, acc = [], ""
    for line in body.splitlines():
        s = line.strip()
        if s.startswith("/"):
            if acc:
                joined.append(acc)
            acc = s
        elif acc:
            acc += " " + s
    if acc:
        joined.append(acc)
    out = {}
    for item in joined:
        m = re.match(r'/([A-Za-z_0-9]+)(?:="(.*)"|=(.*))?$', item, re.S)
        if not m:
            continue
        name = m.group(1)
        if m.group(2) is not None:
            val = m.group(2)
        elif m.group(3) is not None:
            val = m.group(3)
        else:
            val = "/" + name                 # valueless flag, printed as-is
        out.setdefault(name, re.sub(r"\s+", " ", val).strip())
    return out

def source_location(sb):
    m = re.match(r"^     source {10,}(\S+)", sb)
    return m.group(1) if m else ""

# ---------------------------------------------------------------- esummary lengths
slen = {}
for p in sorted(glob.glob(os.path.join(ESUM_DIR, "esummary_*.json"))):
    res = json.load(open(p)).get("result", {})
    for uid in res.get("uids", []):
        rec = res.get(uid, {})
        cap = (rec.get("caption") or "").strip()
        if cap:
            slen[cap] = str(rec.get("slen", ""))
print("esummary lengths loaded: %d" % len(slen))

# ---------------------------------------------------------------- parse every record
LOCUS_RE = re.compile(
    r"^LOCUS\s+(?P<name>\S+)\s+(?P<len>\d+)\s+bp\s+(?P<mol>\S+)\s+"
    r"(?P<topo>\S+)\s+(?P<div>\S+)\s+(?P<date>\S+)\s*$", re.M)

recs, qual_names, problems = [], set(), []

for b in blocks:
    tf = top_fields(b)
    lm = LOCUS_RE.search(b)
    if not lm:
        problems.append("no parsable LOCUS line in a record block")
        continue

    acc_full = tf.get("ACCESSION", "")
    accession = acc_full.split()[0] if acc_full else ""
    org, lineage = organism_lineage(b)
    sbs = source_blocks(b)
    sq = [quals_of(sb) for sb in sbs]
    q = sq[0] if sq else {}
    for d in sq:
        qual_names.update(d)
    refs = references(b)

    length = slen.get(accession, "")
    if length == "":
        problems.append("%s: no esummary length" % accession)

    r = {
        "accession":        accession,
        "version":          tf.get("VERSION", ""),
        "locus_name":       lm.group("name"),
        "length_bp":        length,
        "molecule_type":    lm.group("mol"),
        "topology":         lm.group("topo"),
        "division":         lm.group("div"),
        "locus_date":       lm.group("date"),
        "definition":       tf.get("DEFINITION", ""),
        "dblink":           tf.get("DBLINK", ""),
        "keywords":         tf.get("KEYWORDS", ""),
        "source":           tf.get("SOURCE", ""),
        "organism":         org,
        "organism_lineage": lineage,
        "comment":          tf.get("COMMENT", ""),
        "reference_count":  str(len(refs)),
        "ref1_authors":     refs[0]["authors"] if refs else "",
        "ref1_consrtm":     refs[0]["consrtm"] if refs else "",
        "ref1_title":       refs[0]["title"]   if refs else "",
        "ref1_journal":     refs[0]["journal"] if refs else "",
        "ref1_pubmed":      refs[0]["pubmed"]  if refs else "",
        "ref1_remark":      refs[0]["remark"]  if refs else "",
        "source_feature_count": str(len(sbs)),
        "_quals":           q,
        "_refs":            refs,
        "_sources":         [{"source_number": str(i),
                              "location": source_location(sb),
                              "quals": qq}
                             for i, (sb, qq) in enumerate(zip(sbs, sq), 1)],
    }
    recs.append(r)

print("records parsed: %d" % len(recs))
print("source qualifiers found: %s" % ", ".join(sorted(qual_names)))

HEADER_COLS = ["accession", "version", "locus_name", "length_bp", "molecule_type",
               "topology", "division", "locus_date", "definition", "dblink",
               "keywords", "source", "organism", "organism_lineage", "comment",
               "reference_count", "ref1_authors", "ref1_consrtm", "ref1_title",
               "ref1_journal", "ref1_pubmed", "ref1_remark", "source_feature_count"]
QUAL_COLS = ["qual_" + n for n in sorted(qual_names)]
COLUMNS = HEADER_COLS + QUAL_COLS

rows = []
for r in recs:
    row = {c: r.get(c, "") for c in HEADER_COLS}
    for n in sorted(qual_names):
        row["qual_" + n] = r["_quals"].get(n, "")
    rows.append(row)

# ---------------------------------------------------------------- integrity
accs = [r["accession"] for r in rows]
dupes = sorted({a for a in accs if accs.count(a) > 1})
if dupes:
    problems.append("duplicate accessions: %s" % dupes)
for r in rows:
    if not r["accession"]:
        problems.append("blank accession for locus %s" % r["locus_name"])
    if not r["version"]:
        problems.append("%s: blank version" % r["accession"])
missing = sorted(set(slen) - set(accs))
if missing:
    problems.append("in esummary but not in the flatfile: %s" % missing[:10])

# ---------------------------------------------------------------- write, unformatted
stamp = datetime.date.today().strftime("%Y%m%d")
csv_path = os.path.join(OUT_DIR, "sindbis_genbank_verbatim_%s.csv" % stamp)
with open(csv_path, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=COLUMNS)
    w.writeheader(); w.writerows(rows)
print("wrote", csv_path)

xlsx_path = os.path.join(OUT_DIR, "sindbis_genbank_verbatim_%s.xlsx" % stamp)
import openpyxl
from openpyxl.styles import Font
wb = openpyxl.Workbook()

def add_sheet(wb, title, cols, data, first=False):
    ws = wb.active if first else wb.create_sheet()
    ws.title = title[:31]
    ws.append(cols)
    for row in data:
        # every value written as text, so nothing is coerced into a date or a number
        ws.append([str(row.get(c, "")) for c in cols])
    for cell in ws[1]:
        cell.font = Font(bold=False)      # explicitly not bold
    return ws

add_sheet(wb, "records", COLUMNS, rows, first=True)

# reference_line is deliberately omitted: it reads "(bases 1 to 1)" because this
# flatfile was fetched as a 1-base region, so it describes the fetch, not the record.
REF_COLS = ["accession", "reference_number", "authors",
            "consrtm", "title", "journal", "pubmed", "remark"]
ref_rows = []
for r in recs:
    for rf in r["_refs"]:
        row = {"accession": r["accession"]}
        row.update(rf)
        ref_rows.append(row)
add_sheet(wb, "references", REF_COLS, ref_rows)

# location is omitted for the same reason as reference_line: a 1-base region fetch
# prints "1" or ">1" rather than the record's real span.
SRC_COLS = ["accession", "source_number"] + ["qual_" + n for n in sorted(qual_names)]
src_rows = []
for r in recs:
    for sf in r["_sources"]:
        row = {"accession": r["accession"], "source_number": sf["source_number"]}
        for n in sorted(qual_names):
            row["qual_" + n] = sf["quals"].get(n, "")
        src_rows.append(row)
add_sheet(wb, "source_features", SRC_COLS, src_rows)
with open(os.path.join(OUT_DIR, "sindbis_genbank_source_features_%s.csv" % stamp),
          "w", newline="", encoding="utf-8") as fh:
    w3 = csv.DictWriter(fh, fieldnames=SRC_COLS)
    w3.writeheader(); w3.writerows(src_rows)
print("source-feature rows: %d" % len(src_rows))
with open(os.path.join(OUT_DIR, "sindbis_genbank_references_%s.csv" % stamp),
          "w", newline="", encoding="utf-8") as fh:
    w2 = csv.DictWriter(fh, fieldnames=REF_COLS)
    w2.writeheader(); w2.writerows(ref_rows)
print("reference rows: %d" % len(ref_rows))
for col in COLUMNS:
    if col == "accession":
        continue
    add_sheet(wb, col, ["accession", col], rows)
wb.save(xlsx_path)
print("wrote", xlsx_path)

print("\n--- non-empty cells per column (of %d) ---" % len(rows))
for c in COLUMNS:
    print("  %-28s %4d" % (c, sum(1 for r in rows if r[c] != "")))
print("\n--- problems ---")
print("\n".join("  " + p for p in problems) if problems else "  none")
