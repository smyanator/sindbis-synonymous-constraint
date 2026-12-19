#!/usr/bin/env python3
"""
08_build_metadata_sheet.py

Builds a full metadata spreadsheet for every Sindbis virus nuccore record.

Inputs (both already in 00_raw_data/):
  sindbis_gb_headers_20261023.gb   GenBank flatfile for all records (1-bp region fetch:
                                   every field is complete EXCEPT sequence length)
  esummary_*.json                  Entrez esummary records, which carry the true length
                                   (slen), completeness, and the create/update dates

Output (written to 03_results/):
  sindbis_metadata_full_<DATE>.xlsx   main sheet "records" = one row per record,
                                      plus one lookup tab per field
  sindbis_metadata_full_<DATE>.csv    same main table as CSV

Usage:
  python 08_build_metadata_sheet.py ../00_raw_data/sindbis_gb_headers_20261023.gb \
         ../00_raw_data ../03_results
"""

import sys, os, json, glob, csv, datetime
from Bio import SeqIO

if len(sys.argv) != 4:
    sys.exit("usage: python 08_build_metadata_sheet.py <headers.gb> <esummary_dir> <out_dir>")

GB_PATH, ESUM_DIR, OUT_DIR = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT_DIR, exist_ok=True)

# ---------------------------------------------------------------- esummary
# One dict per accession, keyed on the bare accession (esummary calls it "caption").
# This is where the TRUE sequence length comes from; the .gb file says 1 bp because
# the fetch asked for a 1-base region.
esum = {}
for path in sorted(glob.glob(os.path.join(ESUM_DIR, "esummary_*.json"))):
    with open(path) as fh:
        blob = json.load(fh)
    result = blob.get("result", {})
    for uid in result.get("uids", []):
        rec = result.get(uid, {})
        cap = (rec.get("caption") or "").strip()
        if cap:
            esum[cap] = rec
print("esummary records loaded: %d" % len(esum))

def subtype_pairs(rec):
    """esummary packs the source qualifiers as two parallel pipe-delimited strings."""
    keys = (rec.get("subtype") or "").split("|")
    vals = (rec.get("subname") or "").split("|")
    return {k.strip(): v.strip() for k, v in zip(keys, vals) if k.strip()}

# ---------------------------------------------------------------- GenBank
# Every column we want, in the order it appears in the sheet.
COLUMNS = [
    "accession", "version", "locus_name", "length_bp", "molecule_type", "topology",
    "division", "gb_date", "definition", "keywords", "dblink", "source", "organism",
    "taxid", "taxonomy_lineage", "strain", "isolate", "host", "lab_host",
    "geo_loc_name", "collection_date", "collected_by", "isolation_source", "note",
    "genotype", "serotype", "clone", "segment", "mol_type_qualifier",
    "completeness", "sourcedb", "biomol", "tech", "bioproject", "biosample",
    "create_date", "update_date", "n_references", "first_ref_title",
    "first_ref_journal", "first_ref_pubmed", "first_ref_authors",
    "submission_journal", "assembly_method", "sequencing_technology",
    "esummary_title", "esummary_strain", "comment", "n_features", "feature_keys",
]

def q(feat, name):
    """First value of a source-feature qualifier, or empty string."""
    v = feat.qualifiers.get(name)
    return v[0].strip() if v else ""

def struct_comment(ann, label):
    """Read one key out of the ##Assembly-Data## block.

    Biopython does NOT put this in annotations['comment']. It parses the
    ##...START##/##...END## block into annotations['structured_comment'], a dict of
    dicts keyed by block name, e.g.
      {'Assembly-Data': {'Assembly Method': 'Minimap2 ...',
                         'Sequencing Technology': 'MinION ...'}}
    So we walk every block and return the first matching key.
    """
    sc = ann.get("structured_comment") or {}
    for block in sc.values():
        if label in block:
            return str(block[label]).strip()
    return ""

rows, problems = [], []

for rec in SeqIO.parse(GB_PATH, "genbank"):
    ann = rec.annotations

    # ACCESSION comes back as "PZ135775 REGION: 1" from a region fetch, so take the
    # first token only.
    acc_list = ann.get("accessions") or []
    accession = (acc_list[0].strip() if acc_list else rec.name.strip())
    accession = accession.split()[0] if accession else ""

    es = esum.get(accession, {})
    pairs = subtype_pairs(es)

    # The source feature holds the biological metadata (strain, host, place, date).
    src = next((f for f in rec.features if f.type == "source"), None)

    # DBLINK, e.g. ['BioProject:PRJNA123', 'BioSample:SAMN456']
    dbx = list(rec.dbxrefs or [])
    bioproject = next((x.split(":", 1)[1] for x in dbx if x.startswith("BioProject")), "")
    biosample  = next((x.split(":", 1)[1] for x in dbx if x.startswith("BioSample")), "")

    refs = ann.get("references") or []
    r0 = refs[0] if refs else None
    submission = next((r.journal for r in refs
                       if (r.title or "").strip().lower() == "direct submission"), "")

    free_comment = ann.get("comment", "")

    # True length: esummary first, and flag it if esummary has no row for this record.
    slen = es.get("slen")
    if slen in (None, ""):
        problems.append("%s: no esummary slen, length left blank" % accession)
        length = ""
    else:
        length = int(slen)

    row = {
        "accession":            accession,
        "version":              rec.id.strip(),
        "locus_name":           rec.name.strip(),
        "length_bp":            length,
        "molecule_type":        ann.get("molecule_type", ""),
        "topology":             ann.get("topology", ""),
        "division":             ann.get("data_file_division", ""),
        "gb_date":              ann.get("date", ""),
        "definition":           (rec.description or "").strip(),
        "keywords":             "; ".join(k for k in (ann.get("keywords") or []) if k and k != "."),
        "dblink":               "; ".join(dbx),
        "source":               ann.get("source", ""),
        "organism":             ann.get("organism", ""),
        "taxid":                (q(src, "db_xref").replace("taxon:", "") if src else "") or es.get("taxid", ""),
        "taxonomy_lineage":     "; ".join(ann.get("taxonomy") or []),
        "strain":               q(src, "strain") if src else "",
        "isolate":              q(src, "isolate") if src else "",
        "host":                 q(src, "host") if src else "",
        "lab_host":             q(src, "lab_host") if src else "",
        "geo_loc_name":         (q(src, "geo_loc_name") or q(src, "country")) if src else "",
        "collection_date":      q(src, "collection_date") if src else "",
        "collected_by":         q(src, "collected_by") if src else "",
        "isolation_source":     q(src, "isolation_source") if src else "",
        "note":                 q(src, "note") if src else "",
        "genotype":             q(src, "genotype") if src else "",
        "serotype":             q(src, "serotype") if src else "",
        "clone":                q(src, "clone") if src else "",
        "segment":              q(src, "segment") if src else "",
        "mol_type_qualifier":   q(src, "mol_type") if src else "",
        "completeness":         es.get("completeness", ""),
        "sourcedb":             es.get("sourcedb", ""),
        "biomol":               es.get("biomol", ""),
        "tech":                 es.get("tech", ""),
        "bioproject":           bioproject,
        "biosample":            biosample,
        "create_date":          es.get("createdate", ""),
        "update_date":          es.get("updatedate", ""),
        "n_references":         len(refs),
        "first_ref_title":      (r0.title or "").strip() if r0 else "",
        "first_ref_journal":    (r0.journal or "").strip() if r0 else "",
        "first_ref_pubmed":     (r0.pubmed_id or "").strip() if r0 else "",
        "first_ref_authors":    (r0.authors or "").strip() if r0 else "",
        "submission_journal":   submission,
        "assembly_method":      struct_comment(ann, "Assembly Method"),
        "sequencing_technology": struct_comment(ann, "Sequencing Technology"),
        "esummary_title":       es.get("title", ""),
        "esummary_strain":      es.get("strain", "") or pairs.get("strain", ""),
        "comment":              free_comment.strip(),
        "n_features":           len(rec.features),
        "feature_keys":         "; ".join(sorted({f.type for f in rec.features})),
    }
    rows.append(row)

print("GenBank records parsed: %d" % len(rows))

# ---------------------------------------------------------------- integrity checks
accs = [r["accession"] for r in rows]
dupes = {a for a in accs if accs.count(a) > 1}
if dupes:
    problems.append("duplicate accessions: %s" % sorted(dupes))
missing_in_gb = sorted(set(esum) - set(accs))
if missing_in_gb:
    problems.append("in esummary but not in the .gb file: %s" % missing_in_gb[:10])
for r in rows:
    if not r["accession"] or not r["version"]:
        problems.append("%s: blank accession or version" % r["locus_name"])
    if r["length_bp"] == 1:
        problems.append("%s: length still 1 bp, esummary did not override" % r["accession"])

# ---------------------------------------------------------------- write
stamp = datetime.date.today().strftime("%Y%m%d")
csv_path = os.path.join(OUT_DIR, "sindbis_metadata_full_%s.csv" % stamp)
with open(csv_path, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=COLUMNS)
    w.writeheader()
    w.writerows(rows)
print("wrote", csv_path)

xlsx_path = os.path.join(OUT_DIR, "sindbis_metadata_full_%s.xlsx" % stamp)
try:
    import pandas as pd
    df = pd.DataFrame(rows, columns=COLUMNS)
    with pd.ExcelWriter(xlsx_path, engine="openpyxl") as xl:
        # Main sheet: one row per record. This is the one to actually use.
        df.to_excel(xl, sheet_name="records", index=False)
        # Per-field lookup tabs, as requested: accession + that one field.
        for col in COLUMNS:
            if col == "accession":
                continue
            tab = col[:31]                      # Excel caps sheet names at 31 chars
            df[["accession", col]].to_excel(xl, sheet_name=tab, index=False)
    print("wrote", xlsx_path)
except ImportError as e:
    print("xlsx skipped (%s). CSV is complete. Fix with: pip install openpyxl pandas" % e)

# ---------------------------------------------------------------- report
print("\n--- field coverage (non-empty cells out of %d) ---" % len(rows))
for col in COLUMNS:
    n = sum(1 for r in rows if str(r[col]).strip() not in ("", "0"))
    print("  %-24s %4d" % (col, n))

print("\n--- problems ---")
if problems:
    for p in problems:
        print("  " + p)
else:
    print("  none")
