#!/usr/bin/env python3
"""
09_verify_metadata_sheet.py

Independent check of the sheet built by 08_build_metadata_sheet.py.

It does NOT use Biopython. It splits the raw GenBank flatfile on "//" and re-extracts
each field with plain text parsing, then compares against the CSV cell by cell. Two
different parsers agreeing is evidence; one parser agreeing with itself is not.

Also checks every length against the esummary JSON, independently of the build script.

Usage:
  python 09_verify_metadata_sheet.py ../00_raw_data/sindbis_gb_headers_20261023.gb \
         ../00_raw_data ../03_results/sindbis_metadata_full_20261023.csv
"""
import sys, os, re, csv, json, glob, random

GB, ESUM_DIR, CSV_PATH = sys.argv[1], sys.argv[2], sys.argv[3]

# ---- independent GenBank text parse -------------------------------------------
blocks = [b for b in open(GB).read().split("\n//\n") if "LOCUS" in b]
print("blocks found in flatfile: %d" % len(blocks))

def field(block, tag):
    """Grab a top-level GenBank field, joining its continuation lines."""
    out, grabbing = [], False
    for line in block.splitlines():
        if line.startswith(tag + " ") or line == tag:
            out.append(line[len(tag):].strip()); grabbing = True
        elif grabbing:
            if line[:1] == " " and not re.match(r"^\s{0,2}[A-Z]", line[:12]):
                out.append(line.strip())
            elif line[:1] == " " and line[:12].strip() == "":
                out.append(line.strip())
            else:
                break
    return " ".join(out).strip()

def qual(block, name):
    """First /name="value" in the source feature, handling wrapped values."""
    m = re.search(r'/%s="([^"]*)"' % re.escape(name), block, re.S)
    if not m:
        return ""
    return re.sub(r"\s+", " ", m.group(1)).strip()

parsed = {}
for b in blocks:
    # The concatenated efetch responses leave blank lines, so the LOCUS line is not
    # reliably the first line of the block. Search for it instead of assuming position.
    lm = re.search(r"^LOCUS\s+(\S+)\s+(\d+)\s+bp\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$",
                   b, re.M)
    acc_line = field(b, "ACCESSION")
    acc = acc_line.split()[0] if acc_line else ""
    parsed[acc] = {
        "locus_name":      lm.group(1) if lm else "",
        "molecule_type":   lm.group(3) if lm else "",
        "topology":        lm.group(4) if lm else "",
        "division":        lm.group(5) if lm else "",
        "gb_date":         lm.group(6) if lm else "",
        "version":         field(b, "VERSION"),
        "definition":      field(b, "DEFINITION").rstrip("."),
        # ORGANISM is one line; the indented lines under it are the taxonomy lineage,
        # which belongs to a different column, so match the single line only.
        "organism":        (re.search(r"^  ORGANISM  (.+)$", b, re.M).group(1).strip()
                            if re.search(r"^  ORGANISM  (.+)$", b, re.M) else ""),
        "source":          field(b, "SOURCE"),
        "strain":          qual(b, "strain"),
        "isolate":         qual(b, "isolate"),
        "host":            qual(b, "host"),
        "geo_loc_name":    qual(b, "geo_loc_name") or qual(b, "country"),
        "collection_date": qual(b, "collection_date"),
        "isolation_source": qual(b, "isolation_source"),
        "mol_type_qualifier": qual(b, "mol_type"),
        "taxid":           qual(b, "db_xref").replace("taxon:", ""),
    }

# ---- independent esummary length table ----------------------------------------
slen = {}
for p in sorted(glob.glob(os.path.join(ESUM_DIR, "esummary_*.json"))):
    r = json.load(open(p)).get("result", {})
    for uid in r.get("uids", []):
        rec = r.get(uid, {})
        if rec.get("caption"):
            slen[rec["caption"].strip()] = str(rec.get("slen", ""))

# ---- compare -------------------------------------------------------------------
sheet = {r["accession"]: r for r in csv.DictReader(open(CSV_PATH))}
print("rows in CSV: %d" % len(sheet))

errors, checked = [], 0
if set(sheet) != set(parsed):
    errors.append("accession sets differ: only-in-CSV=%s only-in-flatfile=%s"
                  % (sorted(set(sheet)-set(parsed))[:5], sorted(set(parsed)-set(sheet))[:5]))

# every record: accession, version, length
for acc, row in sheet.items():
    if row["length_bp"] != slen.get(acc, ""):
        errors.append("%s length_bp=%r but esummary slen=%r" % (acc, row["length_bp"], slen.get(acc)))
    ref = parsed.get(acc, {})
    if ref and row["version"] != ref["version"]:
        errors.append("%s version=%r vs flatfile %r" % (acc, row["version"], ref["version"]))
    checked += 1

# random sample: every text field, full compare
FIELDS = ["locus_name","molecule_type","topology","division","gb_date","definition",
          "organism","source","strain","isolate","host","geo_loc_name",
          "collection_date","isolation_source","mol_type_qualifier","taxid"]
random.seed(7)
sample = random.sample(sorted(sheet), 60)
cells = 0
for acc in sample:
    row, ref = sheet[acc], parsed[acc]
    for f in FIELDS:
        a = re.sub(r"\s+", " ", str(row[f])).strip().rstrip(".")
        b = re.sub(r"\s+", " ", str(ref[f])).strip().rstrip(".")
        cells += 1
        if a != b:
            errors.append("%s %s: sheet=%r flatfile=%r" % (acc, f, a, b))

print("\nchecked: %d records for accession/version/length, %d cells across %d sampled records"
      % (checked, cells, len(sample)))
print("\n--- mismatches ---")
if errors:
    for e in errors[:40]:
        print("  " + e)
    print("  total mismatches: %d" % len(errors))
    sys.exit(1)
else:
    print("  none. the two independent parsers agree on every cell checked.")
