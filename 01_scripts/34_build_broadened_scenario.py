#!/usr/bin/env python3
"""
34_build_broadened_scenario.py -- build the broadened (clade-level) scenario.

Why this exists rather than a new rule in script 06
  Script 06's STRICT rule is defined as "Sindbis virus proper only", with
  explicit per-accession exclusion lists for Babanki, Kyzylagach and the rest.
  By construction STRICT cannot contain another species, which is why Whataroa
  and Aura never reached any analysed file despite being downloaded on 4 Nov.

  Rather than loosen 06's vetting, this script takes 06's already-vetted STRICT
  output and appends exactly the two species Firth named. The Sindbis side is
  therefore bit-identical to the vetted set, and the only difference is the two
  additions, which is what "broadening" means and what STEP2 asks for.

  This is a scope change from within-SINV to clade-level. STEP2 section 0 item 4
  requires that to be recorded in the notebook with a reason. Do that.

Accession choice
  STEP2 1e: "Prefer a RefSeq record if one exists." Both species have one, and
  each downloaded file contains exactly that single RefSeq record:
    Aura      NC_003900.1  (11824 nt)
    Whataroa  NC_016961.1  (11616 nt)
  No selection among alternatives was required, so none was made.

Header normalisation
  The NCBI Virus downloads carry gi-style headers:
    >gi|21218488|ref|NC_003900.1| Aura virus, complete genome
  Script 29 forbids whitespace in sequence names and synplot2 is fussy about
  formatting, so headers are rewritten into the same shape the vetted STRICT
  file uses:
    >NC_003900.1 |Aura virus, complete genome
  Only the header is rewritten. Residues are copied verbatim.

Usage
  python3 01_scripts/34_build_broadened_scenario.py \
      --strict 02_intermediate/scenario_STRICT.fasta \
      --add 00_raw_data/aura_20261104.fasta \
      --add 00_raw_data/whataroa_20261104.fasta \
      --out 02_intermediate/scenario_STRICT_BROAD.fasta
"""

import argparse
import hashlib
import re
import sys


def read_fasta(path):
    recs, name, buf = [], None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(buf)))
            name, buf = line[1:], []
        elif line.strip():
            buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


def accession_from_header(h):
    m = re.search(r"ref\|([A-Z_]+\d+\.\d+)\|", h)
    if m:
        return m.group(1)
    m = re.match(r"\s*([A-Za-z_]+\d+\.\d+)", h)
    if m:
        return m.group(1)
    return None


def organism_from_header(h):
    # text after the final '|' or after the accession, whichever is present
    tail = h.split("|")[-1].strip() if "|" in h else h
    tail = re.sub(r"^[A-Za-z_]+\d+\.\d+\s*", "", tail).strip()
    return tail or "unknown"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--strict", required=True)
    ap.add_argument("--add", action="append", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    base = read_fasta(a.strict)
    print(f"vetted STRICT input : {a.strict}")
    print(f"  records           : {len(base)}")
    base_acc = {accession_from_header(h) for h, _ in base}

    added = []
    for path in a.add:
        recs = read_fasta(path)
        if len(recs) != 1:
            sys.exit(f"{path}: expected exactly 1 record, found {len(recs)}. "
                     f"STEP2 1e asks for one high-quality genome per species; "
                     f"choose explicitly and record the reason rather than "
                     f"letting this script guess.")
        h, s = recs[0]
        acc = accession_from_header(h)
        if acc is None:
            sys.exit(f"{path}: cannot parse an accession from header {h!r}")
        if acc in base_acc:
            sys.exit(f"{path}: {acc} is already in the STRICT set")
        org = organism_from_header(h)
        if not (10000 <= len(s) <= 13000):
            sys.exit(f"{path}: {acc} is {len(s)} nt, outside the 10-13 kb window "
                     f"expected for a complete alphavirus genome. STEP2 section 2 "
                     f"says a record far outside that range is a partial that "
                     f"slipped the completeness filter.")
        newhdr = f"{acc} |{org}"
        added.append((newhdr, s, path, len(s)))
        print(f"adding              : {acc}  {len(s)} nt  [{org}]  from {path}")
        print(f"  header rewritten  : {h!r}\n                   -> {newhdr!r}")

    with open(a.out, "w") as fh:
        for h, s in base:
            fh.write(f">{h}\n")
            for i in range(0, len(s), 70):
                fh.write(s[i:i + 70] + "\n")
        for h, s, _, _ in added:
            fh.write(f">{h}\n")
            for i in range(0, len(s), 70):
                fh.write(s[i:i + 70] + "\n")

    out = read_fasta(a.out)
    digest = hashlib.sha256(open(a.out, "rb").read()).hexdigest()
    print(f"\nwrote {a.out}")
    print(f"  records           : {len(out)}  ({len(base)} vetted + {len(added)} added)")
    print(f"  sha256            : {digest}")
    if len(out) != len(base) + len(added):
        sys.exit("FAIL record count does not add up")
    print("\nSCOPE CHANGE: this set is clade-level, not within-SINV. STEP2 section 0 "
          "item 4 requires a dated notebook entry stating that and why.")


if __name__ == "__main__":
    main()
