#!/usr/bin/env python3
"""
03_filter_field_isolates.py  --  remove lab-passaged sequences, then re-screen

THE PROBLEM THIS SOLVES
-----------------------
The 232-sequence download contains 145 records (62%) whose annotated Host is a
rodent CELL LINE:

    Cricetulus griseus    120   (Chinese hamster, i.e. CHO cells)
    Mesocricetus auratus   25   (Syrian hamster, e.g. BHK-21)

144 of those 145 are dated 2015, i.e. one bulk deposition from a single
cell-culture experiment.

WHY THEY MUST GO
----------------
Virus grown in cell culture adapts to the cell line. Those mutations are real
mutations, but they are driven by selection in a plastic dish, not by selection
in mosquitoes and birds. Any analysis of natural evolutionary constraint that
includes them is measuring tissue-culture adaptation and calling it something
else. That is a confound which invalidates the conclusion, not a minor caveat.

This is also why the Methods section must state inclusion and exclusion
criteria explicitly. "I downloaded all complete genomes" is not a method.

WHAT COUNTS AS LAB-PASSAGED
---------------------------
Decided here, in advance, by Host annotation:
  - Any rodent cell-line host (see LAB_HOSTS below)        -> EXCLUDE
  - Mosquito, bird, human, or other vertebrate field host  -> KEEP
  - Blank host                                             -> KEEP but FLAG

Blank hosts are kept because a missing annotation is not evidence of lab
passage, but they are flagged and listed so you can check them by hand against
their GenBank records. Do that before the final dataset is fixed.

LIMITATION TO STATE OUT LOUD
----------------------------
Host annotation is the submitter's word. A field isolate that was passaged
twice in Vero cells before sequencing may still be annotated with its original
mosquito host. This filter removes the obvious cases, not all of them. The
honest claim is "sequences annotated with rodent cell-line hosts were
excluded", not "all culture-adapted sequences were excluded".

USAGE
-----
    python3 03_filter_field_isolates.py \\
        ../00_raw_data/sindbis_all_20261010.fasta \\
        ../00_raw_data/sindbis_metadata_20261010.csv \\
        ../02_intermediate/sindbis_field_isolates.fasta
"""

import sys
import csv
from collections import Counter

LAB_HOSTS = {
    'Cricetulus griseus',      # CHO cells
    'Mesocricetus auratus',    # BHK-21 and related
    'Chlorocebus sabaeus',     # Vero cells
    'Chlorocebus aethiops',    # Vero cells
}


def read_fasta(path):
    records, header, chunks = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    records.append((header, ''.join(chunks)))
                header, chunks = line[1:], []
            else:
                chunks.append(line.upper())
    if header is not None:
        records.append((header, ''.join(chunks)))
    return records


def accession_key(text):
    """Strip version suffix so PP879145.1 matches PP879145 in the CSV."""
    return text.split()[0].split('.')[0].strip()


def main():
    if len(sys.argv) != 4:
        print(__doc__)
        sys.exit(1)
    fasta_in, meta_in, fasta_out = sys.argv[1:4]

    meta = {}
    with open(meta_in, newline='') as fh:
        for row in csv.DictReader(fh):
            acc = accession_key(row.get('Accession', ''))
            if acc:
                meta[acc] = row

    records = read_fasta(fasta_in)

    print("=" * 74)
    print("FILTERING LAB-PASSAGED SEQUENCES")
    print("=" * 74)
    print("FASTA in : %s  (%d sequences)" % (fasta_in, len(records)))
    print("Metadata : %s  (%d rows)" % (meta_in, len(meta)))
    print()

    kept, excluded, unmatched, blank_host = [], [], [], []
    for header, seq in records:
        acc = accession_key(header)
        row = meta.get(acc)
        if row is None:
            unmatched.append(acc)
            kept.append((header, seq))     # no evidence to exclude
            continue
        host = (row.get('Host') or '').strip()
        if host in LAB_HOSTS:
            excluded.append((acc, host))
        else:
            if not host:
                blank_host.append(acc)
            kept.append((header, seq))

    print("-" * 74)
    print("RESULT")
    print("-" * 74)
    print("Excluded (rodent/primate cell-line host): %d" % len(excluded))
    for host, count in Counter(h for _, h in excluded).most_common():
        print("    %-26s %3d" % (host, count))
    print()
    print("Kept: %d" % len(kept))
    print("  of which host annotation is blank (CHECK THESE BY HAND): %d"
          % len(blank_host))
    if blank_host:
        print("    %s" % ", ".join(blank_host))
    if unmatched:
        print("  FASTA records with no metadata row (kept, verify): %d"
              % len(unmatched))
        print("    %s" % ", ".join(unmatched[:20]))
    print()

    with open(fasta_out, 'w') as out:
        for header, seq in kept:
            out.write(">%s\n" % header)
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + "\n")
    print("Written: %s  (%d sequences)" % (fasta_out, len(kept)))
    print()

    # composition of what survived
    hosts, countries, years = Counter(), Counter(), []
    for header, _ in kept:
        row = meta.get(accession_key(header))
        if not row:
            continue
        host = (row.get('Host') or '(blank)').strip() or '(blank)'
        hosts[host] += 1
        country = (row.get('Country') or '').split(':')[0].strip()
        if country:
            countries[country] += 1
        date = (row.get('Collection_Date') or '').strip()
        if len(date) >= 4 and date[:4].isdigit():
            years.append(int(date[:4]))

    print("-" * 74)
    print("COMPOSITION OF THE FILTERED SET")
    print("-" * 74)
    print("Hosts:")
    for host, count in hosts.most_common(15):
        print("    %-30s %3d" % (host, count))
    print()
    print("Countries (%d): %s" % (len(countries),
                                  ", ".join("%s(%d)" % (c, n)
                                            for c, n in countries.most_common())))
    print()
    if years:
        decades = sorted({(y // 10) * 10 for y in years})
        print("Years: %d dated, range %d-%d, %d decades: %s"
              % (len(years), min(years), max(years), len(decades),
                 ", ".join("%ds" % d for d in decades)))
        for decade, count in sorted(Counter((y // 10) * 10 for y in years).items()):
            print("    %ds  %3d  %s" % (decade, count, "#" * min(count, 50)))
    print("=" * 74)
    print("NEXT: re-run the redundancy screen on the FILTERED file.")
    print("  python3 02_screen_redundancy.py %s --metadata %s"
          % (fasta_out, meta_in))
    print("=" * 74)


if __name__ == '__main__':
    main()
