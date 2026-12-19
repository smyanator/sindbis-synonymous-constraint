#!/usr/bin/env python3
"""
05_flag_record_quality.py  --  audit FASTA headers for record-quality problems

WHY
---
Filtering by Host (script 03) removed cell-line-passaged sequences. It did not
check what organism each record actually is, or how the sequence was produced.
Inspecting 21 blank-host records by hand turned up several problems that a
host filter cannot see:

  HM147984  "Babanki virus, complete genome"          -> a different virus
  AF103734  "Sindbis-like virus YN87448"              -> "Sindbis-like"
  U38304    "Sindbis-like virus isolate Girdwood S.A."
  U38305    "Sindbis-like virus isolate S.A.AR86"
  MG182396  "UNVERIFIED: Sindbis virus isolate 18953" -> GenBank quality flag
  PP496991  "MAG: Sindbis virus isolate 67 Banyo"     -> metagenome-assembled
  J02363    "Sindbis virus (hrsp and wild-type strains)" -> composite record
  OR882082  "Sindbis virus strain TR339"              -> laboratory clone

NCBI taxid 11034 sweeps in records whose titles say they are something else.
A within-species analysis that silently includes Babanki virus is not a
within-species analysis.

What each flag means
--------------------
UNVERIFIED  GenBank applies this when submitted annotation could not be
            validated. The sequence may be fine; it has not been checked.
MAG         Metagenome-assembled genome: assembled from a mixed sample rather
            than from an isolate. Risk of chimeras and assembly error.
LIKE        "Sindbis-like" is an explicit statement of taxonomic uncertainty.
OTHER_VIRUS Title names a different virus (Babanki, Whataroa, Ockelbo, Aura).
            Note: Ockelbo is widely treated as a SINV subtype, so it is
            flagged for a DECISION, not automatic exclusion.
LAB_CLONE   Strain names known to be laboratory-derived infectious clones
            (TR339, AR339, HR, hrsp, Toto). Culture-adapted by construction.
COMPOSITE   Title indicates more than one strain in one record.

This script does not exclude anything. It produces a list for you to decide
on, record by record, with a reason written down. Exclusion criteria belong in
your Methods section, and you must be able to defend each one.

Usage
    python3 05_flag_record_quality.py ../00_raw_data/sindbis_all_20261010.fasta
"""

import sys
import re
from collections import Counter, defaultdict

OTHER_VIRUS_NAMES = [
    'babanki', 'whataroa', 'aura virus', 'ockelbo', 'kyzylagach',
    'buggy creek', 'fort morgan', 'highlands j',
]
LAB_CLONE_TOKENS = [
    'tr339', 'ar339', 'hrsp', 'toto1101', 'toto 1101', ' hr ', 'strain hr,',
    'infectious clone', 'recombinant',
]


def read_headers(path):
    headers = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                headers.append(line[1:].strip())
    return headers


def flags_for(header):
    low = header.lower()
    found = []
    if 'unverified' in low:
        found.append('UNVERIFIED')
    if re.search(r'\bmag:', low):
        found.append('MAG')
    if 'sindbis-like' in low or 'sindbis like' in low:
        found.append('LIKE')
    for name in OTHER_VIRUS_NAMES:
        if name in low:
            found.append('OTHER_VIRUS:%s' % name.strip())
    for token in LAB_CLONE_TOKENS:
        if token in low:
            found.append('LAB_CLONE')
            break
    if ' and ' in low and 'strains' in low:
        found.append('COMPOSITE')
    if 'partial' in low:
        found.append('PARTIAL')
    if 'synthetic' in low or 'construct' in low or 'vector' in low:
        found.append('SYNTHETIC')
    return found


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)
    headers = read_headers(sys.argv[1])

    print("=" * 76)
    print("RECORD QUALITY AUDIT")
    print("=" * 76)
    print("Input: %s   (%d records)" % (sys.argv[1], len(headers)))
    print()

    flagged = defaultdict(list)
    clean = 0
    for header in headers:
        acc = header.split()[0].split('|')[0].strip()
        f = flags_for(header)
        if f:
            for flag in f:
                flagged[flag.split(':')[0]].append((acc, header, f))
        else:
            clean += 1

    print("-" * 76)
    print("SUMMARY")
    print("-" * 76)
    print("  Records with NO quality flag: %d" % clean)
    total_flagged = len({a for lst in flagged.values() for a, _, _ in lst})
    print("  Records with >=1 flag:        %d" % total_flagged)
    print()
    for flag in sorted(flagged):
        print("  %-14s %3d record(s)" % (flag, len(flagged[flag])))
    print()

    for flag in sorted(flagged):
        print("-" * 76)
        print("FLAG: %s" % flag)
        print("-" * 76)
        for acc, header, all_flags in sorted(flagged[flag]):
            title = header.split('|', 1)[-1].strip()
            print("  %-14s %s" % (acc, title[:62]))
            if len(all_flags) > 1:
                print("                 also: %s"
                      % ", ".join(x for x in all_flags if not x.startswith(flag)))
        print()

    # also surface duplicate strain names, which indicate the same isolate
    # deposited more than once under different accessions
    print("-" * 76)
    print("POSSIBLE DUPLICATE STRAINS (same strain name, different accession)")
    print("-" * 76)
    names = defaultdict(list)
    for header in headers:
        acc = header.split()[0].split('|')[0].strip()
        m = re.search(r'(?:strain|isolate)\s+([A-Za-z0-9_.\-/ ]+?),', header)
        if m:
            names[m.group(1).strip().lower()].append(acc)
    dupes = {k: v for k, v in names.items() if len(v) > 1}
    if dupes:
        for name, accs in sorted(dupes.items()):
            print("  %-28s %s" % (name[:28], ", ".join(accs)))
    else:
        print("  none detected by strain name")
    print()
    print("=" * 76)
    print("NEXT: decide on each flagged record and WRITE THE REASON DOWN.")
    print("Nothing here is excluded automatically.")
    print("=" * 76)


if __name__ == '__main__':
    main()
