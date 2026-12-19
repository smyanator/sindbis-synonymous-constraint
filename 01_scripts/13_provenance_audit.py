#!/usr/bin/env python3
"""
13_provenance_audit.py -- apply the Mantis findings to the pipeline, read-only.

WHAT IT DOES
  Joins every scenario FASTA to the Mantis metadata table
  (03_results/mantis_records_*.csv) and reports, per scenario:
    - size, near-full-genome count (>11 kb), partial count
    - how many records have no PubMed ID (provenance unknown)
    - how many distinct papers, and the largest single-paper share
    - contamination checks: patents, the 145 Morley passage records,
      non-SINV taxa (db_xref != taxon:11034)
    - a paper-cap sensitivity: keep at most K records per known PubMed ID
  It writes a per-record provenance table and a log. It never edits
  scenario FASTAs or any other script. The paper cap is a SENSITIVITY
  CHECK only; it does not change what any scenario contains.

USAGE
  python3 01_scripts/13_provenance_audit.py 03_results/mantis_records_20261024.csv 3
"""
import csv, re, sys, os
from collections import Counter

csv_path = sys.argv[1]
K = int(sys.argv[2]) if len(sys.argv) > 2 else 3
META = {r['accession']: r for r in csv.DictReader(open(csv_path, newline='', encoding='utf-8'))}
PASSAGE = 'Rate of novel host invasion'
SCEN = ['STRICT', 'COMPLEX', 'QUALITY_IN', 'NO_OCKELBO', 'KYZYLAGACH_IN', 'PASSAGE_IN']

def accs(path):
    out = []
    for line in open(path):
        if line.startswith('>'):
            out.append(re.split(r'[|\s]', line[1:].strip())[0].split('.')[0])
    return out

def band(n):
    return '<500' if n < 500 else '500-2k' if n < 2000 else '2k-8k' if n < 8000 else '8k-11k' if n <= 11000 else '>11k'

lines, rows = [], []
def say(s=''):
    print(s); lines.append(s)

say('PROVENANCE AUDIT (Mantis findings applied, read-only). Paper cap K=%d' % K)
say('%-14s %4s %5s %5s %6s %6s %5s %5s %5s %6s %8s' % (
    'scenario', 'n', 'full', 'part', 'noPMID', 'papers', 'top%', 'PAT', 'psg', 'nonSIN', 'capK_n'))
for s in SCEN:
    p = 'scenario_%s.fasta' % s
    path = os.path.join('02_intermediate', p)
    if not os.path.exists(path):
        continue
    a = accs(path)
    miss = [x for x in a if x not in META]
    recs = [META[x] for x in a if x in META]
    full = sum(int(r['length_bp']) > 11000 for r in recs)
    nopmid = sum(not r['ref1_pubmed'] for r in recs)
    pm = Counter(r['ref1_pubmed'] for r in recs if r['ref1_pubmed'])
    top = (max(pm.values()) / len(recs) * 100) if pm else 0
    pat = sum(r['division'] == 'PAT' for r in recs)
    psg = sum(PASSAGE in r['ref1_title'] for r in recs)
    nons = sum(r['db_xref'] != 'taxon:11034' for r in recs)
    seen, kept = Counter(), 0
    for r in sorted(recs, key=lambda r: r['accession']):
        k = r['ref1_pubmed']
        if not k:
            kept += 1
        elif seen[k] < K:
            seen[k] += 1; kept += 1
    say('%-14s %4d %5d %5d %6d %6d %5.1f %5d %5d %6d %8d%s' % (
        s, len(recs), full, len(recs) - full, nopmid, len(pm), top, pat, psg, nons, kept,
        ('  [%d accessions missing from metadata]' % len(miss)) if miss else ''))
    for r in recs:
        rows.append([s, r['accession'], r['ref1_pubmed'] or 'NOPMID', r['derived_country'] or 'blank',
                     r['derived_decade'] or 'blank', r['derived_host_genus'] or 'blank',
                     band(int(r['length_bp'])), r['db_xref'], r['division']])

say('')
say('STRICT papers (PMID: n): ' + ', '.join('%s:%d' % kv for kv in Counter(
    r[2] for r in rows if r[0] == 'STRICT').most_common(8)))
os.makedirs('03_results', exist_ok=True)
with open('03_results/scenario_provenance_20261027.tsv', 'w') as f:
    f.write('\t'.join(['scenario', 'accession', 'pmid', 'country', 'decade', 'host_genus', 'length_band', 'db_xref', 'division']) + '\n')
    for r in rows:
        f.write('\t'.join(r) + '\n')
open('05_logs/13_provenance_audit_20261027.txt', 'w').write('\n'.join(lines) + '\n')
