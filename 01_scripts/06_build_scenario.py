#!/usr/bin/env python3
"""
06_build_scenario.py  --  build one dataset under one explicit inclusion rule

WHAT SENSITIVITY ANALYSIS IS
----------------------------
At several points you had to make a judgement call with no single right
answer. Is Kyzylagach virus a Sindbis genotype or a separate species? Should a
GenBank-UNVERIFIED record be trusted? Each choice is defensible, and each one
changes your dataset.

A sensitivity analysis runs the SAME analysis under EACH defensible choice and
asks one question:

    Does my conclusion depend on which choice I made?

If the answer survives every reasonable choice, the result is robust and you
say so. If the answer flips depending on a judgement call, that is not a
failure, it is a finding, and you must report it. What you may never do is
make the choices silently, report one number, and let the reader assume there
was no choice to make.

Reviewers ask "what if you had included X?" You want the answer already in a
table, not discovered during review.

THE SCENARIOS
-------------
STRICT      Sindbis virus proper only. Excludes Babanki, Kyzylagach,
            "Sindbis-like", UNVERIFIED, MAG, lab clones, composites and
            duplicates. This is the primary analysis.

QUALITY_IN  STRICT, but keeps UNVERIFIED and MAG records.
            Isolates ONE question: do sequence-quality flags change anything?

COMPLEX     Keeps every taxid 11034 record except lab clones, composites and
            duplicates. Treats the Sindbis complex as the unit of study.
            Isolates the taxonomic boundary question.

NO_OCKELBO  STRICT, and also excludes Ockelbo virus.
            Ockelbo is usually treated as a SINV genotype I subtype, so STRICT
            keeps it. This scenario tests whether that assumption matters.

KYZYLAGACH_IN
            STRICT, but keeps MG679374. Added 2026-10-14 after hand
            verification showed NCBI curates that record as Sindbis virus even
            though its strain field says Kyzylagach LEIV-65A. Isolates the
            question of whether that one disputed record changes anything.

Each scenario differs from STRICT in ONE respect. That is deliberate: if you
change several things at once and the answer moves, you cannot tell which
change caused it. Change one variable at a time.

USAGE
    python3 06_build_scenario.py STRICT \\
        ../00_raw_data/sindbis_all_20261010.fasta \\
        ../00_raw_data/sindbis_metadata_20261010.csv \\
        ../02_intermediate/
"""

import sys
import os
import csv
import re

# ---------------------------------------------------------------------------
# EXCLUSION LISTS -- every accession here has a written reason.
# These were decided after inspecting headers, BEFORE seeing any result.
# ---------------------------------------------------------------------------

OTHER_SPECIES = {
    'HM147984': 'Babanki virus (ORGANISM = Babanki virus; verified '
                '2026-10-13 by SR against GenBank)',
    'MF409178': 'Babanki virus isolate HB741570 (ORGANISM = Babanki virus; '
                'verified 2026-10-13 by SR)',
    'KF981618': 'Kyzylagach virus strain LEIV-65A (ORGANISM = Kyzylagach '
                'virus; verified 2026-10-13 by SR)',
}

# ---------------------------------------------------------------------------
# DISPUTED TAXONOMY -- not a fact, a judgement call. Gets its own scenario.
#
# MG679374 was originally in OTHER_SPECIES on the grounds that it is
# Kyzylagach virus. Hand verification against the primary GenBank record on
# 2026-10-13 showed that is NOT what the record says:
#
#     ORGANISM  Sindbis virus          <- NCBI's curated species call
#     /strain   "Kyzylagach LEIV-65A"  <- the submitter's strain name
#
# So NCBI calls this record Sindbis virus. Only the strain field says
# Kyzylagach. Note the inconsistency with KF981618: that record carries the
# SAME strain (LEIV-65A) but NCBI curates it as Kyzylagach virus. Two records,
# one strain, two different species calls in the same database.
#
# Excluding it is defensible. Keeping it is also defensible. That is the
# definition of a judgement call, and a judgement call belongs in a sensitivity
# scenario, never in a silent exclusion list. STRICT excludes it (matching the
# original analysis); KYZYLAGACH_IN keeps it so the reader can see both answers.
# ---------------------------------------------------------------------------

DISPUTED_TAXONOMY = {
    'MG679374': 'ORGANISM says "Sindbis virus"; /strain says "Kyzylagach '
                'LEIV-65A". NCBI curates KF981618 (same strain) as Kyzylagach '
                'virus. Judgement call, tested in KYZYLAGACH_IN.',
}

SINDBIS_LIKE = {
    'AF103734': 'title states "Sindbis-like virus YN87448"',
    'U38304':   'title states "Sindbis-like virus isolate Girdwood S.A."',
    'U38305':   'title states "Sindbis-like virus isolate S.A.AR86"',
}

OCKELBO = {
    'M69205': 'Ockelbo virus strain Edsbyn (generally treated as a SINV '
              'genotype I subtype; excluded only in NO_OCKELBO)',
}

QUALITY_FLAGGED = {
    'KY616984': 'GenBank UNVERIFIED',
    'KY616986': 'GenBank UNVERIFIED',
    'MG182396': 'GenBank UNVERIFIED',
    'PP496991': 'MAG (metagenome-assembled, not from an isolate)',
}

LAB_CONSTRUCTS = {
    # NOTE ON SOURCING (corrected 2026-10-14): the GenBank record for OR882082
    # reads only "Sindbis virus strain TR339, complete genome". It does NOT
    # state that the sequence is a clone. The exclusion still stands, but it
    # rests on the published provenance of TR339, not on the record text, and
    # the reason must say so. Claiming the record says something it does not is
    # exactly the kind of error hand verification exists to catch.
    'OR882082': 'strain TR339. The GenBank record does not state "clone". '
                'TR339 is a virus derived from a cDNA clone of the DEDUCED '
                'CONSENSUS sequence of SINV strain AR339: the consensus was '
                'reconstructed and cloned by McKnight et al. 1996, J Virol '
                '70(3):1981-1989 (PMID 8627724), and the resulting virus is '
                'named and characterised as TR339 by Klimstra et al. 1998, '
                'J Virol 72(9):7357-7366 (PMID 9696832), which states: '
                '"Virus (TR339) was derived from a cDNA clone representing '
                'the consensus sequence of strain AR339". Excluded as a '
                'laboratory construct on that published provenance, NOT on '
                'the record text. Note the construct is a consensus '
                'reconstruction, so it is not a field isolate and does not '
                'represent an independent evolutionary sample.',
    'J02363':   'composite record; DEFINITION reads "(hrsp and wild-type '
                'strains)" (verified 2026-10-13 by SR)',
}

DUPLICATES = {
    'JQ771799': 'duplicate of MG679381 (both strain LEIV-9298); MG679381 kept '
                'as the longer record',
}

# ---------------------------------------------------------------------------
# EXPERIMENTAL EVOLUTION -- added 2026-10-23.
#
# All 145 accessions below are from ONE study:
#
#     Morley,V.J., Mendiola,S.Y. and Turner,P.E. (2015)
#     "Rate of novel host invasion affects adaptability of evolving RNA
#     virus lineages", Proc. Biol. Sci. 282 (1813). PMID 26246544.
#
# They are serial-passage experimental evolution lineages, not field isolates.
# Their /isolate fields read "Treatment1_population1",
# "Treatment5_population100" and so on. 120 were passaged in Cricetulus
# griseus (CHO) cells and 25 in Mesocricetus auratus. All 145 are
# near-full-length genomes.
#
# WHY THIS MATTERS, AND WHY THE EXISTING FILTER WAS NOT ENOUGH
# ------------------------------------------------------------
# These 145 were ALREADY being dropped, because their /host annotation matches
# the LAB_HOSTS filter below. The dataset was never contaminated. Three things
# were still wrong:
#
#   1. The recorded REASON was "cell line host". The correct reason is that the
#      records are non-independent replicates of a single laboratory evolution
#      experiment descending from one common ancestor. FRESCo infers synonymous
#      constraint across a phylogeny and assumes the sequences are independent
#      evolutionary samples. 145 replicates of one experiment violate that
#      assumption regardless of which host they were grown in.
#
#   2. The exclusion depended on a free-text /host string matching one of four
#      hard-coded values. Had any of those 145 records carried a blank host, a
#      spelling variant, or "CHO cells" instead of the binomial, it would have
#      entered the analysis silently. Verified 2026-10-23: all 145 currently
#      match, 0 blank. That is luck, not design.
#
#   3. The scale was invisible. These 145 are 63% of the 232 complete genomes
#      in sindbis_all_20261010.fasta, so the real pool of natural-isolate
#      complete genomes is 87, not 232. That single number explains most of the
#      feasibility gate failure and it was not written down anywhere.
#
# Excluding by accession, with the citation attached, fixes all three. The
# PASSAGE_IN scenario keeps them so the effect is reported, not assumed.
# ---------------------------------------------------------------------------

_MORLEY_2015_REASON = (
    'serial-passage experimental evolution lineage from Morley, Mendiola & '
    'Turner 2015, Proc Biol Sci 282(1813), PMID 26246544. Non-independent '
    'replicate of a single laboratory experiment, not a field isolate. '
    'Verified 2026-10-23 against the GenBank reference block.'
)

EXPERIMENTAL_EVOLUTION = {acc: _MORLEY_2015_REASON for acc in [
    'KT121582', 'KT121583', 'KT121584', 'KT121585', 'KT121586',
    'KT121587', 'KT121588', 'KT121589', 'KT121590', 'KT121591',
    'KT121592', 'KT121593', 'KT121594', 'KT121595', 'KT121596',
    'KT121597', 'KT121598', 'KT121599', 'KT121600', 'KT121601',
    'KT121602', 'KT121603', 'KT121604', 'KT121605', 'KT121606',
    'KT121607', 'KT121608', 'KT121609', 'KT121610', 'KT121611',
    'KT121612', 'KT121613', 'KT121614', 'KT121615', 'KT121616',
    'KT121617', 'KT121618', 'KT121619', 'KT121620', 'KT121621',
    'KT121622', 'KT121623', 'KT121624', 'KT121625', 'KT121626',
    'KT121627', 'KT121628', 'KT121629', 'KT121630', 'KT121631',
    'KT121632', 'KT121633', 'KT121634', 'KT121635', 'KT121636',
    'KT121637', 'KT121638', 'KT121639', 'KT121640', 'KT121641',
    'KT121642', 'KT121643', 'KT121644', 'KT121645', 'KT121646',
    'KT121647', 'KT121648', 'KT121649', 'KT121650', 'KT121651',
    'KT121652', 'KT121653', 'KT121654', 'KT121655', 'KT121656',
    'KT121657', 'KT121658', 'KT121659', 'KT121660', 'KT121661',
    'KT121662', 'KT121663', 'KT121664', 'KT121665', 'KT121666',
    'KT121667', 'KT121668', 'KT121669', 'KT121670', 'KT121671',
    'KT121672', 'KT121673', 'KT121674', 'KT121675', 'KT121676',
    'KT121677', 'KT121678', 'KT121679', 'KT121680', 'KT121681',
    'KT121682', 'KT121683', 'KT121684', 'KT121685', 'KT121686',
    'KT121687', 'KT121688', 'KT121689', 'KT121690', 'KT121691',
    'KT121692', 'KT121693', 'KT121694', 'KT121695', 'KT121696',
    'KT121697', 'KT121698', 'KT121699', 'KT121700', 'KT121701',
    'KT121702', 'KT121703', 'KT121704', 'KT121705', 'KT121706',
    'KT121707', 'KT121708', 'KT121709', 'KT121710', 'KT121711',
    'KT121712', 'KT121713', 'KT121714', 'KT121715', 'KT121716',
    'KT121717', 'KT121718', 'KT121719', 'KT121720', 'KT121721',
    'KT121722', 'KT121723', 'KT121724', 'KT121725', 'KT121726'
]}

SCENARIOS = {
    'STRICT':       ['OTHER_SPECIES', 'DISPUTED_TAXONOMY', 'SINDBIS_LIKE',
                     'QUALITY_FLAGGED', 'LAB_CONSTRUCTS', 'DUPLICATES',
                     'EXPERIMENTAL_EVOLUTION'],
    'QUALITY_IN':   ['OTHER_SPECIES', 'DISPUTED_TAXONOMY', 'SINDBIS_LIKE',
                     'LAB_CONSTRUCTS', 'DUPLICATES',
                     'EXPERIMENTAL_EVOLUTION'],
    'COMPLEX':      ['LAB_CONSTRUCTS', 'DUPLICATES',
                     'EXPERIMENTAL_EVOLUTION'],
    'NO_OCKELBO':   ['OTHER_SPECIES', 'DISPUTED_TAXONOMY', 'SINDBIS_LIKE',
                     'QUALITY_FLAGGED', 'LAB_CONSTRUCTS', 'DUPLICATES',
                     'OCKELBO', 'EXPERIMENTAL_EVOLUTION'],
    # STRICT, but keeps MG679374 (ORGANISM = Sindbis virus, strain =
    # Kyzylagach LEIV-65A). Differs from STRICT in exactly one respect, so any
    # change in the result is attributable to that one accession.
    'KYZYLAGACH_IN': ['OTHER_SPECIES', 'SINDBIS_LIKE', 'QUALITY_FLAGGED',
                      'LAB_CONSTRUCTS', 'DUPLICATES',
                      'EXPERIMENTAL_EVOLUTION'],
    # STRICT, but KEEPS the 145 Morley 2015 passage lineages. Differs from
    # STRICT in exactly one respect, so any change is attributable to those
    # 145 records. Run it to REPORT, rather than assume, what they do. Expect
    # tree length to rise while the non-redundant count barely moves: that
    # pattern is the signature of adding near-identical, non-independent
    # sequences, and it is worth seeing once with your own eyes.
    'PASSAGE_IN':   ['OTHER_SPECIES', 'DISPUTED_TAXONOMY', 'SINDBIS_LIKE',
                     'QUALITY_FLAGGED', 'LAB_CONSTRUCTS', 'DUPLICATES'],
}

GROUPS = {
    'EXPERIMENTAL_EVOLUTION': EXPERIMENTAL_EVOLUTION,
    'OTHER_SPECIES': OTHER_SPECIES,
    'DISPUTED_TAXONOMY': DISPUTED_TAXONOMY,
    'SINDBIS_LIKE': SINDBIS_LIKE,
    'OCKELBO': OCKELBO,
    'QUALITY_FLAGGED': QUALITY_FLAGGED,
    'LAB_CONSTRUCTS': LAB_CONSTRUCTS,
    'DUPLICATES': DUPLICATES,
}

LAB_HOSTS = {'Cricetulus griseus', 'Mesocricetus auratus',
             'Chlorocebus sabaeus', 'Chlorocebus aethiops'}

# ---------------------------------------------------------------------------
# HOST-FILTER EXEMPTIONS
#
# The host filter is a blunt standing rule: drop anything whose /host is a
# rodent or primate cell line. That is the right default, but it makes some
# sensitivity scenarios impossible to express.
#
# PASSAGE_IN exists to answer "what would those 145 passage lineages do to my
# dataset?" Switching off the EXPERIMENTAL_EVOLUTION group is not enough,
# because the host filter drops the same 145 records for a different reason.
# Without an exemption the scenario silently returns the same dataset as
# STRICT, which looks like "the records make no difference" when in fact they
# were never admitted. That is a false negative, and the kind of bug that
# quietly invalidates a sensitivity analysis.
#
# So a scenario may name a group whose members bypass the host filter. The
# exemption applies ONLY in that scenario.
# ---------------------------------------------------------------------------

HOST_FILTER_EXEMPT = {
    'PASSAGE_IN': 'EXPERIMENTAL_EVOLUTION',
}


def read_fasta(path):
    records, header, chunks = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if not line.strip():
                continue
            if line.startswith('>'):
                if header is not None:
                    records.append((header, ''.join(chunks)))
                header, chunks = line[1:], []
            else:
                chunks.append(line.strip().upper())
    if header is not None:
        records.append((header, ''.join(chunks)))
    return records


def acc_of(text):
    return re.split(r'[|\s]', text.strip())[0].split('.')[0].strip()


def main():
    if len(sys.argv) != 5:
        print(__doc__)
        sys.exit(1)
    scenario, fasta_in, meta_in, outdir = sys.argv[1:5]
    if scenario not in SCENARIOS:
        print("Unknown scenario %r. Choose from: %s"
              % (scenario, ", ".join(sorted(SCENARIOS))))
        sys.exit(1)
    os.makedirs(outdir, exist_ok=True)

    meta = {}
    with open(meta_in, newline='') as fh:
        for row in csv.DictReader(fh):
            a = acc_of(row.get('Accession', ''))
            if a:
                meta[a] = row

    records = read_fasta(fasta_in)

    excluded_here = {}
    for group in SCENARIOS[scenario]:
        for acc, reason in GROUPS[group].items():
            excluded_here[acc] = (group, reason)

    # Accessions this scenario deliberately admits past the standing host
    # filter. Empty for every scenario except the ones listed above.
    exempt_group = HOST_FILTER_EXEMPT.get(scenario)
    host_exempt = set(GROUPS[exempt_group]) if exempt_group else set()
    # A record cannot be both excluded by name and exempted; exclusion wins.
    host_exempt -= set(excluded_here)

    print("=" * 76)
    print("SCENARIO: %s" % scenario)
    print("=" * 76)
    print("Exclusion groups applied: %s" % ", ".join(SCENARIOS[scenario]))
    print("Plus the standing host filter (rodent/primate cell lines).")
    if host_exempt:
        print("HOST FILTER EXEMPTION: %d accessions from %s are admitted past"
              % (len(host_exempt), exempt_group))
        print("  the host filter in this scenario, so their effect can be")
        print("  measured instead of assumed.")
    print()

    kept, dropped_record, dropped_host = [], [], []
    for header, seq in records:
        acc = acc_of(header)
        if acc in excluded_here:
            dropped_record.append((acc, excluded_here[acc]))
            continue
        host = (meta.get(acc, {}).get('Host') or '').strip()
        if host in LAB_HOSTS and acc not in host_exempt:
            dropped_host.append(acc)
            continue
        kept.append((header, seq))

    print("-" * 76)
    print("EXCLUSIONS BY RECORD (named, with reasons)")
    print("-" * 76)
    if dropped_record:
        for acc, (group, reason) in sorted(dropped_record):
            print("  %-12s [%s] %s" % (acc, group, reason))
    else:
        print("  none")
    print()
    # Report how much of the host filter's work is already covered by an
    # explicit, cited accession list. Overlap is good: it means the host
    # filter has become a safety net rather than the primary mechanism. A
    # record caught ONLY by the host string is one no named group accounts
    # for, and is worth inspecting by hand.
    host_only = [a for a in dropped_host if a not in EXPERIMENTAL_EVOLUTION]
    print("Excluded by host annotation (cell lines): %d" % len(dropped_host))
    print("  also named in EXPERIMENTAL_EVOLUTION: %d"
          % (len(dropped_host) - len(host_only)))
    print("  caught ONLY by the host string: %d %s"
          % (len(host_only), sorted(host_only) if host_only else ""))
    print()
    print("KEPT: %d sequences" % len(kept))
    print()

    out_path = os.path.join(outdir, "scenario_%s.fasta" % scenario)
    with open(out_path, 'w') as out:
        for header, seq in kept:
            out.write(">%s\n" % header)
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + "\n")
    print("Written: %s" % out_path)
    print("=" * 76)


if __name__ == '__main__':
    main()
