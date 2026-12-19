# Step 2: Add Whataroa virus and Aura virus

Companion to STEP1_DOWNLOAD_INSTRUCTIONS.md. Same principle: you download by hand so you can
describe the inclusion decisions in Methods. Written 2026-11-04.

---

## 0. Read first: what this fixes and what it does not

Firth (email, 3 Nov 2026): "You could probably add in Whataroa virus and Aura virus." He named
those two. He did not name Babanki, Kyzylagach or XJ-160, which were the guesses in STEP1
section 6. Aura was not on that list at all. Do not substitute.

### The gate will still fail. That is the expected outcome.

Your gate requires 40 non-redundant sequences at 99 percent identity. You have 18. Two species
add roughly two non-redundant sequences, so you land near 20, not 40. Downloading more Whataroa
or Aura records will not change that, because near-identical sequences within a species collapse
to one at 99 percent identity.

What they do fix is total alignment divergence, i.e. tree length, which Firth says is the
quantity that governs sensitivity: "Sensitivity does depend more on total alignment divergence
than on number of sequences per se."

So the honest conclusion is that the 40-sequence count was the wrong criterion, not that you
need to keep hunting. Your validation log already says how to handle this: "Do not lower the
thresholds. If you believe a threshold was wrong, say so in the notebook with your reasoning,
dated, and accept that a reviewer may ask about it."

### Before running anything, write a dated notebook entry that:

1. states the 40-sequence count threshold was the wrong criterion, and why
2. quotes Firth's reasoning, and notes that Kosakovsky Pond independently framed the same limit
   quantitatively: exp(-0.92) is about 0.40, so roughly 40 percent of neutral sites are
   invariant by chance at your current tree length
3. replaces it with a divergence-based criterion and states the target number before you see
   the result. Total tree length is the natural choice. Pick the number now and write it down.
4. records that this is a scope change from within-SINV to clade-level, which your own
   validation log flagged as "a real change of scope: write the reason in the notebook"

Do not skip item 3. Choosing a divergence target after seeing the new tree length is the same
error as choosing a window size after seeing results.

---

## 1. Download

### 1a. NCBI Virus
https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/virus

### 1b. Search each species separately
Whataroa first, then Aura. Separate searches, separate files, no merging yet.

Type `Whataroa virus` in "Search by virus", select the match, and read the taxid (48543) off the page.
Do not take a taxid from any other source, including this document. Write it down. Repeat for
`Aura virus` (44158). Under current ICTV naming these may appear as Alphavirus whataroa and
Alphavirus aura; the taxid on the page is what matters.

### 1c. Filters
- Sequence type: Nucleotide
- Nucleotide Completeness: complete
- Sequence length: minimum 10,000 nt

### 1d. Record counts before downloading, per species
Three numbers each, into the notebook:
- total nucleotide sequences for the taxid
- count after the complete filter
- count after the length filter

Whataroa: 19, 2, 2
Aura: 19, 3, 3

Expect small numbers; these are not heavily sequenced. If a species shows zero complete genomes
at 10,000 nt, lower the length filter until records appear, record the value you used, and note
in the notebook that you relaxed it and why.

### 1e. How many to take
One high-quality complete genome per species is the goal. A second only as a cross-check. More
does not help, for the reason in section 0. Prefer a RefSeq record if one exists; otherwise the
longest complete genome with a real publication behind it. Record the accession you chose and
why you chose it over the alternatives.

### 1f. Save into 00_raw_data/, separate dated files per species
    00_raw_data/whataroa_20261104.fasta
    00_raw_data/whataroa_metadata_20261104.csv
    00_raw_data/aura_20261104.fasta
    00_raw_data/aura_metadata_20261104.csv

### 1g. Record the exact query
Literal search terms, every filter, the taxid from the page, and the date and time of download.

### 1h. Hash them
    cd /path/to/this/repository
    shasum -a 256 00_raw_data/whataroa_20261104.fasta 00_raw_data/aura_20261104.fasta \
      | tee -a 05_logs/raw_data_sha256.txt

`shasum -a 256` is the macOS equivalent of sha256sum. `tee -a` appends rather than overwriting,
so the existing hashes survive. Verify afterwards that `bash run_pipeline.sh check` still passes.

---

## 2. Sanity-check the downloads before using them

    conda activate sindbis
    python3 -I - <<'EOF'
    for f in ["00_raw_data/whataroa_20261104.fasta", "00_raw_data/aura_20261104.fasta"]:
        n, L, name = 0, 0, None
        for line in open(f):
            if line.startswith(">"):
                n += 1
                if name is None: name = line[1:].strip()
            else:
                L += len(line.strip())
        print(f, "| records:", n, "| total nt:", L, "| first header:", name)
    EOF

What you are checking: record count matches what you intended to download, and total length is
in the 11,000 to 12,000 range per genome. An alphavirus genome far outside that is a partial
record that slipped through the completeness filter.

---

## 3. Rebuild the dataset

Run in order. Each step feeds the next.

### 3a. Build the combined input
Concatenate into a new dated raw file rather than editing anything existing. Raw data is
immutable: never edit a file already in `00_raw_data/`.

    cd /path/to/this/repository
    cat 00_raw_data/sindbis_all_20261010.fasta \
        00_raw_data/whataroa_20261104.fasta \
        00_raw_data/aura_20261104.fasta \
        > 00_raw_data/sindbis_plus_outgroups_20261104.fasta
    grep -c "^>" 00_raw_data/sindbis_plus_outgroups_20261104.fasta

`cat` concatenates in the order given; `grep -c "^>"` counts records so you can confirm the
total equals the sum of the parts.

### 3b. Rebuild scenarios
Script 06 reads the raw FASTA plus the metadata CSV. The new species have their own metadata
files, so check whether 06 needs the combined metadata or a flag before running it:

    python3 -I 01_scripts/06_build_scenario.py --help

Read the arguments, then build STRICT and PASSAGE_IN at minimum. Tee every run into `05_logs/`,
with today's date in the filename.

### 3c. Re-run the gate
    python3 -I 01_scripts/01_validate_dataset.py 02_intermediate/scenario_STRICT.fasta \
      | tee 05_logs/01_validate_STRICT_20261104.txt

It will report FAIL on the count criterion. Expected. Your notebook entry from section 0 is what
makes that defensible. Record the new non-redundant count and the new mean divergence.

### 3d. Re-run metrics for tree length, which is the number that matters now
    python3 -I 01_scripts/07_scenario_metrics.py 02_intermediate/scenario_STRICT.fasta

Compare the new tree length against 0.9248, the old STRICT value from
`03_results/scenario_comparison.tsv`. This is the headline number for the whole exercise.

### 3e. Re-check amino acid identity. This is the decision point.
Rebuild the codon alignments first (script 22), then:

    python3 -I - <<'EOF'
    from Bio import AlignIO; import itertools, statistics
    for g in ["nsP123","nsP4","structural"]:
        a = AlignIO.read(f"02_intermediate/codon_aln_STRICT/{g}.pep.aln.fasta","fasta")
        ids=[]
        for x,y in itertools.combinations(a,2):
            m=n=0
            for p,q in zip(str(x.seq), str(y.seq)):
                if p not in "-X*" and q not in "-X*":
                    n+=1; m+=(p==q)
            if n: ids.append(100*m/n)
        print(g, "pairs", len(ids), "| min %.1f median %.1f max %.1f | frac<65%%: %.3f | frac<75%%: %.3f"
              % (min(ids), statistics.median(ids), max(ids),
                 sum(i<65 for i in ids)/len(ids), sum(i<75 for i in ids)/len(ids)))
    EOF

Your pre-addition baseline: min 81.9, median 97-99, zero pairs below 75.

Decision rule, fix this before you look at the numbers:
- min pairwise identity stays above 65 percent: both species stay.
- Aura alone drops pairs below 65 percent: drop Aura, keep Whataroa, and record the number that
  made you drop it. Firth is explicit that below about 65 percent "its usefulness starts to
  decrease as the number of synonymous sites decreases and the alignment quality decreases",
  and that over-divergent sequences "would dilute the signal".
- both drop you below 65 percent: keep neither, and the paper becomes the methods-and-power
  version described in the project roadmap (not included here), Part 4, Phase 1 decision fork.

Whichever happens, record it. A dropped species with a recorded reason is good practice. A
dropped species with no record looks like you fished for the dataset that gave the answer.

### 3f. Re-verify the ORF handling
    python3 -I 01_scripts/15_verify_orfs_and_tf.py \
      --seq 02_intermediate/kutchko2018_SINV_seq.txt \
      | tee 05_logs/15_verify_orfs_and_tf_20261104.txt

The reference sequence itself has not changed, so this should still pass identically. What you
are really checking is section 3g: that the ORF coordinates still map correctly through the NEW
alignment, whose reference row now sits in a more gapped alignment.

### 3g. Rebuild codon alignments and trees, then check the extraction report
    # script 22 builds the codon alignments; read its --help first
    python3 -I 01_scripts/md/22_build_codon_alignment.py --help

Then inspect `02_intermediate/codon_aln_STRICT/gene_extraction_report.tsv` and
`build_log.txt`. Adding a divergent outgroup is where gene extraction most often breaks:
watch for new internal in-frame stops, sequences dropped for failing extraction, and a jump in
alignment length from added gaps. Whataroa and Aura must appear in all three partitions. If
either is missing from a partition, find out why before proceeding.

### 3h. Rebuild the FRESCo input and trees, then rerun at 15 and 25
    python3 -I 01_scripts/md/21_prep_fresco_input.py --help

Re-run 21 with `--windows 15,25` on the new alignment into a NEW output directory, for example
`02_intermediate/fresco_OUTGROUPS`, so the current `fresco_STRICT` results survive as the
"before" half of the before/after pair. Build the per-partition trees on the sanitized FASTA 21
writes, exactly as the existing `prep_log.txt` describes, then run hyphy the same way you did
tonight.

Do not overwrite `02_intermediate/fresco_STRICT/` or `03_results/fresco/fresco_*_w{15,25}.tsv`.
Those are your baseline measurement now.

### 3i. The TF gate, which is the point of the 25-codon window
TF overlap sits at reference nt 10037-10126, structural ORF codons ~791-821 (script 15).
Compare the 25-codon structural run before and after adding the outgroups. If TF sharpens, the
broadening worked, measured on a feature whose location you did not choose. If TF is invisible in
both, say so plainly: it means a null on small hairpins carries no information, and that is a
power result worth reporting.

### 3j. Re-run script 24
Same command as tonight, pointed at the new alignment, new `--out` date. The interesting
comparison is `variable_columns` before and after. Tonight's baseline across 16 hairpins: 108.

---

## 4. Checklist

- [ ] Notebook entry written, criterion replaced, divergence target stated in advance
- [ ] Taxids read off the NCBI page and recorded
- [ ] Three counts recorded per species
- [ ] Chosen accessions and the reason recorded
- [ ] FASTA + metadata saved, dated, per species, into 00_raw_data/
- [ ] Hashes appended; `run_pipeline.sh check` still passes
- [ ] Downloads sanity-checked for record count and genome length
- [ ] Combined raw FASTA built, record count confirmed
- [ ] Scenarios rebuilt, every run teed into 05_logs with today's date
- [ ] Gate re-run; new non-redundant count and mean divergence recorded
- [ ] New tree length recorded and compared against 0.9248
- [ ] Amino acid identity re-checked; stay-or-drop decision applied and recorded
- [ ] Script 15 re-run and passing
- [ ] Gene extraction report inspected; both new species present in all three partitions
- [ ] FRESCo rebuilt in a NEW directory; fresco_STRICT untouched
- [ ] TF gate compared before and after
- [ ] Script 24 re-run; variable_columns compared against 108
- [ ] Everything committed to git

---

## 5. If something goes wrong

**Species not found in NCBI Virus.** Try the nuccore database directly and search the species
name as text. Record what you searched and what you found.

**Zero complete genomes.** Lower the length filter, record the value, and say so in Methods.
A near-complete genome that covers both ORFs is usable; a 2 kb fragment is not.

**Gene extraction drops the new species.** Most likely the ORF boundaries do not transfer
cleanly through a more gapped alignment. Read `gene_extraction_report.tsv` before changing
anything, and do not loosen `--drop-internal-stops` to force it through: a real internal stop
means the frame is wrong for that sequence, and forcing it produces silent nonsense.

**Alignment looks wrong after adding Aura.** Check the alignment length jump first. A large
increase means many new gap columns, which is normal for a divergent addition but degrades the
synonymous-site count, which is exactly what Firth warned about. Report the alignment length
alongside the identity numbers.

**Tree length barely moves.** Then the dataset is not the problem and the paper is the
methods-and-power version. Go to the project roadmap (not included here), Part 4, Phase 1 decision fork, and make that call
in writing before running Phase 2.
