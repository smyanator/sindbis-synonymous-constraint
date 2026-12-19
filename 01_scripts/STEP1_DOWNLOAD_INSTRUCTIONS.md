# Step 1: Rebuild the sequence set

You do this part by hand, in a browser. That is deliberate. You need to see the
data, make the inclusion decisions yourself, and be able to describe them in the
Methods section. Nobody can defend a dataset they did not assemble.

## Why the current set fails

From Step 0: 20 sequences, 99.957% median identity, collapsing to ONE cluster at
99.5%. Almost all are 2022 isolates from a single European outbreak. A codon
model needs substitutions to count, and there are almost none here.

## What you are looking for

Sindbis virus has multiple genotypes. The literature reports roughly **18%
nucleotide divergence** between the European/African lineage and the
Kyzylagach/XJ-160 lineage. That is roughly 400x more signal than what you have.

You want breadth on three axes:
- **Geography:** Europe, Africa (South Africa), Asia (China), Australia, Middle East
- **Time:** 1950s-60s originals through to the 2020s, not just one outbreak year
- **Genotype:** all available lineages, not just genotype I

Named lineages/strains worth hunting for specifically:

| Name | Why |
|---|---|
| AR339 / HR | The original prototype strain, reference NC_001547 |
| Ockelbo | Swedish lineage |
| Babanki | African lineage |
| Whataroa | New Zealand, Sindbis-like |
| Kyzylagach (LEIV-65A) | Genotype IV, Azerbaijan, maximally divergent |
| XJ-160 | Chinese, near-identical to Kyzylagach |
| SW6562 | Australian |
| South African isolates | Genotype I African branch |

## Exact procedure

### 1. Go to NCBI Virus
https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/virus

### 2. Search
In "Search by virus", type: `Sindbis virus` and select taxid **11034**.
(Verify the taxid on the page. Under current ICTV naming the species is
*Alphavirus sindbis*; the taxid is what matters for the query.)

### 3. Set filters
- **Sequence type:** Nucleotide
- **Nucleotide Completeness:** complete
- **Sequence length:** set a minimum around 10,000 nt

### 4. Record the counts before downloading
Write these three numbers into the lab notebook:
- Total nucleotide sequences for taxid 11034
- Sequences after the "complete" filter
- Sequences after the length filter

These numbers go in your Methods section. You cannot reconstruct them later.

### 5. Download
- Format: **FASTA**, nucleotide
- Also download the **CSV metadata** table (accession, length, country,
  collection date, host, genotype where present). You need this for the
  per-sequence table in the supplement.
- Save both into `00_raw_data/` with today's date in the filename, e.g.
  `sindbis_all_20261010.fasta` and `sindbis_metadata_20261010.csv`

### 6. If the complete-genome count is small
Also run the same search for these related viruses and save them separately
(do not merge yet; that is a decision for later with a reason written down):
Whataroa virus, Babanki virus, Kyzylagach virus, Ockelbo virus.

### 7. Record the exact query
In the lab notebook, write the literal search terms, every filter you set, and
the date and time of download. NCBI's contents change. Six months from now a
reviewer may get a different count, and your record is what explains why.

## Then run the validator

```bash
cd 01_scripts
python3 01_validate_dataset.py ../00_raw_data/sindbis_all_20261010.fasta | tee ../05_logs/01_validate_dataset_output.txt
```

It will tell you, with a hard pass/fail, whether the new set can support the
analysis. Decision thresholds are written into the script before you see the
data, which is the point.

## Also in Step 1: read the prior art

Read in full, and write your own summary in your own words into the notebook:

**Kutchko KM, et al. "Structural divergence creates new functional features in
alphavirus genomes." Nucleic Acids Research 46(7):3657-3670 (2018).
PMID 29361131. DOI 10.1093/nar/gky012.** Free full text in PubMed Central
(PMC6283419).

Questions to answer while reading:
1. What exactly is SHAPE-MaP and what does a reactivity value mean?
2. Which regions of SINV did they find structured?
3. What was the new nsP1 element, and how does it relate to the 51-nt CSE?
4. They say structures are not conserved between SINV and VEEV. What does that
   do to my assumption that constraint and structure coincide?
5. Is their SHAPE data available as a supplementary file or in a repository?
