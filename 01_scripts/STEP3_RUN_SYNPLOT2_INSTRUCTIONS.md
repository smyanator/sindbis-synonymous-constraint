# STEP 3: obtain and run synplot2, then compute the power table

Written 2026-11-09. Answers the open question in correspondence with Andrew Firth (not included here)
("Where should I get the current synplot2 from?") without needing Firth to reply.

---

## 1. Where synplot2 is

**https://github.com/AndrewFirth12/synplot2** — public, GPL-3.0 on the repo, 4 commits.
Everything is inside `SynPlot2.zip`; the README.md on the repo front page is only a
one-line description plus the citation.

Cite as: Firth AE (2014) "Mapping overlapping functional elements embedded within the
protein-coding regions of RNA viruses." *Nucleic Acids Res* 42:12425-39. PMID 25326325.

### LICENSING, read before you commit anything

The README inside the zip carries Firth's own terms, which are stricter than the repo's
GPL label:

> "permission is granted to anyone to use this software for academic purposes only. The
> user is prohibited from re-distributing the software without permission from the author."

So: **do not commit `synplot2.cxx` or the zip into this repo.** Keep it outside the
project folder, and reference it by URL and citation in the methods. Academic use is
covered; redistribution is not.

---

## 2. Install it

### The Mac toolchain is BROKEN as of 2026-11-09, so this is not the route

Attempted and failed. Recorded so it is not retried blindly:

```
ld: tapi error: malformed file
/Library/Developer/CommandLineTools/SDKs/MacOSX27.0.sdk/usr/lib/libSystem.B.tbd:4:20:
error: unknown architecture
       arm64e.x1-macos, arm64e.x1-maccatalyst ]
```

`which -a ld g++ clang++` returns only `/usr/bin/...`, so conda was not the cause. The
SDK's own `.tbd` stubs declare an `arm64e.x1` architecture that this linker's tapi parser
does not recognise, i.e. the Command Line Tools SDK and the linker are mismatched.
`xcrun clang++` fails identically. `-Wl,-ld_classic` gets further by skipping the
malformed stubs, and then every libSystem and libc++ symbol is undefined, which confirms
the stubs are simply unreadable.

Fixes for later, when a working Mac toolchain is wanted for its own sake:

```bash
ls /Library/Developer/CommandLineTools/SDKs/        # is there an older, intact SDK?
g++ -isysroot /Library/Developer/CommandLineTools/SDKs/MacOSX<older>.sdk -o synplot2 synplot2.cxx
sudo xcode-select -s /Applications/Xcode.app        # if full Xcode is installed, use ITS SDK
sudo rm -rf /Library/Developer/CommandLineTools && sudo xcode-select --install   # last resort
conda install -c conda-forge clangxx_osx-arm64      # self-contained toolchain with its own SDK
```

### The route that WORKED: compile in the device_bash Linux VM

The VM has g++ 11.4.0 and mounts the project folder, so it can compile and run synplot2
directly on the project's own files. Done 2026-11-09.

The source lives in `99_vendor_synplot2/`, which is **gitignored**, because Firth's README
prohibits redistribution without his permission:

> "permission is granted to anyone to use this software for academic purposes only. The
> user is prohibited from re-distributing the software without permission from the author."

```bash
cd 99_vendor_synplot2 && g++ -O2 -o synplot2 synplot2.cxx
```

**Verified against his shipped example**: both `synplot_data.txt` and `synplot_plot.txt`
came back byte-for-byte identical to `EXAMPLE_Output/`. The binary is trustworthy.

### The original Mac instructions, kept for when the toolchain is fixed

#### (on the Mac, in Terminal)

```bash
cd /tmp                           # anywhere OUTSIDE the repository
curl -LO https://github.com/AndrewFirth12/synplot2/raw/master/SynPlot2.zip
unzip SynPlot2.zip
cd SynPlot2
g++ -o synplot2 synplot2.cxx      # on macOS g++ is clang++; it compiles fine
mkdir -p ~/bin && cp synplot2 ~/bin
echo $PATH                        # confirm ~/bin is on it; if not, add it
```

`curl -LO` follows redirects (`-L`) and saves under the remote filename (`-O`).

**Verify against his shipped example before touching your own data.** This is the
difference between knowing the binary works and assuming it:

```bash
cd EXAMPLE/Input
synplot2 pairs.txt
diff synplot_data.txt ../Output/synplot_data.txt
diff synplot_plot.txt ../Output/synplot_plot.txt
```

Both diffs silent means your build reproduces his published output exactly. Record that
in your lab notebook; it is a reproducibility datapoint worth having.

---

## 3. Your codon alignments are ALREADY in the required format

Verified 2026-11-09. synplot2's README demands a codon alignment, not a nucleotide
alignment: length a multiple of 3, gaps only as `---` in the zero frame, produced by
translate / align / back-translate. It recommends EMBOSS `tranalign` for the
back-translation.

**You do not need EMBOSS.** Script 22 already did exactly that, and the output passes
every one of synplot2's requirements:

| partition | length | %3 | codons with 1-2 gaps | back-translation |
|---|---|---|---|---|
| nsP123 | 6015 | 0 | 0 | 73/73 exact |
| nsP4 | 1848 | 0 | 0 | 73/73 exact |
| structural | 3756 | 0 | 0 | 73/73 exact |

This is a payoff from fixing the frameshift problem properly rather than patching it.

---

## 4. Build the input directories

```bash
for g in nsP123 nsP4 structural; do
  python3 -I 01_scripts/29_prep_synplot2_input.py \
      --aln  02_intermediate/fresco_STRICT/$g/$g.codon.fasta \
      --tree 02_intermediate/fresco_STRICT/$g/$g.treefile \
      --out  02_intermediate/synplot2_STRICT/$g
done
```

Already run 2026-11-09. Produced 65, 49 and 63 sequence files plus a `pairs.txt` of 65,
49 and 63 pairs respectively. Format verified: no tabs, no leading or trailing
whitespace, exactly 2 space-separated fields per line, no trailing newline, and the tour
closes (last line's second sequence equals the first line's first sequence).

**Why the dereplicated set and not all 73.** Firth's README warns in capitals: *"Avoid
putting extra sequence pairs in the pairs file, or the p-values will be artificially
inflated!"* An exact duplicate adds a pair contributing no substitutions while still
adding expected counts. Using 65/49/63 also keeps synplot2 and FRESCo on identical taxon
sets, which is the point of running his power calculation against your scans. State this
choice in the methods.

**Why pairs.txt is an Euler tour.** Each branch must be crossed exactly twice, which
synplot2 corrects for. Pairing consecutive leaves in the tree's ladder order and closing
the loop gives n pairs for n leaves and crosses every branch exactly twice. Confirmed
against Firth's example: 7 sequences, 7 rows in his `synplot_data.txt`.

---

## 5. Run it

### A pitfall that cost a silent wrong answer: pairs.txt must end in a newline

Found and fixed 2026-11-09. Script 29 originally omitted the final newline, reading the
README's *"no white space at the beginning or end of the line, or at the beginning or end
of the file"* as forbidding the line terminator. It does not; that clause forbids spaces
and tabs. Firth's own `EXAMPLE/Input/pairs.txt` ends with `0x0a`.

Without the terminator synplot2 never closes the last line and **silently drops the final
pair**: 64 processed instead of 65, 48 instead of 49, 62 instead of 63. No error, no
warning. And it is not cosmetic: the last pair is the one that closes the Euler tour, so
losing it means one branch of the tree is crossed ONCE instead of twice, which breaks the
exactly-twice property synplot2 corrects for and biases every expected count, hence R,
hence the whole power table.

**Always check that the count of "Processing sequence pair" lines equals the leaf count.**

```bash
tail -c1 pairs.txt | xxd -p        # must print 0a
```

### Current state, run 2026-11-09 after the fix

| partition | taxa | pairs processed | data rows | plot rows | codons | convergence |
|---|---|---|---|---|---|---|
| nsP123 | 65 | 65 | 65 | 2005 | 2005 | all 0 |
| nsP4 | 49 | 49 | 49 | 616 | 616 | all 0 |
| structural | 63 | 63 | 63 | 1252 | 1252 | all 0 |

All three clean. `synplot_plot.txt` exists for every partition and R is now computable.

### Command


```bash
for g in nsP123 nsP4 structural; do
  ( cd 02_intermediate/synplot2_STRICT/$g && synplot2 pairs.txt ) \
    | tee 05_logs/synplot2_${g}_$(date +%Y%m%d).txt
done
```

The `( ... )` subshell means the `cd` does not persist, so each iteration starts from the
project root.

Two outputs per gene. `synplot_data.txt` is per-pair diagnostics; **column 10 is a
convergence flag and must be 0 on every row.** `synplot_plot.txt` is the per-codon file:

```
col 1  codon number (alignment coordinates)
col 2  obs     observed substitutions, summed over pairs
col 3  exp     expected substitutions, summed over pairs
col 4  stddev  standard deviation estimated from the null model
```

That is byte-for-byte the format `28_firth_power_zscore.csh` wants as
`synplot_out.plot`. Note Firth's own docs name the file two ways: the README calls it
`synplot_out.plot` while the program writes `synplot_plot.txt`. Same file.

---

## 6. Compute the power table, before looking at any result

```bash
cd 02_intermediate/synplot2_STRICT/nsP123
cp synplot_plot.txt synplot_out.plot
csh ../../../01_scripts/28_firth_power_zscore.csh
cat zscore_by_obsexp_and_window.txt
```

Rows are windows 5, 9, 15, 25, 45. Columns are obs/exp 0.2, 0.5, 0.7, 0.9. Values are
the mean z-score expected for a feature of that width at that level of synonymous
reduction.

This reads only columns 3 and 4. **Column 2, the observed count, is never touched**, so
running it reveals nothing about where signal sits and it belongs in the signed plan
before unblinding. That is what Firth meant by computable in advance.

### The one number, and a reference point

Everything reduces to `R = mean expected per codon / RMS sd per codon`, giving
`z(w, obs/exp) = sqrt(w) * R * (1 - obs/exp)`. The required-R table at z = 2 and z = 3
is in the header of script 28.

**Calibration from Firth's own shipped example**, computed 2026-11-09 from
`EXAMPLE/Output/synplot_plot.txt` (7 flavivirus genomes, 3441 codons):

```
mean expected = 1.6238   RMS sd = 0.9129   R = 1.7787
```

His example is a **between-species** comparison across a flavivirus clade, so it is far
more divergent than a within-species SINV set. Expected synonymous substitutions per
codon rise with divergence and R rises with them, so **R for STRICT should be expected to
come in below 1.78.** Treat 1.78 as a generous reference ceiling, not a prediction; R
depends on the specific alignment, tree and taxon count.

Read that against the required-R table and note what it already implies. At z = 3, window
9 with obs/exp 0.7 needs R = 3.33, and window 15 with obs/exp 0.7 needs R = 2.58. Firth's
own highly divergent example does not reach either. Your candidate hairpins are 6-13
codons.

**Do not pre-commit to that conclusion.** Compute your own R, declare your target z in
the signed plan first, then read the verdict off the table. But know before you start
which way it is likely to point, because that is what the pre-registration is for.

---

## 7. Order of work

1. compile synplot2, verify against his EXAMPLE, note it in the notebook
2. run synplot2 on all three partitions, check the convergence flag is 0 everywhere
3. declare target z in the analysis plan (not included here), then sign and date it
4. compute R and the power table for each partition
5. only then unblind: TF gate at window 25, primary at window 15
