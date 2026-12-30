# OpaqsBamExtractor

<img src="docs/icon.png" width="96" align="right" alt="">

Reads a whole-genome BAM and writes your genotypes as a **23andMe-format text file**, at the
positions of a list you choose. It also writes a detailed quality report of the BAM.

Two Windows programs, written in Rust. Nothing else has to be installed: the BAM reader, the
pileup engine and BAQ are built in.

![The main window](docs/screenshot_gui.png)

> **Not a medical device.** For research, education and personal use. Confirm any result that
> matters for health with a clinical laboratory test. No warranty.

## What it does

- **Extract**: for each position of a SNP list, it piles up the reads of the BAM and writes the
  genotype (`rsid  chromosome  position  genotype`). Indel rows can be included (`I`/`D`).
- **Analyze BAM (QC)**: sequencing platform, aligner, read length, insert size, base qualities,
  coverage per chromosome, sex from the coverage of X and Y.
- **Check the result**: compare the output with another 23andMe-format file of the same person,
  with a variant caller's VCF of the same sample, or with the parents' files (Mendelian check).
- Every run writes an evidence file (depth, allele counts, the reason for each no-call) and a
  provenance file (inputs, settings, version).

## Getting started

1. Download `OpaqsBamExtractor.exe` and `OpaqsBamExtractor_Setup.exe` from the release page and
   put them in one folder.
2. Start `OpaqsBamExtractor_Setup.exe` and download the reference of your BAM's build (GRCh37
   or GRCh38) and, if you want the large list, dbSNP common of that build. It indexes them
   itself. It is a downloader, not an installer.
3. Start `OpaqsBamExtractor.exe`, choose your BAM, the reference and a SNP list, and press
   **Extract 23andMe**.

What you need:

- Windows 10 or later, 64 bit.
- A coordinate-sorted BAM with its index (`.bai`). **GRCh37 / hg19 and GRCh38 / hg38** are
  recognised from the chromosome lengths; the names may be `1` or `chr1`. A BAM of another
  build is read too, see *Limits*.
- The reference and the SNP list of the same build as the BAM. The program checks both and
  says so when they do not match.
- About 2 GB of disk for the reference and dbSNP.

## The SNP list

The program reads only the positions on a list.

| Choice | What it is |
|---|---|
| dbSNP common (~38M) | The public list of common variants. Setup downloads it. |
| My own list | Any 23andMe-format file (for example an array result, to get the same positions from your BAM) or a VCF. |

## Command line

The window runs the same program with arguments; everything is available in a terminal too.

```
OpaqsBamExtractor.exe bamqc       --bam sample.bam
OpaqsBamExtractor.exe extract     --bam sample.bam --ref hs37d5.fa.gz --template list.txt --out out.txt
OpaqsBamExtractor.exe validate    out.txt other_23andme_file.txt
OpaqsBamExtractor.exe doublecheck out.txt --compare other.txt --dragen caller.vcf.gz
OpaqsBamExtractor.exe trio        out.txt father.txt mother.txt
OpaqsBamExtractor.exe pileup      --bam sample.bam --ref hs37d5.fa.gz --sites sites.txt [--baq]
OpaqsBamExtractor.exe faidx       reference.fa.gz
```

`--help` after any command lists its options. `extract` takes among others `--include-indels`,
`--chroms 21,22,X`, `--sex`, `--resume` and `--baq`.

## How good are the genotypes

Scored against the Genome in a Bottle truth set (HG002, v4.2.1) on the public 60x Illumina BAMs
of that sample, at every dbSNP and truth position inside the confident regions (about 500,000
rows per chromosome). The calling rules were tuned on chromosome 21 of GRCh37; chromosome 22 and
all of GRCh38 were not used for tuning.

| | GRCh37 chr21 | GRCh37 chr22 | GRCh38 chr21 | GRCh38 chr22 |
|---|---|---|---|---|
| SNV rows called wrong | 0.029 % | 0.067 % | 0.048 % | 0.057 % |
| Carried indels (one copy) called wrong | 0.54 % | 0.66 % | 0.60 % | 0.69 % |
| Carried indels (two copies) called wrong | 0.75 % | 0.93 % | 0.77 % | 0.86 % |
| Indel rows not carried, called wrong | 0.02 % | 0.06 % | 0.02 % | 0.05 % |

Percentages are of the rows that got a call (version 2.4.0). Rows the program refuses to call
(too few reads, unclear evidence) are written as `--` with the reason in the evidence file: 0.1
to 0.9 % of the SNV rows in these runs, most of them on GRCh38 chromosome 21 at places where no
read maps well, and 1.3 to 1.6 % of the indel rows. An indel counts as the same indel wherever
along a repeat it is written, in the program and in the scoring.

How indels are read (since 2.4.0): an aligner may write a change at another place of a repeat
than the list does, so each read's stretch around the row is compared as a sequence with the
row's alleles. A read that shows the row's change elsewhere in the repeat counts as carrying it.
When reads show, right beside the row, an indel that no listed row explains, the row is not
called "not carried": it becomes a no-call (`nearby-indel`).

The pileup engine itself follows `samtools mpileup` (htslib 1.24 rules): on a 30x genome its
base columns were identical to samtools at all 37.9 million listed sites, and with `--baq`
identical to samtools 1.24 and 1.25 on generated and real reads. The test suite compares against
a real samtools (`tests/differential.rs`).

## Limits

- The accuracy figures are from chromosomes 21 and 22. X and Y, where the build's own regions
  decide between one copy and two, have tests on generated data only.
- A build other than GRCh37 and GRCh38 is read, but where X pairs with Y is not known for it:
  in a male all of X is then read as one copy.
- It genotypes known positions; it does not discover new variants.
- Between 5 and 9 in 1,000 carried insertions and deletions are still called wrong, most of them
  where the aligner shows the change as mismatches or where few reads map. Callers that
  reassemble the reads around an indel can do better there.
- BAQ is off by default: it is much slower and was less concordant on the data it was measured on.

## Building from source

```
cargo build --release
cargo test
```

Rust 1.99 or later. The tests that compare with samtools are skipped unless `OPAQS_SAMTOOLS`
names a folder with samtools 1.24 or 1.25 (see the head of `tests/differential.rs`).

## Licence

**Source-available, free for noncommercial use**: the
[PolyForm Noncommercial License 1.0.0](LICENSE). Personal use, research, education and other
noncommercial purposes are free.

**Commercial use needs a paid licence.** Contact: opaqlabs@icloud.com

Copyright (C) 2026 Opaq. The work of others that this program builds on, and their terms, are in
[THIRD-PARTY-LICENSES.txt](THIRD-PARTY-LICENSES.txt). BAQ comes from
[OpaqsRustySamtools](https://github.com/OpaqWorks/opaqs-rusty-samtools), a Rust port of samtools
and htslib (MIT).

23andMe is a trademark of its owner. This project is not affiliated with, endorsed by or
connected to 23andMe, Inc.; the name is used only to describe a file format.
