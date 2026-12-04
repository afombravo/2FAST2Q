<div align="center">

[![Actively Maintained](https://img.shields.io/badge/Maintenance%20Level-Actively%20Maintained-green.svg)](https://gist.github.com/cheerfulstoic/d107229326a01ff0f333a1d3476e068d)
[![Run with Conda](https://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
![PyPI](https://img.shields.io/pypi/v/fast2q.svg)
[![Docker Pulls](https://img.shields.io/docker/pulls/afombravo/2fast2q)](https://hub.docker.com/r/afombravo/2fast2q)
[![Tests](https://github.com/afombravo/2FAST2Q/actions/workflows/test.yml/badge.svg)](https://github.com/afombravo/2FAST2Q/actions/workflows/test.yml)

</div>

# 2FAST2Q

2FAST2Q is a Python program for extracting and counting sequence features in FASTQ files. It was designed for CRISPRi-Seq and also supports tasks such as counting barcodes in Bar-seq experiments.

The program can extract multiple features from each read, match them to reference sequences with a configurable number of mismatches, and filter reads by Phred quality. Features can be extracted from fixed positions or from regions bounded by known sequences. 2FAST2Q provides both a graphical interface and a command-line interface.

- [2FAST2Q paper](https://peerj.com/articles/14041/)
- [CRISPRi-Seq protocol](https://www.nature.com/articles/s41596-021-00639-6)

2FAST2Q still operates as described, but like the Ship of Theseus it has been rebuilt piece by piece under the same name, so some interfaces and behaviour differ from the publications. This repository contains the source code, usage instructions and example data. This README describes the current version.

## Installation

2FAST2Q requires Python 3.10 or newer. 

### PyPI

```bash
python -m pip install fast2q
```

### Bioconda

```bash
conda install bioconda::fast2q
```

### Docker

Build the image from a copy of this repository (Docker must be installed):

```bash
git clone https://github.com/afombravo/2FAST2Q.git
cd 2FAST2Q
docker build -t 2fast2q .
```

From the folder with your data, start a container with that folder mounted at `/data`:

```bash
docker run -it -v "./:/data" 2fast2q
```

Inside the container, check that 2FAST2Q works with `2fast2q -t`, then run it as usual. To run a single command without opening a shell in the container, put it in quotes after `-c`:

```bash
docker run --rm -v "./:/data" 2fast2q -c "2fast2q -m 1"
```

The graphical interface does not work in Docker, so always give `2fast2q` at least one option (`2fast2q -c` runs with all defaults).

Instead of building it, you can download a ready-made image of the latest release from Docker Hub (`docker pull afombravo/2fast2q`) or GitHub (`docker pull ghcr.io/afombravo/2fast2q`), and use that name in place of `2fast2q` in the commands above.

### Singularity / Apptainer

On clusters without Docker, use the same image with Singularity or Apptainer (the commands are identical; replace `singularity` with `apptainer`). Download it once as a `.sif` file:

```bash
singularity pull 2fast2q.sif docker://afombravo/2fast2q:latest
```

Replace `latest` with a version (e.g. `3.0.0`) to always use that same version. If Docker Hub refuses the download (it limits anonymous downloads, which clusters can reach), use `docker://ghcr.io/afombravo/2fast2q:latest` instead. Then, from the folder with your data, check that 2FAST2Q works and run it:

```bash
singularity exec 2fast2q.sif 2fast2q -t
singularity exec 2fast2q.sif 2fast2q -m 1
```

Singularity gives the container access to your home folder and the current folder. For data elsewhere, add `--bind /path/to/data` (e.g. `singularity exec --bind /scratch/run1 2fast2q.sif 2fast2q -i /scratch/run1 -f /scratch/run1/guides.csv`). If you built the Docker image yourself, convert it with `singularity build 2fast2q.sif docker-daemon://2fast2q:latest`.

### Nextflow

2FAST2Q is also available as an [nf-core module](https://nf-co.re/modules/fast2q/):

```bash
nf-core modules install fast2q
```

## Quick start

Run the bundled example data to check the installation:

```bash
2fast2q --test
```

A successful run ends with the message `Test successful. 2FAST2Q is working as intended!`. Results are written to a timestamped folder in the current directory (or in `--output`). The warning that `sgRNA0850` and `sgRNA0867` share a sequence is expected as the bundled library contains that duplicate.

To start the graphical interface, run `2fast2q` without any options. To use the command line, provide the flags as needed:

```bash
2fast2q --input ./fastq --features ./guides.csv --output ./results
```

If you omit the input paths, 2FAST2Q looks for FASTQ files and, in count mode, a feature CSV in the current directory. The output is written to a new timestamped subdirectory. To run with every default on the command line, use `-c`:

```bash
cd ./my_screen      # the folder with both .fastq(.gz) files and the feature CSV
2fast2q -c
```

## Interfaces and workflow

The workflow diagram shows how 2FAST2Q extracts features from reads and counts them:

![2FAST2Q workflow](https://raw.githubusercontent.com/afombravo/2FAST2Q/main/graphical_workings.png)

## Operating modes

- **Count (`--mode count`, the default):** Assign reads to the reference features in a CSV file and count them.
- **Extract (`--mode extract`):** Extract sequences and count each distinct sequence without matching against a reference file. A feature CSV is not required.

In the graphical interface these are called *Counter* and *Extractor + Counter*.

## Command-line options

`2fast2q -h` lists every option. Every option has a long name, with the the most common ones also having a one-letter short form (e.g. `-m 1` is `--mismatches 1`).

### Common recipes

```bash
# Everything in the current folder (its FASTQ files and only .csv), all defaults
2fast2q -c

# Guides at the start of the read (the defaults): count exact matches
2fast2q -i ./fastq -f ./guides.csv -o ./results

# The same, also recovering reads with one sequencing error in the guide
2fast2q -i ./fastq -f ./guides.csv -o ./results --mismatches 1

# Guides located by their flanking sequences, allowing 1 mismatch in each flank
2fast2q -i ./fastq -f ./guides.csv -o ./results --upstream CACCG --downstream GTTTT \
        --upstream-mismatches 1 --downstream-mismatches 1

# Two features per read at fixed positions (guides written as A:B in the CSV)
2fast2q -i ./fastq -f ./pairs.csv -o ./results --start 0,30 --length 20

# No reference: extract and count every 20 bp sequence after a delimiter
2fast2q -i ./fastq -o ./results --mode extract --upstream CACCG --length 20
```

### Inputs and outputs

| Option | Default | What it does |
| --- | --- | --- |
| `-i`, `--input` | current folder | Folder with the sequencing files (every `.fastq` and `.gz` file in it), or a single file. |
| `-f`, `--features` | the only `.csv` in the current folder | Feature (guide) CSV. Not needed with `--mode extract`. |
| `-o`, `--output` | current folder | Output folder; a timestamped subfolder is created inside it. |
| `--name` | `compiled` | Base name of the output files. |
| `--keep-intermediate` | off | Keep the intermediate per-sample `_reads.csv` files. |

### Where the feature is in the read

| Option | Default | What it does |
| --- | --- | --- |
| `--start` | `0` | Start position (0-based). Comma-separate positions to extract several features per read, e.g. `0,30`. Ignored when delimiters are given. |
| `-l`, `--length` | longest guide (count) / `20` (extract) | Feature length in bp. Ignored when both `--upstream` and `--downstream` are given. |
| `--upstream` | none | Upstream delimiter: the feature starts right after it. Comma-separate one per feature. |
| `--downstream` | none | Downstream delimiter: the feature ends right before it. Comma-separate one per feature. |
| `--upstream-mismatches` / `--downstream-mismatches` | `0` | Mismatches allowed in the upstream / downstream delimiter. |
| `--upstream-min-quality` / `--downstream-min-quality` | `30` | Minimum Phred score of every base in the upstream / downstream delimiter. |

### Matching and filtering

| Option | Default | What it does |
| --- | --- | --- |
| `--mode` | `count` | `count`: count reads per reference feature. `extract`: extract and count every distinct sequence, no reference. |
| `-m`, `--mismatches` | `0` | Mismatches allowed between a read and a feature (count mode). `0` counts exact matches only. |
| `-q`, `--min-quality` | `30` | Minimum Phred score of every extracted feature base; a feature with a lower base fails (see [Multiple features per read](#multiple-features-per-read) for reads with several features). `0` turns the filter off. |

### Running

| Option | Default | What it does |
| --- | --- | --- |
| `-c`, `--cmd` | off | Use the command line without other options: run on the current folder with all defaults (`2fast2q` alone opens the graphical interface). |
| `-t`, `--test` | off | Run the bundled example data as a self-test (output in the current folder, or in `--output`). |
| `-p`, `--cpus` | available CPUs − 2 | Number of worker processes. Several files run in parallel; a single file is split between workers. |
| `--no-progress` | off | Hide the progress bar. |
| `--check-library` | | Check a feature CSV for features similar enough to compete for the same reads at `--mismatches`, then exit (see the tip under [Feature CSV](#feature-csv)). |
| `-v`, `--version` / `-h`, `--help` | | Print the version / list all options. |

### Options of 2FAST2Q 2.x

Version 3.0 renamed the options. The old names still work in 3.x: they are translated automatically (with a note). `-c` is only needed to run without any other option.

Two defaults changed: `--mismatches` is now `0` (2.x: `1`), and `--length` is now the longest guide (2.x: `20`). To reproduce a 2.x run that relied on the defaults, add `--mismatches 1 --length 20`.

| 2.x | 3.0 | 2.x | 3.0 |
| --- | --- | --- | --- |
| `--s` | `--input` | `--us` / `--ds` | `--upstream` / `--downstream` |
| `--g` | `--features` | `--msu` / `--msd` | `--upstream-mismatches` / `--downstream-mismatches` |
| `--o` | `--output` | `--qsu` / `--qsd` | `--upstream-min-quality` / `--downstream-min-quality` |
| `--fn` | `--name` | `--mo C` / `--mo EC` | `--mode count` / `--mode extract` |
| `--m` | `--mismatches` | `--cp` | `--cpus` |
| `--ph` | `--min-quality` | `--pb` | `--no-progress` |
| `--st` | `--start` | `--k` | `--keep-intermediate` |
| `--l` | `--length` | `-c` | `-c` (only needed without other options) |

## Input files

### FASTQ files

Pass the directory containing the sequencing files with `--input` (or a single file). 2FAST2Q processes every `.fastq` file and every gzip-compressed `.gz` file in that directory (e.g. `.fastq.gz`, `.fq.gz`, `.txt.gz`), one sample per file. The sample name is the file name without `.gz` and `.fastq`; two files that would get the same name stop the run with an error.

#### Paired-end reads

2FAST2Q reads single-end FASTQ files. For paired-end data:

- **Both reads cover the same feature** (e.g. a single-guide CRISPR screen sequenced from both ends): use only the read 1 (`R1`) files: put them in their own folder (every FASTQ file in the `--input` folder becomes a sample).
- **The features you need are spread over both reads** (e.g. a dual-guide library): merge each read pair into one read first, then run 2FAST2Q on the merged reads. For example, with [fastp](https://github.com/OpenGene/fastp):

  ```bash
  fastp -i sample_R1.fastq.gz -I sample_R2.fastq.gz --merge --merged_out merged/sample.fastq.gz
  2fast2q --input merged --features guides.csv --output results --start 0,40 --length 20
  ```

  The merged read is the whole sequenced fragment, read from the read 1 end, so give positions and delimiters as they appear in that orientation. Other read-merging tools (e.g. FLASH, PEAR, BBMerge) work as well.


### Feature CSV

Count mode requires a CSV with two columns: a feature name followed by its nucleotide sequence. The file may use commas, semicolons, or tabs as separators. A header line is detected and skipped, as are empty rows. Any other invalid sequence stops the run with the offending line number. File layout example:

```text
sgRNA0001,AATAGCATAGAAATCATACA
sgRNA0002,AGTGTTGATTTACCAACGTT
```

Feature names should be unique. If multiple names share the same sequence, only the first entry is used; if several sequences share a name, their counts are added up in the compiled table. Files saved as UTF-8 or by Excel on Windows are both read correctly. Sequences may contain A, C, G, T, and N (case-insensitive); any other character stops the run with the offending line number. An N in a guide always counts as one mismatch (even against an N in the read), so a guide with *k* Ns is only counted with `--mismatches` of at least *k*; 2FAST2Q warns at start-up about guides that can never be counted for this reason. Use `:` to separate multiple components of a feature (see [Multiple features per read](#multiple-features-per-read)).

> **Tip: check your guide library before counting.** Guides that differ by only a few bases compete for the same reads: with `--mismatches 1`, a read carrying one sequencing error can match two such guides equally well (it is then discarded as ambiguous) or match the wrong guide better. These guides end up with lower or less reliable counts, which is easy to mistake for a biological effect. 2FAST2Q lists every such pair in seconds:
>
> ```bash
> 2fast2q --check-library guides.csv --mismatches 1   # use the --mismatches you plan to count with
> ```
>
> It prints a summary and a table of the competing pairs: `mismatches` is the number of bases by which the two guides differ, and `risk` is what can happen to their reads at the `--mismatches` you checked (assigned to the wrong guide or discarded, or only discarded as a tie). `nested` marks a shorter guide that lies inside a longer one. On screen, the bases where two guides differ are highlighted in yellow and written in lowercase (e.g. `GGATGGCATTCTCCGaTCTC` / `GGATGGCATTCTCCGcTCTC`). Redirected to a file (`> pairs.tsv`), the file holds only the table, tab-separated and unmarked (the summary still goes to the screen). From Python, use `fast2q.check_library("guides.csv", max_mismatches=1)`.
>
> For example, checked for `--mismatches 1`, the D39V library bundled with 2FAST2Q has 18 competing pairs: 7 differ by a single base (e.g. `sgRNA0188` and `sgRNA0865`) and 11 by two bases. Interpret the counts of the listed guides with care, or count with fewer mismatches (`--mismatches`). See [Checking a guide library](#checking-a-guide-library-fast2qcheck_library) for details.

### Output directory

Pass the desired parent directory with `--output`. 2FAST2Q creates a timestamped subdirectory inside it.

## Feature extraction and matching

### Fixed positions

By default, 2FAST2Q extracts a feature starting at position 0. Set `--start` and `--length` to choose another position and length. Separate multiple start positions with commas; for example, `--start 0,20,50` extracts three feature components from each read. Features always have the full length: a read that ends before `start + length` yields no feature for that position.

In count mode, guides may have different lengths. If `--length` is omitted, 2FAST2Q extracts enough bases at each position to cover the longest guide component at that position. Each guide component is matched against a contiguous window in the corresponding extracted read component.

A guide (feature) component shorter than its extracted window can match at any offset inside it (the longest matching guide is preferred). Whether this happens is set by the length of the sequences at your input file. A window may be longer than a guide only if you include longer guides (without `--length`), set `--length` longer than the guide, or use delimiters that enclose more than the guide. With guides of a single length and no `--length`, the window equals the guide length and nothing shifts. Keep in mind that very short guides (e.g. 8-nt features) mixed in with larger guides and combined with mismatches can create big matching windows. This might, on occasion and by chance alone, match an unrelated read to the wrong guide. For 20-nt guides and more homogenous guide lengths such effect is negligible.

### Delimited positions

Use `--upstream` and/or `--downstream` to locate a feature relative to known sequences:

1. `--upstream ATCG --length 100` extracts the 100 bases after the upstream delimiter. Reads with fewer than 100 bases after it are not used.
2. `--downstream AATC --length 100` extracts the 100 bases before the downstream delimiter. Only delimiter matches with at least 100 bases in front of them are used.
3. `--upstream ATCG --downstream AATC` extracts the sequence between the two delimiters; `--length` is ignored. Reads where the delimiters are directly next to each other (an empty feature) are not used.
4. Use `--upstream-mismatches` and `--downstream-mismatches` to allow mismatches in the delimiters.

For multiple extraction positions, provide comma-separated delimiters in corresponding pairs. For example:

```bash
--upstream ATCG,GGTGG --downstream AATC,GCACAC
```

This searches for the pairs `ATCG`/`AATC` and `GGTGG`/`GCACAC`. Extracted components are joined with `:` before matching or counting.

### Multiple features per read

When several features are extracted from each read (several `--start` positions or delimiter pairs), each read is matched in two stages. What is provided in the feature CSV decides how reads are assigned.

**1. Full guides.** A guide with one `:`-separated component per extracted feature (e.g. `A:B` for two features) is a *full guide*. If every feature of a read was found at its full length and passed the quality filter, the read is first matched against the full guides, using the usual mismatch rules. A read that matches a full guide is counted for that guide only.

**2. Standalone guides (fallback).** A guide with a single component (e.g. `A`) is a *standalone guide*. Reads that match no full guide, or that have features which were not found or failed the quality filter, fall back to the standalone guides: each feature that passed is matched on its own against them. The read is assigned only when **exactly one** standalone guide matches. If features match different standalone guides, the read is not assigned, so a read is never counted twice. It is your decision to include the fallback guides in the CSV or not.

Examples with the feature file `A:B` (full guide), `A` and `B` (standalone guides), unless stated otherwise:

| read (two features) | full guide matches? | standalone result | counted for |
|---|---|---|---|
| `A` + `B`, both pass | yes | not tried | `A:B` |
| `A` + `C`, both pass | no | only `A` matches | `A` |
| `A` + `C`, both pass, and `A:C` is also a full guide | `A:C` matches | not tried | `A:C` |
| `A` + `C`, both pass, and `C` is also a standalone guide | no | `A` and `C` match | nothing (not aligned) |
| `A` passes, second feature low quality | cannot be tested | only `A` matches | `A` |
| second feature passes as `B`, first not found | cannot be tested | only `B` matches | `B` |

**Controlling the behaviour with the feature file:**

- *Count only complete combinations:* list only full guides (`A:B`, ...). Reads that do not match a full guide are not counted.
- *Also count reads in which a single feature can be identified:* add that feature as a standalone guide (`A`). It only receives reads that no full guide claims.
- *Keep a specific combination separate:* list it as its own full guide (`A:C`). Its reads then go to `A:C` instead of falling back to `A`.

For example, this feature file counts complete `A:B` pairs under `sgRNA0001.1`, and reads where only `A` can be identified under `sgRNA0001`:

```text
sgRNA0001.1,AAAACCCC:GGGGTTTT
sgRNA0001,AAAACCCC
```

Read statistics:

- **Aligned** (perfectly or with mismatches): the read was assigned in either stage.
- **Passed quality filtering but not aligned:** not assigned, although all its features passed.
- **Feature not found:** not assigned because a feature could not be extracted (a delimiter is missing, or the feature is cut off by the end of the read).
- **Did not pass quality filtering:** not assigned, and a feature failed the quality filter.

Any number of features can be extracted per read. A guide is counted only if it has either:

- At least one `:`-separated component per extracted feature (a full guide), or
- a single component (a standalone guide).

For example, with three features per read (`--start 0,20,40`), guides can be written `A:B:C` or `A`. A guide `A:B` can never be counted: it stays in the output with 0 reads, and 2FAST2Q warns about it at start-up. To count the `A:B` combination as well, do a separate run that extracts only those two features (e.g. `--start 0,20`) with `A:B` as a full guide; each run produces its own counts table.

Extract mode has no guides: a read is counted only when every feature passes.

### Matching rules

2FAST2Q uses Hamming distance, so it allows substitutions but not insertions or deletions. Mismatches are counted across the guide components. `N` always counts as a mismatch.

When several guides match, the guide with the fewest mismatches is preferred. If multiple guides match at the same mismatch count, the guide with the greatest total length is selected. If equally long guides remain tied, the read is treated as ambiguous and is not assigned. A tie is never resolved by allowing more mismatches or by falling back to a shorter guide. (With several features per read, a read that ties between full guides still goes to the standalone fallback; see [Multiple features per read](#multiple-features-per-read).)

In count mode, exact sequence seeds narrow the candidate guides before the Hamming-distance comparison. The seeds are only a pre-filter: every guide within the mismatch limit is guaranteed to be a candidate, so ambiguity is always detected. Characters other than A/C/G/T in reads are treated like N.

## Quality filtering and defaults

The default minimum Phred score is Q30. A Q30 base has a 0.1% estimated error probability. A feature fails when one of its bases is below the selected threshold, and a read with a failed feature is not counted (unless another feature identifies it, see [Multiple features per read](#multiple-features-per-read)); a base exactly at the threshold passes (with `--min-quality 30`, Q29 fails and Q30 passes). `--min-quality 0` disables the filter. Use `--min-quality`, `--upstream-min-quality`, and `--downstream-min-quality` to change the thresholds for features and delimiters.

By default, count mode counts exact matches only (`--mismatches 0`), so a read is never assigned to a guide it does not match exactly. Allowing one mismatch (`--mismatches 1`) also recovers reads with a sequencing error in the guide (usually a small fraction of the reads, as the Phred filter already removes most reads with errors), while ambiguous reads (equally close to several guides) are still discarded. Before raising `--mismatches`, check which guides could compete for reads with `2fast2q --check-library guides.csv --mismatches 1` (see [Feature CSV](#feature-csv)).

## Output files

At the end of a run, the output directory contains:

- `<name>.csv`: compiled feature counts across samples.
- `<name>_stats.csv`: run settings and one row per sample: running time; total reads; reads aligned without and with mismatches; reads that passed quality filtering but were not aligned; reads that did not pass quality filtering; reads where the feature was not found (no delimiter, or the read ends before the feature does; usually 0 without delimiters); and library metrics: the number of features with zero reads, the Gini index of reads per feature (0 = reads spread evenly over all features, 1 = all reads in one feature), and the median reads per feature.
- `<name>_read_summary.png`: reads per sample, and for each sample the share of reads aligned without mismatches, aligned with mismatches, not aligned, failing quality, and with no feature found.
- `<name>_reads_per_feature.png`: distribution of reads per feature in each sample (log scale), with the median and the middle 50% of features marked. Features with zero reads are counted in the library QC figure instead.
- `<name>_library_qc.png`: per sample, the percentage of features with zero reads, the Gini index and the median reads per feature. Low-coverage or skewed samples stand out here.
- `<name>_sample_correlation.png` (two or more samples): Pearson correlation between samples of log-transformed reads per million, to spot outliers and visually check if replicates agree. Samples are ordered by similarity (average-linkage clustering), so groups of similar samples appear as blocks along the diagonal. Values are printed in the cells for up to 12 samples. With more than 50,000 features (typically in extract mode) it uses the 50,000 most abundant.
- `multiqc/`: three small files that let [MultiQC](https://multiqc.info) include 2FAST2Q's results in its report (see [MultiQC report](#multiqc-report)).
- `<sample>_reads.csv`: intermediate per-sample count files. These are deleted by default. Use `--keep-intermediate` to keep them.

### MultiQC report

[MultiQC](https://multiqc.info) combines the QC results of many tools (FastQC, cutadapt, aligners, ...) into one interactive HTML report, and runs at the end of most nf-core pipelines. Every 2FAST2Q run writes three MultiQC files (`multiqc/<name>_*_mqc.json`), which MultiQC finds automatically. 2FAST2Q does not run MultiQC itself:

```bash
python -m pip install multiqc
multiqc path/to/2FAST2Q_output_<date> -o path/to/2FAST2Q_output_<date>
```

MultiQC writes `multiqc_report.html` and a `multiqc_data/` folder to the folder given with `-o` (or to the current folder without it). You can also point it at a folder that contains the outputs of other bioinformatic tools, and 2FAST2Q's results will appear alongside theirs.

2FAST2Q adds to the report:

- **General Statistics** columns: reads, % aligned, % failing quality, % with no feature found and Gini index per sample (% aligned with mismatches is available under *Configure columns*).
- **2FAST2Q: read fate**: a bar chart of how each sample's reads were distributed (aligned without or with mismatches, not aligned, failed quality, feature not found), switchable between counts and percentages.
- **2FAST2Q: library QC**: features with zero reads, Gini index and median reads per feature for each sample.

## Troubleshooting

Processing time depends on the data size, mismatch allowance, and computing power. 2FAST2Q uses multiprocessing, so avoid running other CPU-intensive programs at the same time if you want it to run faster. The progress bar shows how much of the input has been processed and the estimated time left.

On macOS, the graphical interface may remain open after processing completes. Check for the compiled CSV in the output directory to confirm completion, then close the interface if needed.

## Python API

`import fast2q` gives the same counting engine as the command line, without console output or timestamped folders. Problems raise `fast2q.Fast2QError`; non-fatal issues (e.g. duplicate guide names) are issued as `fast2q.Fast2QWarning`.

### Counting: `fast2q.count`

`count` starts worker processes, so, in a script, call it under `if __name__ == "__main__":`:

```python
from importlib.resources import files
import fast2q

if __name__ == "__main__":
    example = files("fast2q") / "data"  # example data bundled with 2FAST2Q
    result = fast2q.count(example / "example.fastq.gz", guides=example / "D39V_guides.csv", mismatches=1)

    print(result.samples)          # ['example']
    print(result.counts.shape)     # (features, samples) NumPy array; feature names in result.features
    print(result.stats[0]["reads"], result.stats[0]["aligned"])
```

- The first argument is a folder (every `.fastq` and `.gz` file in it), a single file, or a list of files; each file is one sample.
- `guides` is a CSV path, a `{name: sequence}` dictionary or a list of sequences. It is not needed with `mode="extract"`.
- Options use the same defaults as the command line (except `progress`, off by default): `mode` (`"count"` or `"extract"`), `mismatches`, `min_quality`, `start` (a position or a list of positions), `length`, `upstream`, `downstream`, `upstream_mismatches`, `downstream_mismatches`, `upstream_min_quality`, `downstream_min_quality`, `cpus` and `progress`. They can also be kept in a `fast2q.Settings` object and passed as `settings=`.
- `result.counts_df` and `result.stats_df` return the counts and the per-sample statistics as pandas DataFrames (pandas needs to be installed).
- `result.write("results/")` writes the usual output files (counts table, statistics, figures and MultiQC files) into a folder.

### Matching single sequences: `fast2q.GuideIndex`

```python
import fast2q

index = fast2q.GuideIndex({"g1": "AAAACCCC", "g2": "AAAACCCT", "g3": "GGGGTTTT"}, max_mismatches=1)

print(index.match("GGGGTTTA"))  # Match(name='g3', sequence='GGGGTTTT', mismatches=1)
print(index.match("AAAACCCA"))  # None: one mismatch from both g1 and g2, so ambiguous
```

Matching follows the counting rules (see [Matching rules](#matching-rules)). For several features per read, join them with `:`. Only the full guides are matched (the standalone fallback of [Multiple features per read](#multiple-features-per-read) is not applied).

### Checking a guide library: `fast2q.check_library`

```python
import fast2q

conflicts = fast2q.check_library({"a": "AAAACCCCGG", "b": "AAAACCCCGT", "c": "TTTTGGGGAA"}, max_mismatches=1)
for pair in conflicts:
    print(pair.name_a, pair.name_b, pair.mismatches, pair.risk)  # a b 1 wrong guide or discarded
```

Lists the guide pairs that can compete for the same reads when counting with `max_mismatches` (the `--mismatches` setting), closest pairs first. `mismatches` is the number of bases by which the two guides differ, and `risk` says what can happen to their reads: `"wrong guide or discarded"` when they differ by fewer than 2 × *m* bases (a read with errors can end up closer to the other guide), and `"discarded (tie)"` when they differ by exactly 2 × *m* (a read with *m* errors can be equally close to both and is then discarded, never assigned to the wrong guide). In variable-length libraries, `nested=True` marks a shorter guide found inside a longer one; such pairs never tie (the longest guide wins) and are always `"wrong guide or discarded"`. Running this analysis before sequencing helps choose `--mismatches` and spot problematic guides.

### Extracting features from single reads: `fast2q.Extractor`

```python
import fast2q

extractor = fast2q.Extractor(upstream="TAAAG", length=8)

print(extractor.extract("GGTAAAGACGTACGTTT"))                       # ACGTACGT
print(extractor.extract("GGTAAAGACGTACGTTT", "IIIIIII!IIIIIIIII"))  # None: a feature base below Phred 30
```

Takes the same position, delimiter and quality options as `count`, and applies the same rules (full-length features, Phred filters), which makes it handy for checking extraction settings on a few reads before a full run.

### Low-level helpers

`seq2bin`, `border_finder` and `sequence_tinder` remain available from `fast2q.fast2q`, for programs that search reads themselves:

```python
from fast2q.fast2q import border_finder, seq2bin, sequence_tinder

start = border_finder(seq2bin("GATTACA"), seq2bin("TACTGATTACAGCAC"), mismatch=1)
print(start)  # 4: GATTACA starts at index 4 of the read

read = b"TTCGCTAACGTACGTGGATCCAA"
flanks = {"upstream": "CGCTA", "downstream": "GGATC",
          "upstream_bin": [seq2bin("CGCTA")], "downstream_bin": [seq2bin("GGATC")],
          "miss_search_up": 0, "miss_search_down": 0,
          "quality_set_up": set("!\"#"), "quality_set_down": set()}
start, end = sequence_tinder(seq2bin(read, strict=False), b"I" * len(read), flanks)
print(read[start:end])  # b'ACGTACGT': the bases between the two flanks
```

- `seq2bin(sequence, strict=True)` takes a `str` or `bytes` and returns a `uint8` NumPy array with one code per base (A=0, C=1, G=2, T=3, N=4; lowercase is accepted). N is always counted as a mismatch. Unsupported characters raise `ValueError`; with `strict=False` (meant for reads) every other character is encoded as N instead, so it never raises.
- `border_finder(seq, read, mismatch, start_place=0)` takes two `seq2bin` arrays and returns the first index (an `int`) from `start_place` where `seq` matches the read with at most `mismatch` mismatches, or `None`.
- `sequence_tinder(read_bin, qual, param, i=0)` returns `(start, end)` of the bases between an upstream and a downstream flank, or `(None, None)` when a flank is not found or one of its bases has a quality character in its failing set. The first upstream match is used, and the downstream flank is searched after it; flanks side by side give `start == end`. `read_bin` comes from `seq2bin`, `qual` is the read's quality string as `bytes`, and `param` is a dictionary with exactly the eight keys above: `upstream` and `downstream` (the flank sequences), `upstream_bin` and `downstream_bin` (lists holding their `seq2bin` arrays), `miss_search_up` and `miss_search_down` (mismatches allowed in each flank) and `quality_set_up` and `quality_set_down` (the quality characters that fail, e.g. `set("!\"#")` for Phred below 3, or an empty set). Both flanks are expected. The dictionary is not modified.

## Citation and license

If you use 2FAST2Q, please cite:

Bravo AM, Typas A, Veening J. 2022. 2FAST2Q: a general-purpose sequence search and counting program for FASTQ files. *PeerJ* 10:e14041. <https://doi.org/10.7717/peerj.14041>

2FAST2Q is distributed under the GNU General Public License v3.0.
