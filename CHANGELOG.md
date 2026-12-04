# Changelog

## 3.0.1

### Faster
- Runs with `--upstream`/`--downstream` are 20–40% shorter, most of all when the delimiters allow no mismatches (10M reads: 28 s → 18 s in count mode), with identical results.
- Workers start in parallel instead of one after another: runs on several files or with several CPUs are about 1–3 s shorter (16 files, 19M reads at fixed positions: 17.1 s → 15.2 s).
- The reads-per-feature figure is drawn much faster for libraries with many features (the same figure).

### For library users
- `seq2bin`, `border_finder` and `sequence_tinder` (from `fast2q.fast2q`) are documented in the README with their arguments, including the eight keys of the `sequence_tinder` dictionary. With `fast2q.count`, they are kept stable within a major version.
- `binary_subtract` was removed in 3.0.0 and is not coming back.
- `seq2bin` is strict by default: characters other than A, C, G, T and N (either case) raise `ValueError`. Pass `strict=False` for reads, where every other character (including `\r` and `.`) is encoded as N and counts as a mismatch.

## 3.0.0

### Faster
- 3–15× faster than 2.8 with identical counts (6.7M reads: 2.3 min → 9 s).

### Changed (please read before upgrading)
- **Exact matching by default.** `--mismatches` now defaults to 0. Use `-m 1` for the previous behaviour.
- **Clearer option names** (`--input`, `--features`, `--output`, `--mismatches`, …), with short forms (`-i`, `-f`, `-o`, `-m`). `-c` is only needed to run with all defaults (`2fast2q -c`). Old options still work in 3.x; see the README for the full list.
- **`--fs` removed.** Splitting work across CPUs is automatic.
- **New figures** replace the old ones (the old plot files are no longer written).
- **Stricter, documented rules**, which can change counts in edge cases:
  - `--min-quality 30` now rejects Q29 bases.
  - Features cut short by the end of the read are not counted.
  - Empty features (delimiters side by side) are not counted.
  - Multi-feature reads: the full feature is matched first, and single features act as a fallback.
- **Python 3.10 or newer** is required.

### New
- QC figures: read summary, reads per feature, library QC (zero-count features, Gini index, depth), sample correlation.
- Extra columns in the stats file: reads where the feature was not found (no delimiter, or read too short; previously counted as failed quality), zero-count features, Gini index, median reads per feature.
- MultiQC support: run `multiqc` on the output folder.
- `2fast2q --check-library features.csv -m 1` finds guides close enough to compete for reads.
- Variable-length guides; the longest matching guide wins.
- Python API: `fast2q.count()`, `GuideIndex`, `check_library`, `Extractor`.
- One progress bar showing the time left.
- Docker images of each release (`docker pull afombravo/2fast2q`), also usable with Singularity/Apptainer.

### Fixed
- The graphical interface crashed when starting a run, and its window was cut off on Linux.
- Feature CSVs with header lines or empty rows load correctly, and errors report the line number.
- Machines with 4 CPU threads used only one core; cluster CPU allocations are now respected.
- Unexpected characters in reads no longer stop the run.
- A damaged `.gz` file no longer stops the run: it is counted up to the damage, with a warning.
- On Windows, saving the output to a log file (`2fast2q ... > log.txt`) no longer crashes.
- Invalid options (e.g. a delimiter with a typo) give a clear error instead of a crash, before any output is written.
- Output and input folders with `[` `]` in their name work (results were silently lost).
- Two files with the same sample name (e.g. `S1.fastq` and `S1.fastq.gz`) stop with an error instead of one being dropped.
- Guides sharing a name have their counts added up instead of partly lost.
- Feature CSVs saved by Excel on Windows or containing accents load correctly.
- The graphical interface's Reset button works.
- `2fast2q --check-library ... > pairs.tsv` saves just the table.
- On a server or in a container, `2fast2q` without options explains how to use the command line instead of crashing.
