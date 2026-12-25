# DeamTools

A Python command-line toolkit for deaminase-based chromatin accessibility analysis.

DeamTools counts C→T and G→A observations on either read orientation.
It merges overlapping mates and writes matched BigWig tracks of edit counts,
editable fragment coverage and editing ratios at reference C/G sites.
An optional Tn5 workflow counts the shifted 5′ ends of individual reads.

See the [online documentation](https://colabomics.github.io/deamTools/) for usage and examples.

## Installation

**Requirements:** Python ≥ 3.12, `samtools` (for indexing BAM/FASTA files).

```bash
pip install deamtools
# or
uv pip install deamtools
```

For development, clone the repository and use [uv](https://docs.astral.sh/uv/),
which builds the environment from the committed `uv.lock`:

```bash
git clone https://github.com/colabomics/deamTools.git
cd deamTools
uv sync --extra dev        # adds pytest, ruff, black, mypy
uv run pytest
```

## Quick start

```bash
# 1. Sort and index your BAM file
samtools sort -o sample.sorted.bam sample.bam
samtools index sample.sorted.bam

# 2. Index the reference FASTA
samtools faidx hg38.fa

# 3. Convert to BigWig
deamtools bam2bw \
    --bam sample.sorted.bam \
    --fasta hg38.fa \
    --out_dir results \
    --out_name sample
```

## Commands

### Global options

```
deamtools [--version] [--log_level LEVEL] <command>
```

| Option | Default | Description |
|---|---|---|
| `--version` | — | Print version and exit |
| `--log_level` | `INFO` | Verbosity: `DEBUG`, `INFO`, `WARNING`, or `ERROR` |

---

### `bam2bw` — BAM to BigWig

The quick start produces three files with the same covered reference C/G coordinates.

| Output | Meaning |
|---|---|
| `results/sample.count.bw` | Raw C→T and G→A edit counts |
| `results/sample.coverage.bw` | Eligible fragment observations, edited and unedited |
| `results/sample.ratio.bw` | Count / coverage, including positions with depth 1 |

Covered bases without edits have explicit zero counts and ratios. All three
tracks omit sites with no eligible coverage. The default base quality threshold
is 20. All MAPQ values pass, including 0. Unmapped, duplicate, QC-failed,
secondary and supplementary reads are excluded.

Use `--regions peaks.bed` to restrict analysis or `--threads 4` to parallelise.
For Tn5 cuts, run `deamtools bam2bw --bam sample.sorted.bam --event tn5 --out_dir results --out_name cuts`
to write `results/cuts.bw` without a FASTA.

Version 0.1.5 introduces the three-track output and removes the MAPQ and
coverage thresholds from `bam2bw`. See the
[migration guide](https://colabomics.github.io/deamTools/usage/bam2bw.html#migrating-from-0-1-4)
for changes from 0.1.4.

## Running tests

```bash
pytest                    # run all tests
pytest -v                 # verbose output
pytest tests/test_bam2bw.py  # run a specific test file
```

## License

MIT — see [LICENSE](LICENSE).
