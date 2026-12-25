# bam2bw

Write single-base BigWig tracks from a coordinate-sorted, indexed BAM.
The default `edit` event produces three matched tracks in one pass.
Use `--event tn5` for a single track of Tn5 insertion counts.

## Editing tracks

```bash
deamtools bam2bw --bam sample.bam --fasta hg38.fa \
    --out_dir results --out_name sample --threads 4
```

| File | Value at a covered reference C or G |
|---|---|
| `results/sample.count.bw` | Raw number of C→T or G→A observations |
| `results/sample.coverage.bw` | Number of eligible fragment observations, including unedited calls |
| `results/sample.ratio.bw` | Count divided by coverage at every positive depth |

All three tracks store entries at **the same positions**. Each position must
have a reference C or G and at least one passing A/C/G/T call. A reference
C with an observed A, for example, contributes to coverage only. A read N,
an insertion, a deletion or an unsequenced gap between mates contributes
nothing at that reference position.

| Example | Count | Coverage | Ratio |
|---|---:|---:|---:|
| C covered by three T and one C calls | 3 | 4 | 0.75 |
| G covered by a single A | 1 | 1 | 1 |
| G covered by five G calls | 0 | 5 | 0 |
| No passing call, or reference outside C/G | absent | absent | absent |

A covered, unedited position has an explicit zero in both count and ratio.
Missing entries include unobserved positions, non-editable reference bases
and positions outside selected regions. Treat missing coverage as zero
opportunities within the processed region. Leave the corresponding ratio
undefined. For a regional edit fraction, divide the sum of counts by the sum
of coverage across that region. A zero denominator gives no estimate.

### Counting rules

- Both C→T and G→A count on either read orientation.
- The two mates of a fragment contribute at most once per reference base.
  The higher base quality wins a disagreement. A tie between disagreeing
  bases removes that position from all three tracks.
- Single-end reads and passing mates without a passing partner count as
  one-record fragments. Coverage measures sequenced bases only.
- Both events exclude unmapped, duplicate, QC-failed, secondary and
  supplementary records. **All MAPQ values are eligible**, including 0.
  To select a MAPQ threshold, filter and index the input BAM upstream.

To compare whole-genome edit and coverage totals against [qc](qc.md), use
the same BAM and base quality threshold, disable subsampling and run
`qc --min_mapq 0`. The default QC mapping threshold remains 20. With QC
schema 2.0, compare with `editing.total_edits` and
`editing.total_opportunities`.

## Tn5 insertion track

```bash
deamtools bam2bw --bam sample.bam --event tn5 \
    --out_dir results --out_name sample_tn5
```

This produces `results/sample_tn5.bw`. Each eligible read contributes one
shifted 5′ end. A pair can contribute two cuts. Tn5 uses the same flag
filters as editing, does not open the FASTA and skips base-quality filtering
and mate merging. Only nonzero cut counts are stored.

| Coordinate convention | Forward shift | Reverse shift |
|---|---:|---:|
| Standard Tn5 | +4 | −5 |
| Raw 5′ bases | 0 | −1 |
| Already shifted coordinates | 0 | 0 |

The forward shift is relative to `reference_start`, the reverse shift to
the exclusive `reference_end`. With `--extend_size E`, a cut contributes to
the interval from E bases before to E bases after it, clipped to the
selected region. See the [algorithm](../algorithm.md) for the geometry.

## Parameters

| Argument | Default | Description |
|---|---|---|
| `--bam FILE` | required | Coordinate-sorted BAM with an index |
| `--fasta FILE` | required for edit | Reference FASTA with a matching .fai |
| `--out_dir DIR` | required | Output directory, created if needed |
| `--out_name NAME` | required | File prefix without an extension |
| `--chrom_sizes FILE` | BAM header | Tab-separated chromosome names and lengths |
| `--regions FILE` | whole genome | BED intervals, zero-based and half-open. Adjacent and overlapping intervals are merged |
| `--event` | `edit` | Either `edit` or `tn5` |
| `--min_baseq INT` | 20 | Minimum base quality for edits and coverage |
| `--forward_shift INT` | +4 | Forward Tn5 shift in bp |
| `--reverse_shift INT` | −5 | Reverse Tn5 shift in bp |
| `--extend_size INT` | 0 | Nonnegative Tn5 extension per side. Nonzero values are rejected for edits |
| `--threads INT` | 1 | Number of worker processes |

## Migrating from 0.1.4

Run the edit command once and select the file needed downstream. Existing
`<name>.bw` files from prior edit runs are left in place and can be stale.

| Former setting | Current workflow |
|---|---|
| `--mode count` or `--mode ratio` | Omit the option. Use `.count.bw` or `.ratio.bw`. Both come with `.coverage.bw` |
| `--min_mapq` | Pre-filter the BAM if needed. For example, `samtools view -b -q 20 -o q20.bam sample.bam` followed by `samtools index q20.bam` |
| `--min_coverage` | Use the coverage track to mask low-depth positions downstream |
| `--normalize` and `--scale_factor` | Apply custom scaling downstream to a separate copy of the raw counts |
| Edit-site extension | Smooth a separate copy downstream. Keep original counts paired with their coverage |

The [Python API](../api.md) follows the same output convention. Options
after `bed_path` are keyword-only.
