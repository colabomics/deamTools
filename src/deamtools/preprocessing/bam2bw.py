"""Write matched fragment-level edit tracks or read-level Tn5 cuts."""

from __future__ import annotations

import logging
import os
from collections.abc import Sequence
from contextlib import ExitStack
from dataclasses import dataclass
from functools import partial
from tempfile import TemporaryDirectory

import numpy as np
import pyBigWig
import pysam

from deamtools.utils import (
    _load_regions,
    get_chrom_sizes_from_bam,
    get_chrom_sizes_from_file,
    iter_fragments,
    merge_fragment_bases,
    run_jobs,
)

logger = logging.getLogger(__name__)

_ACGT = frozenset("ACGT")
EVENT_EDIT = "edit"
EVENT_TN5 = "tn5"
EVENTS = (EVENT_EDIT, EVENT_TN5)
DEFAULT_FORWARD_SHIFT = 4
DEFAULT_REVERSE_SHIFT = -5

# Bound dense worker arrays as well as the temporary Python lists for pyBigWig.
_MAX_BATCH_SPAN = 2_000_000
_WRITE_CHUNK = 65_536
_BATCHES_PER_WORKER = 8


@dataclass(frozen=True, slots=True)
class _Window:
    """A disjoint output slice and its original BED/chromosome bounds."""

    chrom: str
    start: int
    end: int
    region_start: int
    region_end: int


@dataclass(slots=True)
class _Signal:
    window: _Window
    counts: np.ndarray
    coverage: np.ndarray | None = None  # absent for Tn5


def _passes_filters(read: pysam.AlignedSegment) -> bool:
    """Keep mapped primary records at every MAPQ, including zero."""
    return not (
        read.is_unmapped
        or read.is_duplicate
        or read.is_qcfail
        or read.is_secondary
        or read.is_supplementary
    )


def _tn5_cut_site(
    read: pysam.AlignedSegment,
    forward_shift: int = DEFAULT_FORWARD_SHIFT,
    reverse_shift: int = DEFAULT_REVERSE_SHIFT,
) -> int | None:
    """Shift a read's 5' end, using the exclusive end on reverse reads."""
    if read.is_reverse:
        end = read.reference_end
        return None if end is None else end + reverse_shift
    return read.reference_start + forward_shift


def _get_cut_count(
    bam: pysam.AlignmentFile,
    window: _Window,
    extend_size: int,
    forward_shift: int,
    reverse_shift: int,
) -> np.ndarray:
    """Count shifted read ends, clipping extension only at real region edges."""
    start, end = window.start, window.end
    counts = np.zeros(end - start, dtype=np.uint32)
    # A shifted or extended cut can affect a neighbouring output slice. Read
    # enough context for those contributions, retaining the original BED rule.
    pad = extend_size + max(abs(forward_shift), abs(reverse_shift + 1))
    lo = max(window.region_start, start - pad)
    hi = min(window.region_end, end + pad)
    for read in bam.fetch(window.chrom, lo, hi):
        if not _passes_filters(read):
            continue
        cut = _tn5_cut_site(read, forward_shift, reverse_shift)
        if cut is None or not window.region_start <= cut < window.region_end:
            continue
        left = max(start, cut - extend_size)
        right = min(end, cut + extend_size + 1)
        if left < right:
            if extend_size:
                counts[left - start : right - start] += 1
            else:
                counts[cut - start] += 1
    return counts


def _get_edit_count(
    bam: pysam.AlignmentFile,
    fasta: pysam.FastaFile,
    window: _Window,
    min_baseq: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Count edits and eligible observations in the same merged fragments."""
    chrom, start, end = window.chrom, window.start, window.end
    counts = np.zeros(end - start, dtype=np.uint32)
    coverage = np.zeros_like(counts)
    ref_seq = fasta.fetch(chrom, start, end).upper()
    if len(ref_seq) != end - start:
        raise ValueError(
            f"Reference shorter than requested interval {chrom}:{start}-{end}"
        )
    reads = (r for r in bam.fetch(chrom, start, end) if _passes_filters(r))
    for fragment in iter_fragments(reads, coordinate_sorted=True):
        bases = merge_fragment_bases(fragment, min_baseq, start, end)
        for pos, base in bases.items():
            idx = pos - start
            ref = ref_seq[idx]
            if ref not in ("C", "G") or base not in _ACGT:
                continue
            coverage[idx] += 1
            if (ref == "C" and base == "T") or (ref == "G" and base == "A"):
                counts[idx] += 1
    return counts, coverage


def _signal_for_batch(
    bam_path: str,
    fasta_path: str | None,
    windows: Sequence[_Window],
    min_baseq: int,
    extend_size: int,
    event: str,
    forward_shift: int,
    reverse_shift: int,
) -> list[_Signal]:
    """Open each input once per batch in the process doing the counting."""
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        if event == EVENT_TN5:
            return [
                _Signal(
                    w, _get_cut_count(bam, w, extend_size, forward_shift, reverse_shift)
                )
                for w in windows
            ]
        if fasta_path is None:
            raise ValueError("Counting edits requires the reference FASTA")
        with pysam.FastaFile(fasta_path) as fasta:
            return [
                _Signal(w, *_get_edit_count(bam, fasta, w, min_baseq)) for w in windows
            ]


def _batch_regions(
    regions: Sequence[tuple[str, int, int]], workers: int
) -> list[list[_Window]]:
    """Split long intervals and pack adjacent work in reference order."""
    total = sum(end - start for _, start, end in regions)
    target = 1 if workers <= 1 else workers * _BATCHES_PER_WORKER
    goal = max(1, min(_MAX_BATCH_SPAN, -(-total // target)))
    batches: list[list[_Window]] = []
    current: list[_Window] = []
    span = 0
    for chrom, lo, hi in regions:
        for start in range(lo, hi, _MAX_BATCH_SPAN):
            end = min(hi, start + _MAX_BATCH_SPAN)
            width = end - start
            if current and span + width > goal:
                batches.append(current)
                current = []
                span = 0
            current.append(_Window(chrom, start, end, lo, hi))
            span += width
    if current:
        batches.append(current)
    return batches


def _write_signal(tracks: dict, signal: _Signal) -> None:
    """Write identical coordinates in all three edit files, including true zeros."""
    window, counts, coverage = signal.window, signal.counts, signal.coverage
    support = counts if coverage is None else coverage
    for first in range(0, len(counts), _WRITE_CHUNK):
        idx = np.flatnonzero(support[first : first + _WRITE_CHUNK]) + first
        if not idx.size:
            continue
        starts = (idx + window.start).tolist()
        values = counts[idx]
        tracks["count"].addEntries(
            window.chrom, starts, values=values.astype(float).tolist(), span=1
        )
        if coverage is not None:
            depth = coverage[idx]
            tracks["coverage"].addEntries(
                window.chrom, starts, values=depth.astype(float).tolist(), span=1
            )
            tracks["ratio"].addEntries(
                window.chrom, starts, values=(values / depth).tolist(), span=1
            )


def run_bam2bw(
    bam_path: str,
    fasta_path: str | None,
    out_dir: str,
    out_name: str,
    chrom_sizes_path: str | None = None,
    bed_path: str | None = None,
    *,
    min_baseq: int = 20,
    extend_size: int = 0,
    threads: int = 1,
    event: str = EVENT_EDIT,
    forward_shift: int | None = None,
    reverse_shift: int | None = None,
) -> None:
    """Write per-base editing counts, ratios and coverage or Tn5 insertion counts.

    Parameters
    ----------
    bam_path : str
        Coordinate-sorted, indexed BAM. Mapped primary reads of any MAPQ are
        eligible, excluding duplicates and QC failures.
    fasta_path : str or None
        Indexed reference FASTA for edits. Pass None for Tn5.
    out_dir, out_name : str
        Output directory and filename prefix. Editing writes .count.bw,
        .ratio.bw and .coverage.bw. Tn5 writes .bw.
    chrom_sizes_path : str, optional
        Two-column chromosome sizes file. Defaults to BAM header sizes.
    bed_path : str, optional
        Limit processing to merged BED intervals. Defaults to all contigs.
    min_baseq : int, default 20
        Minimum base quality for both edits and coverage. Ignored for Tn5.
    extend_size : int, default 0
        Tn5 only. Extend each shifted cut this many bases in either direction.
    threads : int, default 1
        Number of worker processes.
    event : {"edit", "tn5"}, default "edit"
        Select the three edit tracks or the single read-end track.
    forward_shift, reverse_shift : int, optional
        Tn5 offsets from the forward start and exclusive reverse end
        (defaults +4 and -5). Use 0 and -1 for unshifted 5' ends.

    Returns
    -------
    None
        Writes BigWig files to disk.

    Notes
    -----
    At reference C/G sites each merged fragment with a passing A/C/G/T call
    contributes one unit of coverage. C to T and G to A contribute one edit
    regardless of orientation. All three edit tracks store the same positions
    with positive coverage. Unedited observations have count and ratio zero.
    Unobserved and non-editable positions have no entry.
    """
    if event not in EVENTS:
        raise ValueError(f"event must be one of {', '.join(EVENTS)}, got {event!r}")
    if event == EVENT_EDIT and fasta_path is None:
        raise ValueError("event='edit' requires an indexed reference FASTA")
    if extend_size < 0:
        raise ValueError("extend_size must be non-negative")
    if event == EVENT_EDIT and extend_size:
        raise ValueError("extend_size applies to event='tn5' only")
    if event == EVENT_EDIT and (forward_shift is not None or reverse_shift is not None):
        logger.warning(
            "--forward_shift/--reverse_shift apply to --event tn5 only; ignored"
        )
    if chrom_sizes_path is None:
        with pysam.AlignmentFile(bam_path, "rb") as bam:
            chrom_sizes = get_chrom_sizes_from_bam(bam)
    else:
        chrom_sizes = get_chrom_sizes_from_file(chrom_sizes_path)

    header = list(chrom_sizes.items())
    if bed_path is None:
        regions = [(chrom, 0, size) for chrom, size in header]
    else:
        order = {chrom: i for i, chrom in enumerate(chrom_sizes)}
        regions = [
            (str(c), max(0, int(s)), min(int(e), chrom_sizes[c]))
            for c, s, e in _load_regions(bed_path).itertuples(index=False, name=None)
            if c in chrom_sizes and s < chrom_sizes[c] and e > 0
        ]
        regions.sort(key=lambda r: (order[r[0]], r[1]))
    batches = _batch_regions(regions, threads)
    jobs = [
        partial(
            _signal_for_batch,
            bam_path,
            fasta_path,
            batch,
            min_baseq,
            extend_size,
            event,
            DEFAULT_FORWARD_SHIFT if forward_shift is None else forward_shift,
            DEFAULT_REVERSE_SHIFT if reverse_shift is None else reverse_shift,
        )
        for batch in batches
    ]
    logger.info(
        "Processing %d regions in %d batches for %s", len(regions), len(batches), event
    )
    names = (
        {"count": f"{out_name}.bw"}
        if event == EVENT_TN5
        else {kind: f"{out_name}.{kind}.bw" for kind in ("count", "ratio", "coverage")}
    )
    os.makedirs(out_dir, exist_ok=True)
    # Only publish completed files. A worker or input failure must leave a
    # previous run intact, even when earlier batches have already been written.
    with TemporaryDirectory(dir=out_dir, prefix=".bam2bw-") as tmp:
        with ExitStack() as stack:
            tracks = {}
            for key in names:
                bw = stack.enter_context(
                    pyBigWig.open(os.path.join(tmp, key + ".bw"), "w")
                )
                bw.addHeader(header)
                tracks[key] = bw
            for batch_result in run_jobs(jobs, threads):
                for signal in batch_result:
                    _write_signal(tracks, signal)
        for key, name in names.items():
            path = os.path.join(out_dir, name)
            os.replace(os.path.join(tmp, key + ".bw"), path)
            logger.info("Wrote %s", path)
