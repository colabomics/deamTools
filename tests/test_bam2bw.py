"""Tests for deamtools.preprocessing.bam2bw."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
import pysam
import pytest

from deamtools.preprocessing.bam2bw import (
    _MAX_BATCH_SPAN,
    _batch_regions,
    _signal_for_batch,
    _Window,
    run_bam2bw,
)
from deamtools.utils.regions import _load_regions

# ---------------------------------------------------------------------------
# Reference sequence used across all tests.
# C positions (forward): 1, 4, 8
# G positions (reverse):  2, 5, 9
# ---------------------------------------------------------------------------
REF_SEQ = "ACGTCGATCG"

BAM_HEADER = {
    "HD": {"VN": "1.6"},
    "SQ": [{"LN": len(REF_SEQ), "SN": "chr1"}],
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _make_read(
    name: str,
    seq: str,
    ref_id: int,
    pos: int,
    mapq: int = 30,
    is_reverse: bool = False,
    baseq: int = 40,
    extra_flags: int = 0,
) -> pysam.AlignedSegment:
    a = pysam.AlignedSegment()
    a.query_name = name
    a.query_sequence = seq
    a.flag = extra_flags | (0x10 if is_reverse else 0)
    a.reference_id = ref_id
    a.reference_start = pos
    a.mapping_quality = mapq
    a.cigar = [(0, len(seq))]
    a.query_qualities = pysam.qualitystring_to_array(chr(baseq + 33) * len(seq))
    return a


def _write_bam(path: str, reads: list) -> str:
    tmp = path + ".unsorted.bam"
    with pysam.AlignmentFile(tmp, "wb", header=BAM_HEADER) as bam:
        for read in reads:
            bam.write(read)
    pysam.sort("-o", path, tmp)
    os.remove(tmp)
    pysam.index(path)
    return path


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture()
def fasta_file(tmp_path):
    path = str(tmp_path / "ref.fa")
    with open(path, "w") as f:
        f.write(f">chr1\n{REF_SEQ}\n")
    pysam.faidx(path)
    return path


@pytest.fixture()
def chrom_sizes_file(tmp_path):
    path = tmp_path / "chrom.sizes"
    path.write_text(f"chr1\t{len(REF_SEQ)}\n")
    return str(path)


# ---------------------------------------------------------------------------
# _load_regions
# ---------------------------------------------------------------------------


def _expect(rows):
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


class TestLoadRegions:
    def test_basic(self, tmp_path):
        bed = tmp_path / "r.bed"
        bed.write_text("chr1\t0\t5\n")
        result = _load_regions(str(bed))
        assert isinstance(result, pd.DataFrame)
        pd.testing.assert_frame_equal(result, _expect([("chr1", 0, 5)]))

    def test_overlapping_intervals_merged(self, tmp_path):
        bed = tmp_path / "r.bed"
        bed.write_text("chr1\t0\t5\nchr1\t3\t8\n")
        pd.testing.assert_frame_equal(
            _load_regions(str(bed)), _expect([("chr1", 0, 8)])
        )

    def test_adjacent_intervals_merged(self, tmp_path):
        # End of one == start of next: BED is half-open, but treating these as
        # a contiguous region prevents double-counting reads at the boundary.
        bed = tmp_path / "r.bed"
        bed.write_text("chr1\t0\t5\nchr1\t5\t8\n")
        pd.testing.assert_frame_equal(
            _load_regions(str(bed)), _expect([("chr1", 0, 8)])
        )

    def test_non_overlapping_intervals_kept(self, tmp_path):
        bed = tmp_path / "r.bed"
        bed.write_text("chr1\t0\t3\nchr1\t5\t8\n")
        pd.testing.assert_frame_equal(
            _load_regions(str(bed)),
            _expect([("chr1", 0, 3), ("chr1", 5, 8)]),
        )

    def test_comment_lines_skipped(self, tmp_path):
        bed = tmp_path / "r.bed"
        bed.write_text("# header\nchr1\t0\t5\n")
        pd.testing.assert_frame_equal(
            _load_regions(str(bed)), _expect([("chr1", 0, 5)])
        )

    def test_track_and_browser_lines_skipped(self, tmp_path):
        bed = tmp_path / "r.bed"
        bed.write_text(
            "browser position chr1:1-1000\n"
            'track name="x" description="y"\n'
            "chr1\t0\t5\n"
        )
        pd.testing.assert_frame_equal(
            _load_regions(str(bed)), _expect([("chr1", 0, 5)])
        )

    def test_extra_columns_ignored(self, tmp_path):
        # A 6-column BED line (chrom, start, end, name, score, strand) loads.
        bed = tmp_path / "r.bed"
        bed.write_text("chr1\t10\t20\tregion_a\t900\t+\n")
        pd.testing.assert_frame_equal(
            _load_regions(str(bed)), _expect([("chr1", 10, 20)])
        )

    def test_multiple_chromosomes_sorted(self, tmp_path):
        bed = tmp_path / "r.bed"
        bed.write_text("chr2\t10\t20\nchr1\t0\t5\n")
        result = _load_regions(str(bed))
        assert set(result["chrom"]) == {"chr1", "chr2"}
        # Rows should be sorted by chromosome then start.
        assert list(result["chrom"]) == ["chr1", "chr2"]

    def test_empty_file_returns_empty_dataframe(self, tmp_path):
        bed = tmp_path / "r.bed"
        bed.write_text("# only headers\n\n")
        result = _load_regions(str(bed))
        assert list(result.columns) == ["chrom", "start", "end"]
        assert len(result) == 0

    def test_invalid_interval_start_gt_end_raises(self, tmp_path):
        bed = tmp_path / "r.bed"
        bed.write_text("chr1\t10\t5\n")
        with pytest.raises(ValueError, match="start > end"):
            _load_regions(str(bed))


# ---------------------------------------------------------------------------
# _count_deamination_on_chrom
# ---------------------------------------------------------------------------


def _batch(
    bam,
    fasta,
    windows,
    *,
    min_baseq=0,
    extend_size=0,
    event="edit",
    forward_shift=4,
    reverse_shift=-5,
):
    return _signal_for_batch(
        bam, fasta, windows, min_baseq, extend_size, event, forward_shift, reverse_shift
    )


def _track(bam, fasta, kind, **kwargs):
    out_dir = str(Path(bam).parent)
    run_bam2bw(bam, fasta, out_dir, "track", **kwargs)
    with pyBigWig.open(os.path.join(out_dir, f"track.{kind}.bw")) as bw:
        return np.array(bw.values("chr1", 0, len(REF_SEQ)))


class TestCountDeamination:
    """Unit tests for the per-region count signal."""

    def _run(self, bam_path, fasta_file, *, regions=None, min_baseq=0):
        regions = regions or [(0, len(REF_SEQ))]
        windows = [_Window("chr1", start, end, start, end) for start, end in regions]
        out = np.zeros(len(REF_SEQ))
        for result in _batch(bam_path, fasta_file, windows, min_baseq=min_baseq):
            out[result.window.start : result.window.end] = result.counts
        return out

    # -- Deamination detection ------------------------------------------------

    def test_forward_ct_event_detected(self, tmp_path, fasta_file):
        # REF:  A C G T C G A T C G
        # READ: A T G T C G A T C G  ← C→T at pos 1
        bam = _write_bam(
            str(tmp_path / "t.bam"), [_make_read("r1", "ATGTCGATCG", 0, 0)]
        )
        counts = self._run(bam, fasta_file)
        assert counts[1] == 1.0
        assert counts.sum() == 1.0

    def test_reverse_ga_event_detected(self, tmp_path, fasta_file):
        # Reverse-strand read; G→A at ref pos 5 (- strand C deaminated to T).
        # query_sequence derived by reverse-complementing the deaminated - strand:
        #   normal rev-comp of REF = "CGATCGACGT"
        #   with deamination at ref pos 5: raw read = "CGATTGACGT"
        #   stored in BAM (rev-comp of raw) = "ACGTCAATCG"
        bam = _write_bam(
            str(tmp_path / "t.bam"),
            [_make_read("r1", "ACGTCAATCG", 0, 0, is_reverse=True)],
        )
        counts = self._run(bam, fasta_file)
        assert counts[5] == 1.0
        assert counts.sum() == 1.0

    def test_no_event_on_exact_match(self, tmp_path, fasta_file):
        bam = _write_bam(str(tmp_path / "t.bam"), [_make_read("r1", REF_SEQ, 0, 0)])
        assert self._run(bam, fasta_file).sum() == 0.0

    def test_multiple_reads_accumulate(self, tmp_path, fasta_file):
        reads = [
            _make_read("r1", "ATGTCGATCG", 0, 0),
            _make_read("r2", "ATGTCGATCG", 0, 0),
        ]
        bam = _write_bam(str(tmp_path / "t.bam"), reads)
        assert self._run(bam, fasta_file)[1] == 2.0

    def test_multiple_events_in_one_read(self, tmp_path, fasta_file):
        # REF:  A C G T C G A T C G
        # READ: A T G T T G A T C G  ← C→T at pos 1 and pos 4
        bam = _write_bam(
            str(tmp_path / "t.bam"), [_make_read("r1", "ATGTTGATCG", 0, 0)]
        )
        counts = self._run(bam, fasta_file)
        assert counts[1] == 1.0
        assert counts[4] == 1.0
        assert counts.sum() == 2.0

    # -- Filtering ------------------------------------------------------------

    def test_mapq_zero_included(self, tmp_path, fasta_file):
        bam = _write_bam(
            str(tmp_path / "t.bam"), [_make_read("r1", "ATGTCGATCG", 0, 0, mapq=0)]
        )
        assert self._run(bam, fasta_file).sum() == 1

    def test_low_baseq_position_excluded(self, tmp_path, fasta_file):
        # baseq=5 < min_baseq=20 → the C→T event at pos 1 is not counted
        bam = _write_bam(
            str(tmp_path / "t.bam"), [_make_read("r1", "ATGTCGATCG", 0, 0, baseq=5)]
        )
        assert self._run(bam, fasta_file, min_baseq=20).sum() == 0.0

    def test_secondary_read_excluded(self, tmp_path, fasta_file):
        bam = _write_bam(
            str(tmp_path / "t.bam"),
            [_make_read("r1", "ATGTCGATCG", 0, 0, extra_flags=0x100)],
        )
        assert self._run(bam, fasta_file).sum() == 0.0

    def test_duplicate_read_excluded(self, tmp_path, fasta_file):
        bam = _write_bam(
            str(tmp_path / "t.bam"),
            [_make_read("r1", "ATGTCGATCG", 0, 0, extra_flags=0x400)],
        )
        assert self._run(bam, fasta_file).sum() == 0.0

    def test_supplementary_read_excluded(self, tmp_path, fasta_file):
        bam = _write_bam(
            str(tmp_path / "t.bam"),
            [_make_read("r1", "ATGTCGATCG", 0, 0, extra_flags=0x800)],
        )
        assert self._run(bam, fasta_file).sum() == 0.0

    # -- Region restriction ---------------------------------------------------

    def test_event_inside_region_counted(self, tmp_path, fasta_file):
        # C→T at pos 1 and pos 4; restrict to [0, 3) → only pos 1 counted
        bam = _write_bam(
            str(tmp_path / "t.bam"), [_make_read("r1", "ATGTTGATCG", 0, 0)]
        )
        counts = self._run(bam, fasta_file, regions=[(0, 3)])
        assert counts[1] == 1.0
        assert counts[4] == 0.0
        assert counts.sum() == 1.0

    def test_event_outside_region_excluded(self, tmp_path, fasta_file):
        # C→T at pos 1; restrict to [5, 10) → no events in region
        bam = _write_bam(
            str(tmp_path / "t.bam"), [_make_read("r1", "ATGTCGATCG", 0, 0)]
        )
        counts = self._run(bam, fasta_file, regions=[(5, 10)])
        assert counts.sum() == 0.0


class TestRunBam2bw:
    """End-to-end tests that write a real BigWig and check its content."""

    def test_bigwig_created_with_correct_signal(
        self, tmp_path, fasta_file, chrom_sizes_file
    ):
        bam = _write_bam(
            str(tmp_path / "t.bam"), [_make_read("r1", "ATGTCGATCG", 0, 0)]
        )
        out = str(tmp_path / "out.count.bw")
        run_bam2bw(
            bam_path=bam,
            fasta_path=fasta_file,
            out_dir=str(tmp_path),
            out_name="out",
            chrom_sizes_path=chrom_sizes_file,
            min_baseq=0,
        )

        assert os.path.exists(out)
        with pyBigWig.open(out) as bw:
            # Event at pos 1
            assert bw.stats("chr1", 1, 2, type="mean")[0] == pytest.approx(1.0)
            # No event at pos 0
            assert bw.stats("chr1", 0, 1, type="mean")[0] is None

    def test_infer_chrom_sizes_from_bam(self, tmp_path, fasta_file):
        bam = _write_bam(
            str(tmp_path / "t.bam"), [_make_read("r1", "ATGTCGATCG", 0, 0)]
        )
        out = str(tmp_path / "out.count.bw")
        run_bam2bw(
            bam_path=bam,
            fasta_path=fasta_file,
            out_dir=str(tmp_path),
            out_name="out",
            chrom_sizes_path=None,
            min_baseq=0,
        )
        assert os.path.exists(out)

    def test_bed_restricts_output_signal(self, tmp_path, fasta_file, chrom_sizes_file):
        # C→T at pos 1 and pos 4; BED restricts to [0, 3)
        bam = _write_bam(
            str(tmp_path / "t.bam"), [_make_read("r1", "ATGTTGATCG", 0, 0)]
        )
        bed = tmp_path / "r.bed"
        bed.write_text("chr1\t0\t3\n")
        out = str(tmp_path / "out.count.bw")
        run_bam2bw(
            bam_path=bam,
            fasta_path=fasta_file,
            out_dir=str(tmp_path),
            out_name="out",
            chrom_sizes_path=chrom_sizes_file,
            bed_path=str(bed),
            min_baseq=0,
        )

        with pyBigWig.open(out) as bw:
            assert bw.stats("chr1", 1, 2, type="mean")[0] == pytest.approx(1.0)
            assert bw.stats("chr1", 4, 5, type="mean")[0] is None

    def test_output_parent_directory_created(
        self, tmp_path, fasta_file, chrom_sizes_file
    ):
        bam = _write_bam(str(tmp_path / "t.bam"), [_make_read("r1", REF_SEQ, 0, 0)])
        out = str(tmp_path / "nested" / "dir" / "out.count.bw")
        run_bam2bw(
            bam_path=bam,
            fasta_path=fasta_file,
            out_dir=str(tmp_path / "nested" / "dir"),
            out_name="out",
            chrom_sizes_path=chrom_sizes_file,
            min_baseq=0,
        )
        assert os.path.exists(out)

    def test_no_edits_stores_zeros_at_covered_cg(self, tmp_path, fasta_file):
        bam = _write_bam(
            str(tmp_path / "no-edits.bam"), [_make_read("r", REF_SEQ, 0, 0)]
        )
        run_bam2bw(bam, fasta_file, str(tmp_path), "out")
        assert sorted(p.name for p in tmp_path.glob("*.bw")) == [
            "out.count.bw",
            "out.coverage.bw",
            "out.ratio.bw",
        ]
        for kind in ("count", "coverage", "ratio"):
            with pyBigWig.open(str(tmp_path / f"out.{kind}.bw")) as bw:
                assert bw.intervals("chr1") == tuple(
                    (i, i + 1, float(kind == "coverage")) for i in (1, 2, 4, 5, 8, 9)
                )


class TestRatios:
    def _run(self, bam_path, fasta_file):
        return _track(bam_path, fasta_file, "ratio")

    def test_ratio_three_quarters_at_C(self, tmp_path, fasta_file):
        # Reference C at pos 1: 3 reads with T (events), 1 read with C.
        # Total ACGT coverage at pos 1 = 4. Ratio = 3 / 4 = 0.75.
        reads = [
            _make_read("r1", "ATGTCGATCG", 0, 0),
            _make_read("r2", "ATGTCGATCG", 0, 0),
            _make_read("r3", "ATGTCGATCG", 0, 0),
            _make_read("r4", REF_SEQ, 0, 0),
        ]
        bam = _write_bam(str(tmp_path / "t.bam"), reads)
        ratio = self._run(bam, fasta_file)
        assert ratio[1] == pytest.approx(0.75)
        # Position 4 (ref C, no edits, but 4 reads of coverage): 0/4 = 0.
        assert ratio[4] == 0.0

    def test_ratio_uses_total_coverage_denominator(self, tmp_path, fasta_file):
        # At ref C (pos 1): 1 read T (event), 1 read A (sequencing error/SNP).
        # Total ACGT coverage = 2 -> ratio = 1/2 = 0.5 under the reference
        # algorithm (not 1.0 as under an informative-only denominator).
        reads = [
            _make_read("r1", "ATGTCGATCG", 0, 0),  # T at C -> event
            _make_read("r2", "AAGTCGATCG", 0, 0),  # A at C -> coverage only
        ]
        bam = _write_bam(str(tmp_path / "t.bam"), reads)
        ratio = self._run(bam, fasta_file)
        assert ratio[1] == pytest.approx(0.5)

    def test_ratio_zero_when_no_edits(self, tmp_path, fasta_file):
        bam = _write_bam(str(tmp_path / "t.bam"), [_make_read("r1", REF_SEQ, 0, 0)])
        ratio = self._run(bam, fasta_file)
        assert np.all(ratio[[1, 2, 4, 5, 8, 9]] == 0)
        assert np.isnan(ratio[[0, 3, 6, 7]]).all()

    def test_ratio_reverse_strand_strand_agnostic(self, tmp_path, fasta_file):
        # Reverse-strand reads at ref G (pos 2). Two reads with A at ref pos 2
        # contribute events; one with G contributes coverage only.
        # Total coverage at pos 2 = 3, events = 2, ratio = 2/3.
        seq = "ACATCGATCG"  # A at pos 2 (G->A reference mismatch)
        reads = [
            _make_read("r1", seq, 0, 0, is_reverse=True),
            _make_read("r2", seq, 0, 0, is_reverse=True),
            _make_read("r3", REF_SEQ, 0, 0, is_reverse=True),
        ]
        bam = _write_bam(str(tmp_path / "t.bam"), reads)
        ratio = self._run(bam, fasta_file)
        assert ratio[2] == pytest.approx(2.0 / 3.0)

    def test_per_site_count_and_depth(self, tmp_path, fasta_file):
        reads = [
            _make_read("one", "ATAT", 0, 0, mapq=0),
            _make_read("two", "ACGT", 0, 0, is_reverse=True),
            _make_read("three", "ATNN", 0, 0),
            _make_read("four", "TG", 0, 4, baseq=19),
            _make_read("five", "CG", 0, 8, baseq=20),
        ]
        bam = _write_bam(str(tmp_path / "mixed.bam"), reads)
        run_bam2bw(bam, fasta_file, str(tmp_path), "x")
        for kind, expected in {
            "coverage": [3, 2, 1, 1],
            "count": [2, 1, 0, 0],
            "ratio": [2 / 3, 1 / 2, 0, 0],
        }.items():
            with pyBigWig.open(str(tmp_path / f"x.{kind}.bw")) as bw:
                values = np.array(bw.values("chr1", 0, 10))
                assert np.flatnonzero(np.isfinite(values)).tolist() == [1, 2, 8, 9]
                np.testing.assert_allclose(values[[1, 2, 8, 9]], expected)


def _make_pair(name, seq1, seq2, pos1=0, pos2=0, mapq=30, baseq=40):
    """A proper pair whose two mates can be merged into one fragment."""
    r1 = _make_read(
        name, seq1, 0, pos1, mapq=mapq, baseq=baseq, extra_flags=0x1 | 0x2 | 0x40
    )
    r1.next_reference_id = 0
    r1.next_reference_start = pos2
    r2 = _make_read(
        name,
        seq2,
        0,
        pos2,
        mapq=mapq,
        baseq=baseq,
        is_reverse=True,
        extra_flags=0x1 | 0x2 | 0x80,
    )
    r2.next_reference_id = 0
    r2.next_reference_start = pos1
    return [r1, r2]


class TestFragmentMerging:
    """A position both mates cover is one event, not two.

    REF_SEQ is ACGTCGATCG; position 1 is a reference C. Both mates of a real
    pair report the same edit there, because library prep turns the deaminated
    C into a T:A pair that both strands carry.
    """

    EDITED = "ATGTCGATCG"  # C->T at pos 1

    def _signal(self, bam_path, fasta_file):
        return _track(bam_path, fasta_file, "count")

    def test_overlapping_mates_count_one_event(self, tmp_path, fasta_file):
        bam = _write_bam(
            str(tmp_path / "p.bam"), _make_pair("frag", self.EDITED, self.EDITED)
        )
        # Per record this was 2; the mates cover the same position, so it is 1.
        assert self._signal(bam, fasta_file)[1] == pytest.approx(1.0)

    def test_non_overlapping_mates_both_count(self, tmp_path, fasta_file):
        # R1 covers 0-4 with the C->T at 1, R2 covers 5-9 with the G->A at 5.
        reads = _make_pair("frag", "ATGTC", "AATCG", pos1=0, pos2=5)
        bam = _write_bam(str(tmp_path / "p.bam"), reads)
        signal = self._signal(bam, fasta_file)
        assert signal[1] == pytest.approx(1.0)
        assert signal[5] == pytest.approx(1.0)

    def test_ratio_denominator_is_also_per_fragment(self, tmp_path, fasta_file):
        # One edited fragment (two overlapping mates) plus one unedited single
        # read. Per record that was 2 edits over 3 reads = 0.667; per fragment
        # it is 1 edit over 2 fragments = 0.5.
        reads = _make_pair("frag", self.EDITED, self.EDITED)
        reads.append(_make_read("solo", REF_SEQ, 0, 0))
        bam = _write_bam(str(tmp_path / "p.bam"), reads)
        assert _track(bam, fasta_file, "ratio")[1] == pytest.approx(0.5)

    def test_mapq_zero_in_denominator(self, tmp_path, fasta_file):
        reads = [
            _make_read("edited", self.EDITED, 0, 0),
            _make_read("match", REF_SEQ, 0, 0, mapq=0),
        ]
        bam = _write_bam(str(tmp_path / "mixed.bam"), reads)
        assert _track(bam, fasta_file, "ratio")[1] == 0.5

    def test_orphaned_mate_still_counts(self, tmp_path, fasta_file):
        reads = _make_pair("frag", self.EDITED, REF_SEQ)
        reads[1].is_qcfail = True
        bam = _write_bam(str(tmp_path / "pair.bam"), reads)
        assert _track(bam, fasta_file, "ratio")[1] == 1.0

    @pytest.mark.parametrize(
        ("quality", "expected"), [(40, None), (25, 1.0), (41, 0.0)]
    )
    def test_overlap_disagreements(self, tmp_path, fasta_file, quality, expected):
        pair = _make_pair("frag", self.EDITED, REF_SEQ)
        pair[1].query_qualities = [quality] * len(REF_SEQ)
        bam = _write_bam(str(tmp_path / "pair.bam"), pair)
        run_bam2bw(bam, fasta_file, str(tmp_path), "out")
        for kind in ("count", "ratio", "coverage"):
            with pyBigWig.open(str(tmp_path / f"out.{kind}.bw")) as bw:
                val = bw.values("chr1", 1, 2)[0]
                if expected is None:
                    assert np.isnan(val)
                else:
                    assert val == (1 if kind == "coverage" else expected)

    def test_single_end_reads_are_unaffected(self, tmp_path, fasta_file):
        reads = [_make_read(f"r{i}", self.EDITED, 0, 0) for i in range(3)]
        bam = _write_bam(str(tmp_path / "s.bam"), reads)
        assert self._signal(bam, fasta_file)[1] == pytest.approx(3.0)


# ---------------------------------------------------------------------------
# Tn5 cut sites (--event tn5)
# ---------------------------------------------------------------------------


class TestTn5Cuts:
    """--event tn5 counts insertion sites: each read's 5' end, shifted +4/-5.

    The shift puts both reads of one insertion on the same base. Tn5 nicks the
    two strands 9 bp apart, so the fragments either side of an insertion share a
    9-bp duplication [p, p + 9): a forward read of the right-hand fragment starts
    at p, a reverse read of the left-hand one ends (exclusive) at p + 9, and both
    must land on p + 4.
    """

    LENGTH = 200
    READ = 30

    def _bam(self, tmp_path, reads, name="t.bam"):
        header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": self.LENGTH}]}
        path = str(tmp_path / name)
        tmp = path + ".u.bam"
        with pysam.AlignmentFile(tmp, "wb", header=header) as bam:
            for r in reads:
                bam.write(r)
        pysam.sort("-o", path, tmp)
        os.remove(tmp)
        pysam.index(path)
        return path

    def _fasta(self, tmp_path):
        path = str(tmp_path / "long.fa")
        with open(path, "w") as f:
            f.write(">chr1\n" + "ACGT" * (self.LENGTH // 4) + "\n")
        pysam.faidx(path)
        return path

    def _read(
        self,
        name,
        pos,
        *,
        reverse=False,
        mapq=30,
        baseq=40,
        flags=0,
        mate=None,
        read1=True,
    ):
        seq = "A" * self.READ
        a = _make_read(
            name,
            seq,
            0,
            pos,
            mapq=mapq,
            is_reverse=reverse,
            baseq=baseq,
            extra_flags=flags,
        )
        if mate is not None:
            a.flag |= 0x1 | 0x2 | (0x40 if read1 else 0x80)
            a.next_reference_id, a.next_reference_start = 0, mate
        return a

    def _cuts(
        self,
        tmp_path,
        reads,
        *,
        start=0,
        end=None,
        extend_size=0,
        min_baseq=0,
    ):
        bam = self._bam(tmp_path, reads)
        end = self.LENGTH if end is None else end
        signal = _batch(
            bam,
            None,
            [_Window("chr1", start, end, start, end)],
            min_baseq=min_baseq,
            extend_size=extend_size,
            event="tn5",
        )[0].counts
        return {start + int(i): float(signal[i]) for i in np.nonzero(signal)[0]}

    def test_both_sides_of_one_insertion_land_on_the_same_base(self, tmp_path):
        p = 100  # the 9-bp duplication is [100, 109)
        right = self._read("right", p)  # forward, starts at p
        left = self._read("left", p + 9 - self.READ, reverse=True)  # ends at p+9
        assert left.reference_end == p + 9
        assert self._cuts(tmp_path, [right, left]) == {p + 4: 2.0}

    def test_paired_end_fragment_contributes_both_ends(self, tmp_path):
        # Fragment [40, 140): R1 forward at 40, R2 reverse ending at 140.
        r1 = self._read("frag", 40, mate=110, read1=True)
        r2 = self._read("frag", 110, reverse=True, mate=40, read1=False)
        assert self._cuts(tmp_path, [r1, r2]) == {44: 1.0, 135: 1.0}

    def test_single_end_read_contributes_only_its_start(self, tmp_path):
        forward = self._read("f", 40)
        reverse = self._read("r", 110, reverse=True)
        # A reverse read "starts" at its 5' end: the right end of the alignment,
        # not the left-most coordinate.
        assert self._cuts(tmp_path, [forward]) == {44: 1.0}
        assert self._cuts(tmp_path, [reverse]) == {110 + self.READ - 5: 1.0}

    def test_base_quality_does_not_matter_but_filters_do(self, tmp_path):
        reads = [
            self._read("lowq", 40, baseq=2),  # counted: cuts ignore base quality
            self._read("dup", 60, flags=0x400),  # duplicate: dropped
            self._read("mapq", 80, mapq=0),  # MAPQ does not filter cuts
        ]
        assert self._cuts(tmp_path, reads, min_baseq=30) == {44: 1.0, 84: 1.0}

    def test_cut_outside_the_region_is_not_counted(self, tmp_path):
        # Read overlaps [50, 100) but its cut (44) lies before it.
        assert self._cuts(tmp_path, [self._read("f", 40)], start=50, end=100) == {}

    def test_extend_size_broadcasts_each_cut(self, tmp_path):
        cuts = self._cuts(tmp_path, [self._read("f", 40)], extend_size=2)
        assert cuts == {42: 1.0, 43: 1.0, 44: 1.0, 45: 1.0, 46: 1.0}

    def test_run_bam2bw_writes_a_cut_track(self, tmp_path):
        bam = self._bam(
            tmp_path,
            [
                self._read("frag", 40, mate=110, read1=True),
                self._read("frag", 110, reverse=True, mate=40, read1=False),
            ],
        )
        run_bam2bw(
            bam_path=bam,
            fasta_path=self._fasta(tmp_path),
            out_dir=str(tmp_path / "o"),
            out_name="tn5",
            event="tn5",
        )
        with pyBigWig.open(str(tmp_path / "o" / "tn5.bw")) as bw:
            values = np.nan_to_num(np.array(bw.values("chr1", 0, self.LENGTH)))
        assert {int(i) for i in np.nonzero(values)[0]} == {44, 135}

    def test_unknown_event_is_rejected(self, tmp_path):
        bam = self._bam(tmp_path, [self._read("f", 40)])
        with pytest.raises(ValueError, match="event"):
            run_bam2bw(
                bam_path=bam,
                fasta_path=self._fasta(tmp_path),
                out_dir=str(tmp_path),
                out_name="x",
                event="cuts",
            )


class TestTn5Options:
    """--fasta is optional for Tn5 cuts; the two shifts are adjustable."""

    LENGTH = 200
    READ = 30

    def _bam(self, tmp_path):
        header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": self.LENGTH}]}
        path = str(tmp_path / "o.bam")
        tmp = path + ".u.bam"
        with pysam.AlignmentFile(tmp, "wb", header=header) as bam:
            bam.write(_make_read("f", "A" * self.READ, 0, 40))
            bam.write(_make_read("r", "A" * self.READ, 0, 110, is_reverse=True))
        pysam.sort("-o", path, tmp)
        os.remove(tmp)
        pysam.index(path)
        return path  # forward 5' base 40; reverse 5' base 139, exclusive end 140

    def _cuts(self, bam, **kw):
        signal = _batch(
            bam,
            None,
            [_Window("chr1", 0, self.LENGTH, 0, self.LENGTH)],
            event="tn5",
            **kw,
        )[0].counts
        return {int(i) for i in np.nonzero(signal)[0]}

    def test_tn5_needs_no_fasta(self, tmp_path):
        assert self._cuts(self._bam(tmp_path)) == {44, 135}

    def test_custom_shifts(self, tmp_path):
        bam = self._bam(tmp_path)
        assert self._cuts(bam, forward_shift=5, reverse_shift=-6) == {45, 134}

    def test_zero_and_minus_one_give_raw_5_prime_ends(self, tmp_path):
        bam = self._bam(tmp_path)
        assert self._cuts(bam, forward_shift=0, reverse_shift=-1) == {40, 139}

    def test_run_bam2bw_without_fasta(self, tmp_path):
        run_bam2bw(
            bam_path=self._bam(tmp_path),
            fasta_path=None,
            out_dir=str(tmp_path / "o"),
            out_name="t",
            event="tn5",
            forward_shift=0,
            reverse_shift=-1,
        )
        with pyBigWig.open(str(tmp_path / "o" / "t.bw")) as bw:
            values = np.nan_to_num(np.array(bw.values("chr1", 0, self.LENGTH)))
        assert {int(i) for i in np.nonzero(values)[0]} == {40, 139}

    def test_edit_without_fasta_is_rejected(self, tmp_path):
        with pytest.raises(ValueError, match="FASTA"):
            run_bam2bw(
                bam_path=self._bam(tmp_path),
                fasta_path=None,
                out_dir=str(tmp_path),
                out_name="x",
                event="edit",
            )

    def test_shifts_with_edit_warn_and_do_nothing(self, tmp_path, caplog):
        bam = self._bam(tmp_path)
        fasta = str(tmp_path / "ref.fa")
        with open(fasta, "w") as f:
            f.write(">chr1\n" + "A" * self.LENGTH + "\n")
        pysam.faidx(fasta)
        with caplog.at_level("WARNING"):
            run_bam2bw(
                bam_path=bam,
                fasta_path=fasta,
                out_dir=str(tmp_path / "o"),
                out_name="e",
                event="edit",
                forward_shift=10,
            )
        assert "tn5 only" in caplog.text

    def test_cli_tn5_without_fasta(self, tmp_path):
        from deamtools.cli.main import main

        rc = main(
            [
                "bam2bw",
                "--bam",
                self._bam(tmp_path),
                "--event",
                "tn5",
                "--out_dir",
                str(tmp_path / "c"),
                "--out_name",
                "t",
            ]
        )
        assert rc == 0
        assert os.path.exists(tmp_path / "c" / "t.bw")

    def test_cli_edit_without_fasta_exits_2(self, tmp_path, capsys):
        from deamtools.cli.main import main

        rc = main(
            [
                "bam2bw",
                "--bam",
                self._bam(tmp_path),
                "--out_dir",
                str(tmp_path / "c"),
                "--out_name",
                "t",
            ]
        )
        assert rc == 2
        assert "--fasta is required with --event edit" in capsys.readouterr().err


# ---------------------------------------------------------------------------
# Batching: one BAM open per batch of regions
# ---------------------------------------------------------------------------


class TestBatching:
    def test_order_and_membership_are_preserved(self):
        regions = [("chr1", i * 1000, i * 1000 + 500) for i in range(1000)]
        for workers in (1, 4, 12):
            batches = _batch_regions(regions, workers)
            assert [(w.chrom, w.start, w.end) for b in batches for w in b] == regions

    def test_one_worker_means_one_batch(self):
        regions = [("chr1", i * 1000, i * 1000 + 500) for i in range(1000)]
        assert len(_batch_regions(regions, 1)) == 1

    def test_several_batches_per_worker_for_balance(self):
        regions = [("chr1", i * 1000, i * 1000 + 500) for i in range(1000)]
        n = len(_batch_regions(regions, 4))
        assert 4 * 8 <= n <= 4 * 8 + 1

    def test_large_intervals_split_at_span_cap(self):
        n = 2 * _MAX_BATCH_SPAN + 1
        for workers in (1, 12):
            batches = _batch_regions([("chr1", 0, n)], workers)
            assert all(
                sum(w.end - w.start for w in batch) <= _MAX_BATCH_SPAN
                for batch in batches
            )
            assert [(w.start, w.end) for b in batches for w in b] == [
                (0, _MAX_BATCH_SPAN),
                (_MAX_BATCH_SPAN, n - 1),
                (n - 1, n),
            ]

    def test_empty(self):
        assert _batch_regions([], 4) == []

    def test_a_batch_matches_region_by_region(self, tmp_path, fasta_file):
        reads = [
            _make_read("r1", "ATGTCGATCG", 0, 0),
            _make_read("r2", "ACGTTGATCG", 0, 0),
            _make_read("r3", "ACATCGATCG", 0, 0),
        ]
        bam = _write_bam(str(tmp_path / "b.bam"), reads)
        regions = [("chr1", 0, 3), ("chr1", 3, 7), ("chr1", 7, 10)]
        windows = [_Window(c, s, e, s, e) for c, s, e in regions]
        for event in ("edit", "tn5"):
            combined = _batch(bam, fasta_file, windows, event=event)
            for w, signal in zip(windows, combined, strict=True):
                individual = _batch(bam, fasta_file, [w], event=event)[0]
                assert signal.window == w
                np.testing.assert_array_equal(signal.counts, individual.counts)
                np.testing.assert_array_equal(signal.coverage, individual.coverage)


def test_cli_outputs_agree_at_depth_one_and_zero(tmp_path, fasta_file):
    from deamtools.cli.main import main

    # Reverse read has both patterns (C>T, G>A), followed by two unedited sites.
    bam = _write_bam(
        str(tmp_path / "one.bam"),
        [_make_read("q", "ATATCG", 0, 0, is_reverse=True, mapq=0)],
    )
    args = [
        "bam2bw",
        "--bam",
        bam,
        "--fasta",
        fasta_file,
        "--out_dir",
        str(tmp_path),
        "--out_name",
        "site",
    ]
    assert main(args) == 0
    assert sorted(f.name for f in tmp_path.glob("*.bw")) == [
        "site.count.bw",
        "site.coverage.bw",
        "site.ratio.bw",
    ]
    for name in ("count", "coverage", "ratio"):
        with pyBigWig.open(str(tmp_path / f"site.{name}.bw")) as bw:
            v = np.array(bw.values("chr1", 0, len(REF_SEQ)))
        assert np.isnan(v[[0, 3, 6, 7, 8, 9]]).all()
        np.testing.assert_array_equal(
            v[[1, 2, 4, 5]], [1, 1, 1, 1] if name == "coverage" else [1, 1, 0, 0]
        )
    assert main(args + ["--extend_size", "2"]) == 2


@pytest.mark.parametrize(
    "option",
    [
        ["--mode", "count"],
        ["--min_mapq", "0"],
        ["--min_coverage", "1"],
        ["--normalize"],
        ["--scale_factor", "100"],
        ["--coverage_scope", "all"],
        ["--write_coverage"],
    ],
)
def test_removed_cli_options_rejected(option, capsys):
    from deamtools.cli.main import build_parser

    with pytest.raises(SystemExit) as error:
        build_parser().parse_args(
            [
                "bam2bw",
                "--bam",
                "reads.bam",
                "--fasta",
                "ref.fa",
                "--out_dir",
                "out",
                "--out_name",
                "sample",
                *option,
            ]
        )
    assert error.value.code == 2
    assert option[0] in capsys.readouterr().err


def test_no_eligible_bases_keeps_only_the_header(tmp_path, fasta_file):
    bam = _write_bam(str(tmp_path / "t.bam"), [_make_read("bad", "NNN", 0, 0)])
    run_bam2bw(bam, fasta_file, str(tmp_path), "empty")
    for kind in ("count", "coverage", "ratio"):
        with pyBigWig.open(str(tmp_path / f"empty.{kind}.bw")) as bw:
            assert bw.chroms() == {"chr1": len(REF_SEQ)}
            assert bw.intervals("chr1") is None


def test_indels_and_unsequenced_gap_do_not_inflate_coverage(tmp_path, fasta_file):
    # Soft clip, aligned AC, insertion, two-base deletion, aligned CG.
    r = _make_read("indel", "TACACG", 0, 0)
    r.cigar = [(4, 1), (0, 2), (1, 1), (2, 2), (0, 2)]
    reads = [r, *_make_pair("gap", "AT", "CA", pos1=0, pos2=8)]
    bam = _write_bam(str(tmp_path / "gap.bam"), reads)
    vals = _track(bam, fasta_file, "coverage")
    np.testing.assert_array_equal(
        vals, [np.nan, 2, np.nan, np.nan, 1, 1, np.nan, np.nan, 1, 1]
    )


def test_edit_extension_rejected_without_touching_outputs(tmp_path, fasta_file):
    bam = _write_bam(str(tmp_path / "t.bam"), [])
    with pytest.raises(ValueError, match="extend_size"):
        run_bam2bw(bam, fasta_file, str(tmp_path), "x", extend_size=1)
    assert not list(tmp_path.glob("*.bw"))


def test_small_windows_and_overlapping_bed_match_unsplit(
    tmp_path, fasta_file, monkeypatch
):
    from deamtools.preprocessing import bam2bw

    pair = _make_pair("pair", "ATGTCGA", "TTAATCG", pos1=0, pos2=3)
    bam = _write_bam(
        str(tmp_path / "input.bam"), [*pair, _make_read("se", "ACATCGATCG", 0, 0)]
    )
    bed = tmp_path / "peaks.bed"
    bed.write_text("chr1\t5\t10\nchr1\t0\t5\nchr1\t2\t8\n")
    run_bam2bw(bam, fasta_file, str(tmp_path), "regular")
    monkeypatch.setattr(bam2bw, "_MAX_BATCH_SPAN", 3)
    monkeypatch.setattr(bam2bw, "_WRITE_CHUNK", 2)
    run_bam2bw(bam, fasta_file, str(tmp_path), "split", bed_path=str(bed))
    for kind in ("count", "ratio", "coverage"):
        with (
            pyBigWig.open(str(tmp_path / f"regular.{kind}.bw")) as a,
            pyBigWig.open(str(tmp_path / f"split.{kind}.bw")) as b,
        ):
            assert a.intervals("chr1") == b.intervals("chr1")


def test_tn5_shift_and_extension_across_window_boundary(tmp_path, monkeypatch):
    from deamtools.preprocessing import bam2bw

    bam = _write_bam(
        str(tmp_path / "cuts.bam"),
        [
            _make_read("forward", "AC", 0, 0, mapq=0),
            _make_read("reverse", "CG", 0, 8, mapq=0, is_reverse=True),
        ],
    )
    monkeypatch.setattr(bam2bw, "_MAX_BATCH_SPAN", 3)
    run_bam2bw(bam, None, str(tmp_path), "tn5", event="tn5", extend_size=2)
    assert [p.name for p in tmp_path.glob("*.bw")] == ["tn5.bw"]
    with pyBigWig.open(str(tmp_path / "tn5.bw")) as bw:
        np.testing.assert_array_equal(
            np.nan_to_num(bw.values("chr1", 0, 10)), [0, 0, 1, 2, 2, 2, 2, 1, 0, 0]
        )


def test_worker_error_preserves_previous_triplet(tmp_path, fasta_file, monkeypatch):
    from deamtools.preprocessing import bam2bw

    bam = _write_bam(str(tmp_path / "t.bam"), [_make_read("q", REF_SEQ, 0, 0)])
    run_bam2bw(bam, fasta_file, str(tmp_path), "x")
    before = {path.name: path.read_bytes() for path in tmp_path.glob("*.bw")}
    monkeypatch.setattr(bam2bw, "_MAX_BATCH_SPAN", 5)
    old = bam2bw._signal_for_batch

    def fail_second(*args):
        if args[2][0].start == 5:
            raise OSError("read failed")
        return old(*args)

    monkeypatch.setattr(bam2bw, "_signal_for_batch", fail_second)
    with pytest.raises(OSError, match="read failed"):
        run_bam2bw(bam, fasta_file, str(tmp_path), "x")
    assert before == {path.name: path.read_bytes() for path in tmp_path.glob("*.bw")}
    assert not list(tmp_path.glob(".bam2bw-*"))
