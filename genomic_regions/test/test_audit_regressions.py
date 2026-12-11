"""
Regression tests for the issues found in the package audit (2026-12-11).

Each test's docstring names the audit issue ID (GR-xx) and describes the
original defect; the test asserts the corrected behaviour.
"""
import copy
import os
import pickle
import random
import sys
import warnings

import numpy as np
import pandas
import pyBigWig
import pytest

from genomic_regions import (GenomicRegion, RegionBased, RegionWrapper, Bed, BigWig, Tabix,
                             GenomicDataFrame, load, merge_overlapping_regions)
from genomic_regions.helpers import str_to_int, is_sam_or_bam
from genomic_regions.permute import randomize_regions
from .test_regions import write_lines, tabix_file


class MinimalRegionBased(RegionBased):
    """Implements only the MUST hooks, so every other method uses the base fallbacks."""
    def __init__(self, regions):
        RegionBased.__init__(self)
        self._r = list(regions)

    def _region_iter(self, *args, **kwargs):
        return iter(self._r)

    def _get_regions(self, item, *args, **kwargs):
        return self._r[item]


def two_regions():
    return [GenomicRegion('chr1', 1, 100), GenomicRegion('chr1', 101, 200)]


def tabix_bed(tmp_path, lines, name='t.bed'):
    return Tabix(tabix_file(write_lines(str(tmp_path / name), lines), 'bed'))


def tabix_gff(tmp_path, lines, name='t.gff'):
    return Tabix(tabix_file(write_lines(str(tmp_path / name), lines), 'gff'))


def bigwig_with_empty_chromosome(tmp_path):
    """chr2 is in the header but has no data, as is common for real BigWigs."""
    file_name = str(tmp_path / 'e.bw')
    bw = pyBigWig.open(file_name, 'w')
    bw.addHeader([('chr1', 1000), ('chr2', 1000)])
    bw.addEntries(['chr1'], [0], ends=[100], values=[1.0])
    bw.close()
    return file_name


# ---------------------------------------------------------------------------
# High severity: silently wrong results or crashes on common paths
# ---------------------------------------------------------------------------

class TestBedMergeOverlapping:
    def _bed(self, tmp_path, lines):
        return Bed(write_lines(str(tmp_path / 'm.bed'), lines))

    def test_gr01a_last_group_is_yielded(self, tmp_path):
        """Regression test for GR-01a: the final merged group is never yielded"""
        bed = self._bed(tmp_path, ['chr1\t0\t100\tn\t1\t+', 'chr1\t1000\t2000\tn\t1\t+'])
        assert len(list(bed.merge_overlapping())) == 2

    def test_gr01b_contained_interval_is_merged(self, tmp_path):
        """
        Regression test for GR-01b: interval contained in an earlier one starts a new group,
        because overlap is tested against the last interval instead of the group's max end
        """
        bed = self._bed(tmp_path, ['chr1\t0\t1000\tn\t1\t+', 'chr1\t100\t200\tn\t1\t+',
                                   'chr1\t500\t600\tn\t1\t+', 'chr1\t5000\t6000\tn\t1\t+'])
        merged = [(i.start, i.end) for i in bed.merge_overlapping()]
        assert merged == [(0, 1000), (5000, 6000)]

    def test_gr01c_sort_true_sorts(self, tmp_path):
        """Regression test for GR-01c: sort flag is inverted (sort=True does not sort)"""
        bed = self._bed(tmp_path, ['chr1\t500\t600\tn\t1\t+', 'chr1\t0\t100\tn\t1\t+',
                                   'chr1\t50\t150\tn\t1\t+', 'chr1\t5000\t6000\tn\t1\t+'])
        merged = [(i.start, i.end) for i in bed.merge_overlapping(sort=True)]
        assert merged[0] == (0, 150)

    def test_gr01d_integer_coordinates(self, tmp_path):
        """Regression test for GR-01d: merged coordinates are written as floats ('0.0')"""
        bed = self._bed(tmp_path, ['chr1\t0\t100\tn\t1\t+', 'chr1\t50\t150\tn\t1\t+',
                                   'chr1\t5000\t6000\tn\t1\t+'])
        merged = next(bed.merge_overlapping())
        assert str(merged).split('\t')[1:3] == ['0', '150']


class TestRegionBinsNoOverlap:
    @pytest.mark.parametrize('query', ['chr1:500-600', 'chrX:1-10'])
    def test_gr02a_region_bins_empty(self, query):
        """
        Regression test for GR-02a: region_bins returns slice(None, None), i.e. ALL bins, when
        nothing overlaps the query
        """
        rw = RegionWrapper(two_regions())
        assert list(range(len(rw.regions)))[rw.region_bins(query)] == []

    def test_gr02b_default_subset_empty(self):
        """
        Regression test for GR-02b: the default _region_subset fallback returns every region
        when nothing overlaps the query
        """
        rb = MinimalRegionBased(two_regions())
        assert list(rb.regions('chr1:500-600')) == []


def test_gr03_tabix_gff_score(tmp_path):
    """Regression test for GR-03: GffRegion.score reads column 5 (end) instead of column 6 (score)"""
    tg = tabix_gff(tmp_path, ['chr1\tsrc\tgene\t1\t100\t7.5\t+\t.\tID=g1',
                              'chr1\tsrc\tgene\t101\t200\t.\t+\t.\tID=g2'])
    scores = [r.score for r in tg.regions]
    assert scores[0] == 7.5
    assert np.isnan(scores[1])


@pytest.mark.parametrize('kind', ['bed6', 'bed3', 'gff'])
def test_gr04_tabix_unstranded(tmp_path, kind):
    """
    Regression test for GR-04: Tabix BedRegion/GffRegion report unstranded ('.') or strand-less
    records as +1 instead of None
    """
    if kind == 'bed6':
        tb = tabix_bed(tmp_path, ['chr1\t0\t100\tn\t0\t.'])
    elif kind == 'bed3':
        tb = tabix_bed(tmp_path, ['chr1\t0\t100'])
    else:
        tb = tabix_gff(tmp_path, ['chr1\tsrc\tgene\t1\t100\t.\t.\t.\tID=g1'])
    region = next(iter(tb.regions))
    assert region.strand is None
    assert region.strand_string == '.'


class TestBigWigEmptyChromosome:
    def test_gr05a_iterate(self, tmp_path):
        """
        Regression test for GR-05a: iterating a BigWig with a header chromosome without data
        fails ('NoneType' object is not iterable)
        """
        bw = BigWig(bigwig_with_empty_chromosome(tmp_path))
        assert [(r.chromosome, r.start, r.end) for r in bw.regions] == [('chr1', 1, 100)]

    def test_gr05b_load_into_memory(self, tmp_path):
        """
        Regression test for GR-05b: load_intervals_into_memory fails on a chromosome without
        data
        """
        bw = BigWig(bigwig_with_empty_chromosome(tmp_path))
        bw.load_intervals_into_memory()
        assert list(bw.regions('chr2')) == []


class TestBinning:
    def test_gr06a_empty_intervals(self, tmp_path):
        """
        Regression test for GR-06a: binning an empty interval list raises IndexError (e.g.
        region_intervals(bins=...) on a region without data)
        """
        bw = BigWig(bigwig_with_empty_chromosome(tmp_path))
        bins = bw.region_intervals('chr1:501-1000', bins=5)
        assert len(bins) == 5
        assert all(np.isnan(b[2]) for b in bins)

    def test_gr06b_bins_cover_range(self):
        """
        Regression test for GR-06b: bin_intervals truncates the float bin size to int, so bins
        do not reach the end of the range (1-100 in 3 bins ends at 99)
        """
        bins = RegionBased.bin_intervals([(1, 100, 1.0)], 3, interval_range=(1, 100))
        assert bins[0][0] == 1
        assert bins[-1][1] == 100

    def test_gr06c_spanning_interval_weight(self):
        # bin 101-200 is covered 50 bp by score 10 and 50 bp by score 0
        """
        Regression test for GR-06c: an interval that spans a bin boundary is weighted by its
        full length in the bin where it ends
        """
        bins = RegionBased.bin_intervals_equidistant([(1, 150, 10.0), (151, 200, 0.0)], 100,
                                                     interval_range=(1, 200))
        assert bins[1][2] == pytest.approx(5.0)

    def test_gr06d_partial_overlap_off_by_one(self):
        # bin 1-100 is covered 50 bp by score 10 and 50 bp by score 0
        """
        Regression test for GR-06d: partial overlap uses half-open arithmetic on closed
        intervals (off by one)
        """
        bins = RegionBased.bin_intervals_equidistant([(1, 50, 10.0), (51, 150, 0.0)], 100,
                                                     interval_range=(1, 100))
        assert bins[0][2] == pytest.approx(5.0)

    def test_gr06e_zero_to_nan_keeps_negatives(self):
        """Regression test for GR-06e: zero_to_nan also converts every negative score to NaN"""
        bins = RegionBased.bin_intervals_equidistant([(1, 100, -5.0)], 100, interval_range=(1, 100),
                                                     zero_to_nan=True)
        assert bins[0][2] == -5.0


@pytest.mark.parametrize('text,expected', [('2.01mb', 2010000), ('1.005kb', 1005)])
def test_gr07_str_to_int_float_rounding(text, expected):
    """Regression test for GR-07: str_to_int truncates float products, '2.01mb' -> 2009999"""
    assert str_to_int(text) == expected
    assert GenomicRegion.from_string('chr1:' + text).start == expected


def test_gr08_fix_chromosome_iteration():
    """
    Regression test for GR-08: regions(fix_chromosome=True) returns None (_fix_chromosome
    neither yields nor keeps the fixed copies)
    """
    rw = RegionWrapper(two_regions())
    assert [r.chromosome for r in rw.regions(fix_chromosome=True)] == ['1', '1']


def test_gr09_tabix_bedgraph_score(tmp_path):
    """Regression test for GR-09: Tabix bedGraph values are reported as 'name'; score is NaN"""
    tb = tabix_bed(tmp_path, ['chr1\t0\t100\t2.5', 'chr1\t100\t200\t3.5'], name='t.bdg')
    assert [r.score for r in tb.regions] == [2.5, 3.5]


def test_gr10_bed_to_gff_columns(tmp_path):
    """
    Regression test for GR-10: Bed regions from a BED file return None for source/feature/frame,
    so to_gff / convert-regions -o gff write 'None' into those columns
    """
    bed = Bed(write_lines(str(tmp_path / 'a.bed'), ['chr1\t0\t100\tn\t1\t+']))
    fields = bed.regions[0].as_gff_line().split('\t')
    assert 'None' not in fields[:8]


# ---------------------------------------------------------------------------
# Medium severity
# ---------------------------------------------------------------------------

class TestLazyStrandNormalisation:
    """GenomicRegion.update (used for every lazy region) does not normalise strand."""
    def test_gr11a_bedpe(self, tmp_path):
        """Regression test for GR-11a: lazy Bedpe regions keep the raw strand string"""
        bp = load(write_lines(str(tmp_path / 't.bedpe'), ['chr1\t0\t100\tchr2\t0\t100\tn\t1\t-\t+']))
        assert [r.strand for r in bp.regions(lazy=True)] == [r.strand for r in bp.regions(lazy=False)]

    def test_gr11b_region_pairs(self, tmp_path):
        """Regression test for GR-11b: lazy region_pairs keep the raw strand string"""
        bp = load(write_lines(str(tmp_path / 't.bedpe'), ['chr1\t0\t100\tchr2\t0\t100\tn\t1\t-\t+']))
        lazy = [(a.strand, b.strand) for a, b in bp.region_pairs(lazy=True)]
        assert lazy == [(-1, 1)]

    def test_gr11c_dataframe(self):
        """Regression test for GR-11c: lazy GenomicDataFrame regions keep the raw strand string"""
        gdf = GenomicDataFrame({'chromosome': ['chr1'], 'start': [1], 'end': [100], 'strand': ['-']})
        assert [r.strand for r in gdf.regions(lazy=True)] == [-1]


def test_gr12_add_region_list_ix():
    """
    Regression test for GR-12: add_region with a list/tuple sets ix=-1, so region_bins returns
    slice(-1, 0) for those regions
    """
    rw = RegionWrapper([])
    rw.add_region(['chr1', 1, 100])
    rw.add_region(['chr1', 101, 200])
    assert rw.region_bins('chr1:101-200') == slice(1, 2)


def test_gr13_regions_dict():
    """Regression test for GR-13: regions_dict keys every region with ix=None under None"""
    rw = RegionWrapper(two_regions())
    assert sorted(rw.regions_dict.keys()) == [0, 1]


def test_gr14_eq_non_region():
    """
    Regression test for GR-14: GenomicRegion.__eq__ raises for objects that are not regions
    (region == None, region in [None])
    """
    r = GenomicRegion('chr1', 1, 100)
    assert (r == None) is False  # noqa: E711
    assert r != 5
    assert r not in [None, 'x']


class TestUnknownChromosome:
    @staticmethod
    def _bw(tmp_path, in_memory):
        file_name = str(tmp_path / 'a.bw')
        bw = pyBigWig.open(file_name, 'w')
        bw.addHeader([('chr1', 1000)])
        bw.addEntries(['chr1'], [0], ends=[100], values=[1.0])
        bw.close()
        bw = BigWig(file_name)
        if in_memory:
            bw.load_intervals_into_memory()
        return bw

    @pytest.mark.parametrize('in_memory', [False, True], ids=['file', 'memory'])
    def test_gr15a_bigwig_regions(self, tmp_path, in_memory):
        """
        Regression test for GR-15a: BigWig.regions(<absent chromosome>) raises TypeError
        (KeyError when loaded into memory) instead of yielding nothing
        """
        assert list(self._bw(tmp_path, in_memory).regions('chrX')) == []

    @pytest.mark.parametrize('in_memory', [False, True], ids=['file', 'memory'])
    def test_gr15b_bigwig_intervals(self, tmp_path, in_memory):
        """
        Regression test for GR-15b: BigWig.region_intervals on an absent chromosome raises
        RuntimeError (KeyError in memory) instead of returning []
        """
        assert self._bw(tmp_path, in_memory).region_intervals('chrX:1-100') == []


def test_gr16_tabix_region_bins_chromosome(tmp_path):
    """
    Regression test for GR-16: Tabix.region_bins('chr1') raises TypeError because Tabix does not
    estimate region bounds
    """
    tb = tabix_bed(tmp_path, ['chr1\t0\t100', 'chr1\t100\t200'])
    assert tb.region_bins('chr1') == slice(0, 2)


def test_gr17_gff3_attribute_with_space(tmp_path):
    """
    Regression test for GR-17: GFF3 attribute values containing spaces are split by shlex
    ('Note=hello world' -> {'Note=hello': 'world'})
    """
    tg = tabix_gff(tmp_path, ['chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=g1;Note=hello world'])
    assert next(iter(tg.regions)).attribute_dict == {'ID': 'g1', 'Note': 'hello world'}


def test_gr18_bed12_trailing_comma(tmp_path):
    """
    Regression test for GR-18: BED12 blockSizes/blockStarts with the usual trailing comma fail
    to parse
    """
    tb = tabix_bed(tmp_path, ['chr1\t0\t100\tn\t0\t+\t0\t100\t0,0,0\t2\t10,20,\t0,80,'])
    region = next(iter(tb.regions))
    assert region.block_sizes == [10, 20]
    assert region.block_starts == [0, 80]


def test_gr19_tabix_vcf(tmp_path):
    """Regression test for GR-19: the 'vcf' Tabix preset parses VCF lines as BED and fails"""
    vcf = write_lines(str(tmp_path / 't.vcf'), [
        '##fileformat=VCFv4.2',
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
        'chr1\t100\t.\tA\tG\t50\tPASS\t.'])
    region = next(iter(Tabix(tabix_file(vcf, 'vcf')).regions))
    assert (region.chromosome, region.start, region.end) == ('chr1', 100, 100)


def test_gr20_spacing_unsorted_input():
    """
    Regression test for GR-20: 'spacing' randomisation with unsorted input (default sort=False)
    computes negative spacings and can place regions at negative coordinates
    """
    regions = [GenomicRegion('chr1', 501, 600), GenomicRegion('chr1', 1, 10),
               GenomicRegion('chr1', 201, 400)]
    for seed in range(50):
        random.seed(seed)
        rr = sorted(randomize_regions(regions, method='spacing'), key=lambda r: r.start)
        assert all(r.start >= 1 for r in rr), (seed, rr)
        assert sorted(b.start - a.end - 1 for a, b in zip(rr, rr[1:])) == [100, 190], (seed, rr)


def test_gr21_randomize_unknown_method():
    """
    Regression test for GR-21: randomize_regions silently returns [] for an unknown method
    (iter_randomized_regions raises ValueError)
    """
    try:
        randomize_regions(two_regions(), method='spcing')
    except ValueError:
        return
    assert False, "unknown method did not raise ValueError"


def test_gr22_cli_tmp_failure_leaves_no_output(tmp_path, monkeypatch):
    """
    Regression test for GR-22: convert-regions -tmp copies the empty temporary output to the
    destination when the conversion fails
    """
    from genomic_regions.cli import main
    in_file = tmp_path / 'in.xyz'
    in_file.write_bytes(b'\x00\x01\x02garbage')
    out_file = tmp_path / 'out.bed'
    with pytest.raises(ValueError):
        main(['-tmp', '-o', 'bed', str(in_file), str(out_file)])
    assert not out_file.exists()


def test_gr23_bed_intervals_alias(tmp_path):
    """
    Regression test for GR-23: Bed.intervals is shadowed by pybedtools' BedTool.intervals (an
    IntervalFile), so the RegionBased alias cannot be called
    """
    bed = Bed(write_lines(str(tmp_path / 'a.bed'), ['chr1\t0\t100\tn\t1\t+']))
    assert bed.intervals('chr1:1-100') == bed.region_intervals('chr1:1-100')


@pytest.mark.parametrize('op', ['copy', 'pickle'])
def test_gr24_pbt_region_copy_pickle(tmp_path, op):
    """
    Regression test for GR-24: PbtRegion cannot be copied or pickled (__getattr__ recurses on
    the missing _interval)
    """
    bed = Bed(write_lines(str(tmp_path / 'a.bed'), ['chr1\t0\t100\tn\t1\t+']))
    region = bed.regions[0]
    if op == 'copy':
        other = copy.copy(region)
    else:
        other = pickle.loads(pickle.dumps(region))
    assert (other.chromosome, other.start, other.end) == ('chr1', 1, 100)


def test_gr25_find_region_in_gap():
    """
    Regression test for GR-25: find_region returns the next region when the query centre lies in
    a gap between regions
    """
    rw = RegionWrapper([GenomicRegion('chr1', 1, 100), GenomicRegion('chr1', 201, 300)])
    assert rw.find_region('chr1:150-150') is None


def test_gr26_dataframe_in_operator():
    """
    Regression test for GR-26: 'region in gdf' uses DataFrame.__contains__ (column names) and is
    always False
    """
    gdf = GenomicDataFrame({'chromosome': ['chr1'], 'start': [1], 'end': [100]})
    assert gdf.contains('chr1:1-10')
    assert 'chr1:1-10' in gdf


# ---------------------------------------------------------------------------
# Low severity
# ---------------------------------------------------------------------------

def test_gr27_merge_overlapping_regions_empty():
    """Regression test for GR-27: merge_overlapping_regions([]) raises IndexError"""
    assert merge_overlapping_regions([]) == []


@pytest.mark.parametrize('score', [None, '.'])
def test_gr28_gff_line_non_numeric_score(score):
    """Regression test for GR-28: as_gff_line crashes on a non-numeric score (None, '.')"""
    fields = GenomicRegion('chr1', 1, 100, score=score).as_gff_line().split('\t')
    assert fields[5] == '.'


@pytest.mark.parametrize('fmt', ['bed', 'gff'])
def test_gr29_nan_score_written_as_dot(fmt):
    """Regression test for GR-29: a missing (NaN) score is written as 'nan' instead of '.'"""
    region = GenomicRegion('chr1', 1, 100, score=np.nan)
    if fmt == 'bed':
        assert region.as_bed_line().split('\t')[4] == '.'
    else:
        assert region.as_gff_line().split('\t')[5] == '.'


@pytest.mark.parametrize('strand,expected', [('-1', -1), ('+1', 1), ('1', 1)])
def test_gr30_numeric_strand_strings(strand, expected):
    """
    Regression test for GR-30: GenomicRegion(strand='-1'/'+1'/'1') is not normalised, although
    from_string accepts these spellings
    """
    assert GenomicRegion('chr1', 1, 100, strand=strand).strand == expected


def test_gr31_pbt_region_fix_chromosome(tmp_path):
    """
    Regression test for GR-31: PbtRegion.fix_chromosome() with the default copy=False tries to
    set a read-only property
    """
    bed = Bed(write_lines(str(tmp_path / 'a.bed'), ['chr1\t0\t100\tn\t1\t+']))
    assert bed.regions[0].fix_chromosome().chromosome == '1'


def test_gr32_convert_region_does_not_mutate():
    """
    Regression test for GR-32: region queries fill in missing bounds on the caller's
    GenomicRegion object in place
    """
    query = GenomicRegion('chr1')
    list(RegionWrapper(two_regions()).regions(query))
    assert (query.start, query.end) == (None, None)


class TestDataFrameIx:
    def test_gr33a_single_item_ix(self):
        """Regression test for GR-33a: gdf.regions[i].ix is None, but ix is set during iteration"""
        gdf = GenomicDataFrame({'chromosome': ['chr1'] * 2, 'start': [1, 101], 'end': [100, 200]})
        assert gdf.regions[1].ix == 1

    def test_gr33b_subset_ix_positional(self):
        """Regression test for GR-33b: subset ix is the index label, iteration ix is the position"""
        df = pandas.DataFrame({'chromosome': ['chr1'] * 2, 'start': [1, 101], 'end': [100, 200]},
                              index=[5, 7])
        gdf = GenomicDataFrame(df)
        assert [r.ix for r in gdf.regions('chr1')] == [r.ix for r in gdf.regions]


def test_gr34_region_wrapper_getitem_string():
    """
    Regression test for GR-34: RegionWrapper['chr1:1-10'] raises TypeError although
    RegionWrapper.regions['chr1:1-10'] works
    """
    rw = RegionWrapper(two_regions())
    assert list(rw['chr1:1-10']) == list(rw.regions['chr1:1-10'])


def test_gr35_load_empty_bedpe(tmp_path):
    """
    Regression test for GR-35: load() of an empty .bedpe file raises IndexError instead of
    ValueError('File type not recognised')
    """
    file_name = tmp_path / 'e.bedpe'
    file_name.write_text('')
    with pytest.raises(ValueError):
        load(str(file_name))


def test_gr36_is_sam_or_bam_bgzf(tmp_path):
    """
    Regression test for GR-36: is_sam_or_bam matches any BGZF file (e.g. a bgzipped BED),
    because it only checks the gzip magic bytes
    """
    bed = write_lines(str(tmp_path / 't.bed'), ['chr1\t0\t100'])
    assert is_sam_or_bam(tabix_file(bed, 'bed')) is False


def test_gr36b_load_bgzf_with_preset(tmp_path):
    """
    Regression test for GR-36b: load() passes extra arguments to pysam.AlignmentFile for any
    BGZF file (see GR-36); the resulting AssertionError is not caught, so load('x.bed.gz',
    'bed') crashes instead of returning a Tabix object
    """
    bed = write_lines(str(tmp_path / 't.bed'), ['chr1\t0\t100'])
    assert isinstance(load(tabix_file(bed, 'bed'), 'bed'), Tabix)


def test_gr42_str_to_int_decimal_separator():
    """
    Regression test for GR-42: str_to_int's decimal_separator only works for '.', because the
    number is passed to float() unconverted
    """
    assert str_to_int('1,5kb', decimal_separator=',', thousand_separator='.') == 1500


def test_gr43_binning_unsorted_detected():
    """
    Regression test for GR-43: the 'sorted intervals' check in binning only runs at bin starts,
    so most unsorted input is silently ignored instead of raising ValueError
    """
    try:
        RegionBased.bin_intervals([(51, 100, 1.0), (1, 50, 1.0)], 2, interval_range=(1, 100))
    except ValueError:
        return
    assert False, "unsorted intervals were not detected"


@pytest.mark.parametrize('method', ['unconstrained', 'attribute'])
def test_gr37_preserve_attributes_list(method):
    """
    Regression test for GR-37: a list passed as preserve_attributes is ignored by the
    'unconstrained' and 'attribute' methods (all attributes are kept)
    """
    regions = [GenomicRegion('chr1', 1, 10, score=1.0, name='a')]
    rr = randomize_regions(regions, method=method, chromosome_sizes={'chr1': 100},
                           preserve_attributes=['score'])
    assert not hasattr(rr[0], 'name')


def test_gr38_tabix_to_tabix(tmp_path):
    """
    Regression test for GR-38: Tabix.to_tabix builds a broken command (list += str) and never
    runs it
    """
    bed = write_lines(str(tmp_path / 't.bed'), ['chr1\t0\t100'])
    Tabix.to_tabix(bed, preset='bed')
    assert os.path.exists(bed + '.gz.tbi') or os.path.exists(bed + '.tbi')


def test_gr39_equidistant_covers_range():
    """
    Regression test for GR-39 (design): bin_intervals_equidistant rounds the bin count, so the
    tail of the range is dropped (1-1000 by 300 ends at 900)
    """
    bins = RegionBased.bin_intervals_equidistant([(1, 1000, 1.0)], 300, interval_range=(1, 1000))
    assert bins[-1][1] == 1000


def test_gr40_no_invalid_escape_sequences():
    """
    Regression test for GR-40: regions.py contains an invalid escape sequence (';\s*'), a
    SyntaxWarning on Python >= 3.12
    """
    import genomic_regions.regions as module
    with open(module.__file__) as f:
        source = f.read()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        compile(source, module.__file__, 'exec')
    assert not [w for w in caught if issubclass(w.category, (SyntaxWarning, DeprecationWarning))]


def test_gr41_cli_description(monkeypatch, capsys):
    """Regression test for GR-41: convert-regions --help describes the tool as 'Print log files.'"""
    from genomic_regions.cli import main
    with pytest.raises(SystemExit):
        main(['--help'])
    assert 'Print log files' not in capsys.readouterr().out
