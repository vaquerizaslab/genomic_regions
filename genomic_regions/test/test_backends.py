import os
import warnings

import numpy as np
import pandas
import pyBigWig
import pysam
import pytest

from genomic_regions import (GenomicRegion, Bed, Bedpe, BigWig, Tabix, GenomicDataFrame, load)
from genomic_regions.regions import BedRegion, GffRegion, PbtRegion, VcfRegion
from .test_regions import write_lines, tabix_file


def coords(rs):
    return [(r.chromosome, r.start, r.end) for r in rs]


BED6 = ['chr1\t0\t100\ta\t1.5\t+', 'chr1\t100\t200\tb\t2.5\t-', 'chr2\t0\t50\tc\t3.5\t.']
GFF = ['chr1\tsrc\tgene\t1\t100\t5\t+\t0\tID=g1;Name=foo',
       'chr1\tsrc\texon\t101\t200\t.\t-\t.\tgene_id "g2"; gene_name "bar"']


class TestPbtRegion:
    @pytest.fixture
    def bed(self, tmp_path):
        return Bed(write_lines(str(tmp_path / 'a.bed'), BED6))

    @pytest.fixture
    def gff(self, tmp_path):
        return Bed(write_lines(str(tmp_path / 'a.gff'), GFF))

    def test_bed_properties(self, bed):
        rs = list(bed.regions)
        assert [r.strand for r in rs] == [1, -1, None]
        assert [r.score for r in rs] == [1.5, 2.5, 3.5]
        assert [r.name for r in rs] == ['a', 'b', 'c']
        assert (rs[0].source, rs[0].feature, rs[0].frame) == ('.', '.', '.')
        assert sorted(rs[0].attributes) == ['chromosome', 'end', 'name', 'score', 'start', 'strand']
        assert rs[0].fields[3] == 'a'  # falls through to the pybedtools Interval

    def test_missing_attribute(self, bed):
        with pytest.raises(AttributeError):
            bed.regions[0].no_such_attribute

    def test_non_numeric_score(self, tmp_path):
        bed = Bed(write_lines(str(tmp_path / 'b.bed'), ['chr1\t0\t100\ta\tx\t+']))
        assert np.isnan(bed.regions[0].score)

    def test_bedgraph_score(self, tmp_path):
        bdg = Bed(write_lines(str(tmp_path / 'a.bdg'), ['chr1\t0\t100\t2.5', 'chr1\t100\t200\tx']))
        scores = [r.score for r in bdg.regions]
        assert scores[0] == 2.5
        assert np.isnan(scores[1])

    def test_gff_properties(self, gff):
        r1, r2 = list(gff.regions)
        assert (r1.source, r1.feature, r1.frame, r1.score, r1.strand) == ('src', 'gene', '0', 5.0, 1)
        assert r1.ID == 'g1'
        assert r1.Name == 'foo'
        assert r2.gene_id == 'g2'
        assert np.isnan(r2.score)
        assert {'ID', 'Name', 'source', 'feature', 'frame'} <= set(r1.attributes)

    def test_gff_empty_attributes(self, tmp_path):
        gff = Bed(write_lines(str(tmp_path / 'e.gff'), ['chr1\tsrc\tgene\t1\t100\t.\t+\t.\t.']))
        r = gff.regions[0]
        assert 'source' in r.attributes
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            assert r.name is None

    def test_expand_always_copies(self, bed):
        r = bed.regions[0]
        e = r.expand(absolute=10, copy=False)
        assert e is not r
        assert (e.start, e.end) == (1, 110)
        assert (r.start, r.end) == (1, 100)

    def test_copy(self, bed):
        c = bed.regions[0].copy()
        assert type(c) is GenomicRegion
        assert (c.chromosome, c.start, c.end, c.strand, c.score, c.name) == ('chr1', 1, 100, 1, 1.5, 'a')


class TestBed:
    @pytest.fixture
    def bed(self, tmp_path):
        return Bed(write_lines(str(tmp_path / 'a.bed'), BED6))

    def test_context_manager(self, bed):
        with bed as b:
            assert b is bed

    def test_file_type_and_len(self, bed):
        assert bed.file_type == 'bed'
        assert len(bed.regions) == 3
        assert bed._region_len() == 3

    def test_get_regions(self, bed):
        assert coords([bed._get_regions(0)]) == [('chr1', 1, 100)]
        assert coords(bed._get_regions(slice(1, 3))) == [('chr1', 101, 200), ('chr2', 1, 50)]
        assert coords(bed._get_regions('chr1:150-160')) == [('chr1', 101, 200)]
        assert coords(bed._get_regions(GenomicRegion('chr1', None, 100))) == [('chr1', 1, 100)]

    def test_lazy_subset(self, bed):
        assert coords(r.copy() for r in bed.regions('chr1', lazy=True)) == \
            [('chr1', 1, 100), ('chr1', 101, 200)]

    def test_chromosomes(self, bed):
        assert bed.chromosomes() == ['chr1', 'chr2']
        assert bed.chromosome_lengths == {'chr1': 200, 'chr2': 50}

    def test_merge_overlapping_first_group(self, tmp_path):
        bed = Bed(write_lines(str(tmp_path / 'm.bed'), [
            'chr1\t0\t100\tn\t1\t+', 'chr1\t50\t150\tn\t3\t+', 'chr1\t1000\t2000\tn\t.\t+']))
        merged = list(bed.merge_overlapping())
        assert [(i.chrom, i.start, i.end) for i in merged] == [('chr1', 0, 150), ('chr1', 1000, 2000)]
        assert float(merged[0].score) == pytest.approx(2.0)  # 100 bp at 1, 100 bp at 3
        assert merged[1].score == 'nan'
        assert (merged[0].name, merged[0].strand) == ('n', '+')

    def test_intervals_property_dunder(self, bed):
        with pytest.raises(AttributeError):
            bed.intervals.__no_such_dunder__

    def test_merge_overlapping_presorted(self, tmp_path):
        bed = Bed(write_lines(str(tmp_path / 'm.bed'), [
            'chr1\t0\t100', 'chr1\t100\t200', 'chr1\t150\t300', 'chr2\t0\t100']))
        merged = [(i.chrom, i.start, i.end) for i in bed.merge_overlapping(sort=False)]
        # adjacent intervals (0-100, 100-200) are not merged
        assert merged == [('chr1', 0, 100), ('chr1', 100, 300), ('chr2', 0, 100)]
        assert merged == [(i.chrom, i.start, i.end) for i in bed.merge_overlapping()]

    def test_intervals_property(self, bed):
        # callable like RegionBased.intervals ...
        assert bed.intervals('chr1:1-100') == [(1, 100, 1.5)]
        # ... and otherwise pybedtools' IntervalFile
        assert len(list(bed.intervals)) == 3
        assert bed.intervals.count_hits(bed.regions[0]._interval) >= 1


class TestBedpe:
    def test_minimal_columns(self, tmp_path):
        bp = Bedpe(write_lines(str(tmp_path / 'a.bedpe'), ['chr1\t0\t100\tchr2\t200\t300']))
        r = bp.regions[0]
        assert bp.file_type == 'bedpe'
        assert np.isnan(r.score)
        assert (r.name, r.strand, r.strand1, r.strand2) == ('.', None, '.', '.')
        assert (r.chromosome2, r.start2, r.end2) == ('chr2', 201, 300)

    def test_full_columns(self, tmp_path):
        bp = Bedpe(write_lines(str(tmp_path / 'a.bedpe'),
                               ['chr1\t0\t100\tchr2\t200\t300\tpair\t7\t+\t-']))
        r = bp.regions[0]
        assert (r.name, r.score, r.strand, r.strand1, r.strand2) == ('pair', 7.0, 1, '+', '-')
        (a, b), = list(bp.region_pairs())
        assert (a.chromosome, a.start, a.end, a.strand, a.score) == ('chr1', 1, 100, 1, 7.0)
        assert (b.chromosome, b.start, b.end, b.strand, b.score) == ('chr2', 201, 300, -1, 7.0)

    def test_too_few_columns(self, tmp_path):
        bp = Bedpe(write_lines(str(tmp_path / 'a.bedpe'), ['chr1\t0\t100']))
        with pytest.raises(ValueError):
            bp.regions[0]


class TestBigWig:
    @pytest.fixture
    def bw_file(self, tmp_path):
        f = str(tmp_path / 'a.bw')
        bw = pyBigWig.open(f, 'w')
        bw.addHeader([('chr1', 1000), ('chr2', 500)])
        bw.addEntries(['chr1', 'chr1', 'chr2'], [0, 100, 0], ends=[100, 200, 50], values=[1.0, 2.0, 3.0])
        bw.close()
        return f

    @pytest.fixture(params=[False, True], ids=['file', 'memory'])
    def bw(self, request, bw_file):
        bw = BigWig(bw_file)
        if request.param:
            bw.load_intervals_into_memory()
        return bw

    def test_construction(self, bw_file):
        assert BigWig(pyBigWig.open(bw_file)).file_type == 'bw'
        with BigWig(bw_file) as bw:
            assert len(bw) == 3

    def test_iteration(self, bw):
        assert [(r.chromosome, r.start, r.end, r.score) for r in bw.regions] == \
            [('chr1', 1, 100, 1.0), ('chr1', 101, 200, 2.0), ('chr2', 1, 50, 3.0)]
        assert coords(r.copy() for r in bw.regions(lazy=True)) == \
            [('chr1', 1, 100), ('chr1', 101, 200), ('chr2', 1, 50)]

    def test_subset(self, bw):
        assert coords(bw.regions('chr1:150-1000')) == [('chr1', 101, 200)]
        assert coords(r.copy() for r in bw.regions('chr1', lazy=True)) == \
            [('chr1', 1, 100), ('chr1', 101, 200)]
        assert coords(bw['chr1:1-1']) == [('chr1', 1, 100)]
        assert coords(bw[GenomicRegion('chr2', 1, 10)]) == [('chr2', 1, 50)]

    def test_subset_list_of_regions(self, bw):
        hits = list(bw._region_subset([GenomicRegion('chr1', 1, 10), GenomicRegion('chr2', 1, 10)]))
        assert coords(hits) == [('chr1', 1, 100), ('chr2', 1, 50)]

    def test_query_beyond_chromosome_end(self, bw):
        assert bw.region_intervals('chr1:150-5000') == [(101, 200, 2.0)]
        assert bw.region_intervals('chr2:501-600') == []

    def test_intervals_binned(self, bw):
        bins = bw.intervals('chr1:1-200', bins=2)
        assert bins == ((1, 100, 1.0), (101, 200, 2.0))

    def test_chromosomes(self, bw):
        assert bw.chromosomes() == ['chr1', 'chr2']
        assert bw.chromosome_lengths == {'chr1': 1000, 'chr2': 500}

    def test_region_stats(self, bw):
        assert bw.region_stats('chr1:1-100') == [1.0]
        assert bw.region_stats(GenomicRegion('chr1', 1, 200), bins=2, stat='max') == [1.0, 2.0]
        assert bw.region_stats('chr2') == [3.0]

    def test_getattr_forwarding(self, bw):
        assert bw.isBigWig()
        assert bw.header()['nLevels'] >= 0
        with pytest.raises(AttributeError):
            bw.no_such_method

    def test_getitem_int_unsupported(self, bw):
        with pytest.raises(TypeError):
            bw[0]

    def test_pybigwig_error_reraised(self, bw_file):
        class FailingBigWig:
            def chroms(self, chromosome):
                return 1000

            def intervals(self, *args):
                raise RuntimeError("Invalid interval bounds!")

        bw = BigWig(bw_file)
        bw.bw = FailingBigWig()
        with pytest.raises(RuntimeError):
            bw._region_intervals(GenomicRegion('chr1', 1, 10))

    def test_open_bounds(self, bw):
        assert bw._region_intervals(GenomicRegion('chr1')) == [(1, 100, 1.0), (101, 200, 2.0)]
        assert bw._region_intervals(GenomicRegion('chr1', 300, 200)) == []


class TestBedRegion:
    def test_all_fields(self):
        r = BedRegion('chr1\t9\t100\tn\t3.5\t-\t19\t90\t255,0,0\t2\t10,20\t0,70', ix=3)
        assert (r.chromosome, r.start, r.end, r.name, r.score, r.strand) == ('chr1', 10, 100, 'n', 3.5, -1)
        assert (r.thick_start, r.thick_end, r.item_rgb) == (20, 90, ['255', '0', '0'])
        assert (r.block_count, r.block_sizes, r.block_starts) == (2, [10, 20], [0, 70])
        assert r.ix == 3
        assert len(r.attributes) == 12

    def test_bedgraph_non_numeric(self):
        assert np.isnan(BedRegion(('chr1', '0', '10', 'x')).score)
        assert BedRegion(('chr1', '0', '10', '2.5')).score == 2.5

    def test_minimal_fields(self):
        r = BedRegion(('chr1', '0', '10'))
        assert r.attributes == ('chromosome', 'start', 'end')
        assert r.name is None
        assert np.isnan(r.score)
        for attribute in ('thick_start', 'thick_end', 'item_rgb', 'block_count', 'block_sizes',
                          'block_starts'):
            assert getattr(r, attribute) is None
        assert coords([r.copy()]) == [('chr1', 1, 10)]


class TestGffRegion:
    def test_gtf(self):
        r = GffRegion('chr1\tsrc\texon\t1\t100\t.\t-\t2\tgene_id "g1"; transcript_id "t1";', ix=1)
        assert (r.seqname, r.chromosome, r.source, r.feature, r.start, r.end) == \
            ('chr1', 'chr1', 'src', 'exon', 1, 100)
        assert (r.name, r.strand, r.frame, r.ix) == (None, -1, '2', 1)
        assert r.gene_id == 'g1'
        assert r.attribute_dict == {'gene_id': 'g1', 'transcript_id': 't1'}
        assert r.attributes == ['ix', 'chromosome', 'source', 'feature', 'start', 'end', 'score',
                                'strand', 'frame', 'gene_id', 'transcript_id']

    def test_gff3(self):
        r = GffRegion(('chr1', 'src', 'gene', '1', '100', '.', '+', '.', 'ID=g1;Parent=p1;flag'))
        assert r.attribute_dict == {'ID': 'g1', 'Parent': 'p1'}
        assert r.ID == 'g1'

    def test_missing_attribute(self):
        r = GffRegion('chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=g1')
        with pytest.raises(AttributeError):
            r.no_such_attribute

    def test_unbalanced_quote(self):
        r = GffRegion('chr1\tsrc\tgene\t1\t100\t.\t+\t.\tnote "unclosed; gene_id "g1"')
        assert r.attribute_dict == {'note': '"unclosed', 'gene_id': 'g1'}

    def test_missing_strand(self):
        assert GffRegion(('chr1', 'src', 'gene', '1', '100', '.')).strand is None


class TestTabix:
    @pytest.fixture
    def bed_gz(self, tmp_path):
        return tabix_file(write_lines(str(tmp_path / 'a.bed'), BED6), 'bed')

    @pytest.fixture
    def gff_gz(self, tmp_path):
        return tabix_file(write_lines(str(tmp_path / 'a.gff'), GFF), 'gff')

    def test_presets(self, bed_gz, gff_gz, tmp_path):
        assert Tabix(bed_gz).file_type == 'bed'
        assert Tabix(bed_gz)._region_object is BedRegion
        assert Tabix(gff_gz).file_type == 'gff'
        assert Tabix(gff_gz)._region_object is GffRegion
        assert Tabix(bed_gz, preset='bdg')._region_object is BedRegion
        assert Tabix(bed_gz, preset='vcf')._region_object is VcfRegion
        assert Tabix(gff_gz, preset='gtf')._region_object is GffRegion
        assert Tabix(bed_gz, preset=GffRegion)._region_object is GffRegion
        with pytest.raises(ValueError):
            Tabix(bed_gz, preset='xyz')

    def test_unknown_extension(self, tmp_path):
        f = tabix_file(write_lines(str(tmp_path / 'a.txt'), ['chr1\t0\t100']), 'bed')
        with pytest.raises(ValueError):
            Tabix(f)
        assert Tabix(f, preset='bed').file_type == 'txt'

    def test_gzip_extension(self, bed_gz, tmp_path):
        alt = str(tmp_path / 'b.bed.gzip')
        os.rename(bed_gz, alt)
        os.rename(bed_gz + '.tbi', alt + '.tbi')
        assert Tabix(alt).file_type == 'bed'

    def test_regions(self, bed_gz):
        tb = Tabix(bed_gz)
        assert tb._estimate_region_bounds is False
        assert list(tb.chromosomes()) == ['chr1', 'chr2']
        assert coords(tb.regions) == [('chr1', 1, 100), ('chr1', 101, 200), ('chr2', 1, 50)]
        assert coords(tb.regions('chr1')) == [('chr1', 1, 100), ('chr1', 101, 200)]
        assert coords(tb.regions('chr1:150-160')) == [('chr1', 101, 200)]
        assert tb.chromosome_lengths == {'chr1': 200, 'chr2': 50}
        assert len(tb) == 3

    def test_unknown_contig(self, bed_gz):
        with pytest.warns(UserWarning):
            assert list(Tabix(bed_gz).regions('chrX:1-10')) == []

    def test_invalid_range_reraised(self, bed_gz):
        with pytest.raises(ValueError):
            list(Tabix(bed_gz).regions('chr1:0-10'))

    def test_bed_strand(self, bed_gz):
        assert [r.strand for r in Tabix(bed_gz).regions] == [1, -1, None]

    def test_vcf(self, tmp_path):
        vcf = write_lines(str(tmp_path / 'a.vcf'), [
            '##fileformat=VCFv4.2',
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
            'chr1\t100\trs1\tACG\tA,T\t50\tPASS\tDP=10',
            'chr1\t200\t.\tA\tG\t.\tq10\t.'])
        tb = Tabix(tabix_file(vcf, 'vcf'))
        assert tb.file_type == 'vcf'
        r1, r2 = list(tb.regions)
        assert (r1.chromosome, r1.start, r1.end, r1.strand) == ('chr1', 100, 102, None)
        assert (r1.name, r1.ref, r1.alt, r1.score, r1.filter, r1.info) == \
            ('rs1', 'ACG', ['A', 'T'], 50.0, 'PASS', 'DP=10')
        assert r2.name is None
        assert np.isnan(r2.score)
        assert coords(tb.regions('chr1:150-250')) == [('chr1', 200, 200)]
        assert r1.copy().ref == 'ACG'

    def test_vcf_region_minimal(self):
        r = VcfRegion(('chr1', '5', '.', 'A', 'G'), ix=2)
        assert (r.start, r.end, r.ix) == (5, 5, 2)
        assert np.isnan(r.score)
        assert (r.filter, r.info) == (None, None)

    def test_gff(self, gff_gz):
        rs = list(Tabix(gff_gz).regions)
        assert coords(rs) == [('chr1', 1, 100), ('chr1', 101, 200)]
        assert rs[0].ID == 'g1'

    def test_load(self, bed_gz):
        assert isinstance(load(bed_gz), Tabix)

    @pytest.mark.parametrize('name,preset,expected', [
        ('a.bed', None, 'bed'), ('a.bdg', None, 'bed'), ('a.gtf', None, 'gff'), ('a.txt', 'bed', 'bed')])
    def test_to_tabix(self, tmp_path, name, preset, expected):
        if expected == 'gff':
            f = write_lines(str(tmp_path / name), GFF)
        else:
            f = write_lines(str(tmp_path / name), BED6)
        tb = Tabix.to_tabix(f, preset=preset)
        assert isinstance(tb, Tabix)
        assert os.path.exists(f)  # original kept
        assert coords(tb.regions)[0] == ('chr1', 1, 100)

    def test_to_tabix_unknown(self, tmp_path):
        with pytest.raises(ValueError):
            Tabix.to_tabix(write_lines(str(tmp_path / 'a.txt'), BED6))


class TestGenomicDataFrame:
    @pytest.fixture
    def gdf(self):
        return GenomicDataFrame({'chromosome': ['chr1', 'chr1', 'chr2'], 'start': [1, 101, 1],
                                 'end': [100, 200, 50], 'score': [1.0, 2.0, 3.0]})

    def test_basics(self, gdf):
        assert gdf.file_type == 'dataframe'
        assert gdf._estimate_region_bounds is True
        assert len(gdf.regions) == 3
        assert list(gdf.chromosomes()) == ['chr1', 'chr2']

    def test_iteration(self, gdf):
        rs = list(gdf.regions)
        assert coords(rs) == [('chr1', 1, 100), ('chr1', 101, 200), ('chr2', 1, 50)]
        assert [r.ix for r in rs] == [0, 1, 2]
        assert [r.score for r in rs] == [1.0, 2.0, 3.0]

    def test_get_regions(self, gdf):
        assert coords([gdf.regions[1]]) == [('chr1', 101, 200)]
        assert coords(gdf.regions[0:2]) == [('chr1', 1, 100), ('chr1', 101, 200)]

    def test_subset(self, gdf):
        assert coords(gdf.regions('chr1:150-160')) == [('chr1', 101, 200)]
        assert coords(r.copy() for r in gdf.regions('chr1', lazy=True)) == \
            [('chr1', 1, 100), ('chr1', 101, 200)]

    def test_region_intervals(self, gdf):
        assert gdf.region_intervals('chr1') == [(1, 100, 1.0), (101, 200, 2.0)]

    def test_contains(self, gdf):
        assert GenomicRegion('chr1', 150, 160) in gdf
        assert 'chr1:150-160' in gdf
        assert 'chr3:1-10' not in gdf
        assert 'chr1:x-y' not in gdf
        assert 'start' in gdf  # column names still work

    def test_chromosomes_without_column(self):
        with pytest.raises(AttributeError):
            GenomicDataFrame({'start': [1], 'end': [2]}).chromosomes()

    def test_sub_rows(self, gdf):
        assert [ix for ix, _ in gdf._sub_rows('chr1:1-150')] == [0]
        assert [ix for ix, _ in gdf._sub_rows(['chr1:1-200', GenomicRegion('chr2', 1, 50)])] == [0, 1, 2]
        assert [ix for ix, _ in gdf._sub_rows(GenomicRegion('chr2'))] == [2]

    def test_read_table(self, tmp_path):
        f = write_lines(str(tmp_path / 't.tsv'), ['chromosome\tstart\tend', 'chr1\t1\t100'])
        gdf = GenomicDataFrame.read_table(f)
        assert isinstance(gdf, GenomicDataFrame)
        assert coords(gdf.regions) == [('chr1', 1, 100)]


class TestLoad:
    def test_sam_bam(self, tmp_path):
        sam = write_lines(str(tmp_path / 'a.sam'), [
            '@SQ\tSN:chr1\tLN:1000',
            'r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII'])
        bam = str(tmp_path / 'a.bam')
        pysam.view('-b', '-o', bam, sam, catch_stdout=False)
        assert isinstance(load(sam), pysam.AlignmentFile)
        assert isinstance(load(bam), pysam.AlignmentFile)

    def test_bigwig(self, tmp_path):
        f = str(tmp_path / 'a.bw')
        bw = pyBigWig.open(f, 'w')
        bw.addHeader([('chr1', 1000)])
        bw.addEntries(['chr1'], [0], ends=[100], values=[1.0])
        bw.close()
        assert isinstance(load(f), BigWig)

    def test_bedpe(self, tmp_path):
        assert isinstance(load(write_lines(str(tmp_path / 'a.bedpe'), ['chr1\t0\t100\tchr2\t0\t100'])), Bedpe)

    def test_bedpe_extension_fallback(self, tmp_path):
        f = load(write_lines(str(tmp_path / 'a.bedpe'), ['chr1\t0\t100']))
        assert type(f) is Bed

    def test_gff(self, tmp_path):
        f = load(write_lines(str(tmp_path / 'a.gff'), GFF))
        assert type(f) is Bed
        assert f.file_type == 'gff'

    def test_home_expansion(self, tmp_path, monkeypatch):
        monkeypatch.setenv('HOME', str(tmp_path))
        write_lines(str(tmp_path / 'a.bed'), BED6)
        assert coords(load('~/a.bed').regions)[0] == ('chr1', 1, 100)

    def test_empty(self, tmp_path):
        f = tmp_path / 'empty.bed'
        f.write_text('')
        with pytest.raises(ValueError):
            load(str(f))

    def test_at_sign_text_file(self, tmp_path):
        # looks like a SAM header to the sniffer, but pysam cannot open it
        f = write_lines(str(tmp_path / 'a.txt'), ['@not a sam file'])
        with pytest.raises(ValueError):
            load(f)

    def test_truncated_bigwig(self, tmp_path):
        f = tmp_path / 'broken.bw'
        f.write_bytes(b'\x26\xfc\x8f\x88truncated')  # BigWig magic, no valid content
        with pytest.raises(ValueError):
            load(str(f))

    def test_binary(self, tmp_path):
        f = tmp_path / 'x.bin'
        f.write_bytes(b'\xff\xfe\x00\x01garbage')
        with pytest.raises(ValueError):
            load(str(f))
