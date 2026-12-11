import pytest

from genomic_regions import GenomicRegion, as_region, merge_overlapping_regions


class TestConstruction:
    @pytest.mark.parametrize('strand,expected', [
        ('+', 1), ('-', -1), ('.', None), (0, None), ('0', None), (None, None), (1, 1), (-1, -1)])
    def test_strand_normalisation(self, strand, expected):
        assert GenomicRegion('chr1', 1, 10, strand=strand).strand == expected

    def test_unrecognised_strand_kept(self):
        assert GenomicRegion('chr1', 1, 10, strand='x').strand == 'x'

    def test_update_normalises_strand(self):
        r = GenomicRegion('chr1', 1, 10)
        r.update(strand='-')
        assert r.strand == -1
        r.set_attribute('strand', '.')
        assert r.strand is None

    def test_end_defaults_to_start(self):
        r = GenomicRegion('chr1', 5)
        assert (r.start, r.end) == (5, 5)

    def test_bytes(self):
        r = GenomicRegion(b'chr1', 1, 10, name=b'x')
        assert r.chromosome == 'chr1'
        assert r.name == 'x'
        r.set_attribute(b'other', b'y')
        assert r.other == 'y'

    def test_kwargs_and_attributes(self):
        r = GenomicRegion('chr1', 1, 10, score=2.0)
        r._hidden = 1
        assert set(r.attributes) == {'chromosome', 'start', 'end', 'strand', 'ix', 'score'}

    def test_update(self):
        r = GenomicRegion('chr1', 1, 10)
        r.update(start=5, score=1.0)
        assert (r.start, r.score) == (5, 1.0)


class TestFromString:
    @pytest.mark.parametrize('text,expected', [
        ('chr1', ('chr1', None, None, None)),
        ('chr1:', ('chr1', None, None, None)),
        ('chr1:1000', ('chr1', 1000, 1000, None)),
        ('chr1:1kb-2kb', ('chr1', 1000, 2000, None)),
        ('chr1:1,000-2,000', ('chr1', 1000, 2000, None)),
        ('chr1:1.5Mb-3mb:-', ('chr1', 1500000, 3000000, -1)),
        ('chr1:1-2:+', ('chr1', 1, 2, 1)),
        ('chr1:1-2:1', ('chr1', 1, 2, 1)),
        ('chr1:1-2:-1', ('chr1', 1, 2, -1)),
        (' chr1 : 1 - 2 ', ('chr1', 1, 2, None)),
    ])
    def test_valid(self, text, expected):
        r = GenomicRegion.from_string(text)
        assert (r.chromosome, r.start, r.end, r.strand) == expected

    @pytest.mark.parametrize('text', ['chr1:2-1', 'chr1:1-2:x', 'chr1:1-2:+:x', 'chr1:a-b'])
    def test_invalid(self, text):
        with pytest.raises(ValueError):
            GenomicRegion.from_string(text)


class TestToString:
    @pytest.mark.parametrize('region,expected', [
        (GenomicRegion('chr1', 1, 10), 'chr1:1-10'),
        (GenomicRegion('chr1', 1, 10, strand=1), 'chr1:1-10:+'),
        (GenomicRegion('chr1', 1, 10, strand=-1), 'chr1:1-10:-'),
        (GenomicRegion('chr1'), 'chr1'),
        (GenomicRegion(), ''),
    ])
    def test_to_string(self, region, expected):
        assert region.to_string() == expected
        assert repr(region) == expected

    def test_start_without_end(self):
        r = GenomicRegion('chr1', 5)
        r.end = None
        assert r.to_string() == 'chr1:5'

    def test_round_trip(self):
        for text in ['chr1:1-10', 'chr2:5-6:-', 'chrX']:
            assert GenomicRegion.from_string(text).to_string() == text


class TestAsRegion:
    def test_string(self):
        assert as_region('chr1:1-10') == GenomicRegion('chr1', 1, 10)

    def test_region(self):
        r = GenomicRegion('chr1', 1, 10)
        assert as_region(r) is r

    def test_invalid(self):
        with pytest.raises(ValueError):
            as_region(5)


class TestComparisons:
    r = GenomicRegion('chr1', 101, 200)

    @pytest.mark.parametrize('other,expected', [
        ('chr1:1-100', False), ('chr1:1-101', True), ('chr1:200-300', True), ('chr1:201-300', False),
        ('chr1:150-160', True), ('chr2:101-200', False), ('chr1', True)])
    def test_overlaps(self, other, expected):
        assert self.r.overlaps(other) is expected

    def test_overlaps_open_ended_self(self):
        assert GenomicRegion('chr1').overlaps('chr1:1-10')

    @pytest.mark.parametrize('other,expected', [
        ('chr1:1-100', 0), ('chr1:1-101', 1), ('chr1:150-160', 11), ('chr1:1-1000', 100),
        ('chr2:101-200', 0)])
    def test_overlap(self, other, expected):
        assert self.r.overlap(other) == expected

    @pytest.mark.parametrize('other,expected', [
        ('chr1:101-200', True), ('chr1:150-160', True), ('chr1:100-150', False),
        ('chr1:150-201', False), ('chr2:150-160', False)])
    def test_contains(self, other, expected):
        assert self.r.contains(other) is expected

    def test_equality(self):
        assert self.r == GenomicRegion('chr1', 101, 200)
        assert self.r == 'chr1:101-200'
        assert self.r != 'chr2:101-200'
        assert self.r != 'chr1:100-200'
        assert self.r != 'chr1:101-201'
        assert self.r != 'chr1:101-200:+'
        assert self.r != 'chr1:x-y'
        assert self.r != None  # noqa: E711
        assert not (self.r == 3)


class TestStrand:
    @pytest.mark.parametrize('strand,forward,reverse,string', [
        (1, True, False, '+'), ('+', True, False, '+'), (0, True, False, '+'),
        (-1, False, True, '-'), ('-', False, True, '-'), (None, False, False, '.')])
    def test_strand(self, strand, forward, reverse, string):
        r = GenomicRegion('chr1', 1, 10)
        r.strand = strand  # bypass normalisation to test the raw checks
        assert r.is_forward() is forward
        assert r.is_reverse() is reverse
        assert r.strand_string == string

    def test_five_three_prime(self):
        fwd = GenomicRegion('chr1', 10, 20, strand='+')
        rev = GenomicRegion('chr1', 10, 20, strand='-')
        assert (fwd.five_prime, fwd.three_prime) == (10, 20)
        assert (rev.five_prime, rev.three_prime) == (20, 10)


class TestGeometry:
    def test_center(self):
        assert GenomicRegion('chr1', 1, 100).center == 50.5
        assert GenomicRegion('chr1', 5, 5).center == 5

    def test_len(self):
        assert len(GenomicRegion('chr1', 1, 100)) == 100

    def test_copy(self):
        r = GenomicRegion('chr1', 1, 10, strand=-1, score=3.0, ix=4)
        c = r.copy()
        assert c is not r
        assert (c.chromosome, c.start, c.end, c.strand, c.score, c.ix) == ('chr1', 1, 10, -1, 3.0, 4)
        c.start = 2
        assert r.start == 1

    def test_add_sub(self):
        r = GenomicRegion('chr1', 101, 200)
        assert (r + 50).to_string() == 'chr1:151-250'
        assert (r + '1kb').to_string() == 'chr1:1101-1200'
        assert (r - 100).to_string() == 'chr1:1-100'
        assert r.to_string() == 'chr1:101-200'

    def test_fix_chromosome(self):
        r = GenomicRegion('chr1', 1, 10)
        c = r.fix_chromosome(copy=True)
        assert (r.chromosome, c.chromosome) == ('chr1', '1')
        assert r.fix_chromosome() is r
        assert r.chromosome == '1'
        r.fix_chromosome()
        assert r.chromosome == 'chr1'


class TestExpand:
    r = GenomicRegion('chr1', 1001, 2000)

    @pytest.mark.parametrize('kwargs,expected', [
        (dict(absolute=100), (901, 2100)),
        (dict(absolute='1kb'), (1, 3000)),
        (dict(absolute=5000), (1, 7000)),
        (dict(relative=0.5), (501, 2500)),
        (dict(absolute_left=10, absolute_right=20), (991, 2020)),
        (dict(relative_left=0.1, relative_right=0.2), (901, 2200)),
        (dict(absolute=100, from_center=True), (1400, 1600)),
    ])
    def test_expand(self, kwargs, expected):
        e = self.r.expand(**kwargs)
        assert (e.start, e.end) == expected
        assert (self.r.start, self.r.end) == (1001, 2000)

    def test_in_place(self):
        r = GenomicRegion('chr1', 1001, 2000)
        assert r.expand(absolute=1, copy=False) is r
        assert (r.start, r.end) == (1000, 2001)


class TestLines:
    def test_bed_line_defaults(self):
        assert GenomicRegion('chr1', 1, 10).as_bed_line() == 'chr1\t0\t10\t.\t.\t.'

    def test_bed_line_fields(self):
        r = GenomicRegion('chr1', 1, 10, strand='-', score=5, name='x', v=1, label='y')
        assert r.as_bed_line() == 'chr1\t0\t10\tx\t5\t-'
        assert r.as_bed_line(score_field='v', name_field='label') == 'chr1\t0\t10\ty\t1\t-'

    def test_gff_line_defaults(self):
        assert GenomicRegion('chr1', 1, 10).as_gff_line() == 'chr1\t.\t.\t1\t10\t.\t.\t.\t.'

    def test_gff_line_fields(self):
        r = GenomicRegion('chr1', 1, 10, strand='+', source='src', feature='gene', score=2.0,
                          frame=0, ID='g1', value=0.5, count=3)
        fields = r.as_gff_line().split('\t')
        assert fields[:8] == ['chr1', 'src', 'gene', '1', '10', '2.00e+00', '+', '0']
        group = fields[8]
        assert 'ID "g1";' in group
        assert 'value 5.00e-01;' in group
        assert 'count 3;' in group
        assert 'ix' not in group

    def test_non_numeric_scores(self):
        r = GenomicRegion('chr1', 1, 10, score='high')
        assert r.as_bed_line().split('\t')[4] == 'high'
        assert r.as_gff_line().split('\t')[5] == 'high'
        r = GenomicRegion('chr1', 1, 10, score=None)
        assert r.as_bed_line().split('\t')[4] == '.'

    def test_gff_line_float_format(self):
        r = GenomicRegion('chr1', 1, 10, score=2.0)
        assert r.as_gff_line(float_format='.1f').split('\t')[5] == '2.0'


class TestMergeOverlappingRegions:
    def test_merge(self):
        regions = [GenomicRegion('chr2', 1, 10, strand='+'),
                   GenomicRegion('chr1', 50, 60),
                   GenomicRegion('chr1', 1, 100, strand='-'),
                   GenomicRegion('chr1', 90, 150),
                   GenomicRegion('chr1', 152, 160)]
        merged = merge_overlapping_regions(regions)
        assert [(r.chromosome, r.start, r.end, r.strand) for r in merged] == [
            ('chr1', 1, 150, -1), ('chr1', 152, 160, None), ('chr2', 1, 10, 1)]

    def test_single(self):
        assert merge_overlapping_regions([GenomicRegion('chr1', 1, 10)]) == [GenomicRegion('chr1', 1, 10)]
