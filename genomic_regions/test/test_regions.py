import pytest
import os
import pysam
from genomic_regions.files import write_bed, write_bigwig, write_gff, which
from genomic_regions import *
from genomic_regions.permute import randomize_regions


FIXTURE_CHROMOSOMES = [
    {'name': 'chr1', 'end': 10000},
    {'name': 'chr2', 'end': 15000},
    {'name': 'chr3', 'end': 7000}
]


def fixture_intervals():
    """
    The 29 regions of the shared fixture as 1-based, closed
    (chromosome, start, end) tuples.
    """
    intervals = []
    for chromosome in FIXTURE_CHROMOSOMES:
        for start in range(1, chromosome["end"] - 1000, 1000):
            intervals.append((chromosome["name"], start, start + 999))
    return intervals


def write_lines(file_name, lines):
    with open(file_name, 'w') as f:
        for line in lines:
            f.write(line + '\n')
    return file_name


# Fixture writers below are deliberately hand-written in the on-disk
# conventions of each format and do NOT use the package's own writers.

def hand_written_bed(file_name, intervals):
    # BED: 0-based, half-open
    return write_lines(file_name, ['{}\t{}\t{}\t.\t.\t.'.format(c, s - 1, e)
                                   for c, s, e in intervals])


def hand_written_bedgraph(file_name, intervals):
    return write_lines(file_name, ['{}\t{}\t{}\t1.0'.format(c, s - 1, e)
                                   for c, s, e in intervals])


def hand_written_gff(file_name, intervals):
    # GFF: 1-based, closed
    return write_lines(file_name, ['{}\tsrc\tfeat\t{}\t{}\t.\t.\t.\tID=r{}'.format(c, s, e, i)
                                   for i, (c, s, e) in enumerate(intervals)])


def hand_written_bedpe(file_name, intervals):
    # BEDPE: both ends 0-based, half-open; second end shifted by 1Mb
    return write_lines(file_name, ['{0}\t{1}\t{2}\t{0}\t{3}\t{4}\t.\t.'.format(
        c, s - 1, e, s - 1 + 1000000, e + 1000000) for c, s, e in intervals])


def tabix_file(file_name, preset):
    return pysam.tabix_index(file_name, preset=preset, force=True, keep_original=True)


class TestGenomicRegion:
    def test_from_string(self):
        region1 = GenomicRegion.from_string('chr1')
        assert region1.chromosome == 'chr1'
        assert region1.start is None
        assert region1.end is None
        assert region1.strand is None

        region2 = GenomicRegion.from_string('chr1:0')
        assert region2.chromosome == 'chr1'
        assert region2.start == 0
        assert region2.end == 0
        assert region2.strand is None

        region3 = GenomicRegion.from_string('chr1:0-4956')
        assert region3.chromosome == 'chr1'
        assert region3.start == 0
        assert region3.end == 4956
        assert region3.strand is None

        region4 = GenomicRegion.from_string('chr1:0-4956:-')
        assert region4.chromosome == 'chr1'
        assert region4.start == 0
        assert region4.end == 4956
        assert region4.strand == -1

        region5 = GenomicRegion.from_string('chr1:0-4956:+1')
        assert region5.chromosome == 'chr1'
        assert region5.start == 0
        assert region5.end == 4956
        assert region5.strand == 1

        with pytest.raises(ValueError):
            # invalid start
            GenomicRegion.from_string('chr1:x-4956:-')
        with pytest.raises(ValueError):
            # too many fields
            GenomicRegion.from_string('chr1:0:4956:-')
        with pytest.raises(ValueError):
            # invalid strand
            GenomicRegion.from_string('chr1:0-4956:0')


class RegionBasedTestFactory:
    def setup_method(self, method):
        self.regions = None
        self.empty_regions = None

    def test_get_item(self):
        region = self.regions.regions[0]
        assert isinstance(region, GenomicRegion)
        assert region.chromosome == 'chr1'
        assert region.start == 1
        assert region.end == 1000
        assert region.strand is None

    def test_len(self):
        assert len(self.regions.regions) == 29

    @pytest.mark.parametrize("lazy", [True, False])
    def test_iter(self, lazy):
        region_iter = self.regions.regions(lazy=lazy)

        for i, region in enumerate(region_iter):
            start = 1 + i * 1000
            chromosome = 'chr1'
            if i > 22:
                start -= 23000
                chromosome = 'chr3'
            elif i > 8:
                start -= 9000
                chromosome = 'chr2'

            assert region.chromosome == chromosome
            assert region.start == start

    @pytest.mark.parametrize("lazy", [True, False])
    def test_region_subset(self, lazy):
        region_iter = self.regions.regions('chr1', lazy=lazy)

        for i, region in enumerate(region_iter):
            start = 1 + i * 1000

            assert region.chromosome == 'chr1'
            assert region.start == start

    def test_region_bins(self):
        bins = self.regions.region_bins(GenomicRegion(chromosome='chr1', start=3400, end=8100))
        assert bins.start == 3
        assert bins.stop == 9

        bins = self.regions.region_bins('chr2:1-5000')
        assert bins.start == 9
        assert bins.stop == 14

        bins = self.regions.region_bins('chr2:1-5001')
        assert bins.start == 9
        assert bins.stop == 15

    @pytest.mark.parametrize("lazy", [True, False])
    def test_subset(self, lazy):
        # this is essentially the same as region_bins
        intersect = self.regions.subset(GenomicRegion(chromosome='chr1', start=3400, end=8100),
                                        lazy=lazy)
        assert len(list(intersect)) == 6


class TestRegionWrapper(RegionBasedTestFactory):
    def setup_method(self, method):
        chromosomes = [
            {'name': 'chr1', 'end': 10000},
            {'name': 'chr2', 'end': 15000},
            {'name': 'chr3', 'end': 7000}
        ]

        regions = []
        for chromosome in chromosomes:
            for start in range(1, chromosome["end"] - 1000, 1000):
                regions.append(GenomicRegion(start=start, end=start + 999, chromosome=chromosome["name"]))
        self.regions = RegionWrapper(regions)
        self.empty_regions = RegionWrapper([])

    def test_add_region(self):
        # GenomicRegion
        self.empty_regions.add_region(GenomicRegion(start=1, end=1000, chromosome='chr1'))
        assert self.empty_regions[0].start == 1
        assert self.empty_regions[0].end == 1000
        assert self.empty_regions[0].chromosome == 'chr1'

        # dict
        self.empty_regions.add_region({'start': 1001, 'end': 2000, 'chromosome': 'chr1'})
        assert self.empty_regions[1].start == 1001
        assert self.empty_regions[1].end == 2000
        assert self.empty_regions[1].chromosome == 'chr1'

        # list
        self.empty_regions.add_region(['chr1', 2001, 3000])
        assert self.empty_regions[2].start == 2001
        assert self.empty_regions[2].end == 3000
        assert self.empty_regions[2].chromosome == 'chr1'


class TestBed(RegionBasedTestFactory):
    @pytest.fixture(autouse=True)
    def setup_method(self, tmpdir):
        chromosomes = [
            {'name': 'chr1', 'end': 10000},
            {'name': 'chr2', 'end': 15000},
            {'name': 'chr3', 'end': 7000}
        ]

        regions = []
        for chromosome in chromosomes:
            for start in range(1, chromosome["end"] - 1000, 1000):
                regions.append(GenomicRegion(start=start, end=start + 999, chromosome=chromosome["name"]))

        bed_file = os.path.join(str(tmpdir), 'test.bed')
        write_bed(bed_file, regions)

        self.regions = Bed(bed_file)


class TestBigWig(RegionBasedTestFactory):
    @pytest.fixture(autouse=True)
    def setup_method(self, tmpdir):
        chromosomes = [
            {'name': 'chr1', 'end': 10000},
            {'name': 'chr2', 'end': 15000},
            {'name': 'chr3', 'end': 7000}
        ]

        regions = []
        for chromosome in chromosomes:
            for start in range(1, chromosome["end"] - 1000, 1000):
                regions.append(GenomicRegion(start=start, end=start + 999, chromosome=chromosome["name"]))

        bw_file = os.path.join(str(tmpdir), 'test.bw')
        write_bigwig(bw_file, regions)

        self.regions = BigWig(bw_file)

    def test_get_item(self):
        pass


class TestBigWigMemory(RegionBasedTestFactory):
    @pytest.fixture(autouse=True)
    def setup_method(self, tmpdir):
        chromosomes = [
            {'name': 'chr1', 'end': 10000},
            {'name': 'chr2', 'end': 15000},
            {'name': 'chr3', 'end': 7000}
        ]

        regions = []
        for chromosome in chromosomes:
            for start in range(1, chromosome["end"] - 1000, 1000):
                regions.append(GenomicRegion(start=start, end=start + 999, chromosome=chromosome["name"]))

        bw_file = os.path.join(str(tmpdir), 'test.bw')
        write_bigwig(bw_file, regions)

        self.regions = BigWig(bw_file)
        self.regions.load_intervals_into_memory()

    def test_get_item(self):
        pass


@pytest.mark.skipif(which('tabix') is None, reason="Cannot find tabix in PATH")
class TestTabix(RegionBasedTestFactory):
    @pytest.fixture(autouse=True)
    def setup_method(self, tmpdir):
        chromosomes = [
            {'name': 'chr1', 'end': 10000},
            {'name': 'chr2', 'end': 15000},
            {'name': 'chr3', 'end': 7000}
        ]

        regions = []
        for chromosome in chromosomes:
            for start in range(1, chromosome["end"] - 1000, 1000):
                regions.append(GenomicRegion(start=start, end=start + 999, chromosome=chromosome["name"]))

        bed_file = os.path.join(str(tmpdir), 'test.bed')
        write_bed(bed_file, regions)
        bed = Bed(bed_file)
        bed.tabix()

        tabix_file = os.path.join(str(tmpdir), 'test.bed.gz')

        self.regions = Tabix(tabix_file)

    def test_get_item(self):
        pass


class TestGenomicDataFrame(RegionBasedTestFactory):
    @pytest.fixture(autouse=True)
    def setup_method(self, tmpdir):
        chromosomes = [
            {'name': 'chr1', 'end': 10000},
            {'name': 'chr2', 'end': 15000},
            {'name': 'chr3', 'end': 7000}
        ]

        regions = []
        for chromosome in chromosomes:
            for start in range(1, chromosome["end"] - 1000, 1000):
                regions.append(GenomicRegion(start=start, end=start + 999, chromosome=chromosome["name"]))

        chromosome_list = [r.chromosome for r in regions]
        start_list = [r.start for r in regions]
        end_list = [r.end for r in regions]

        data = {
            'chromosome': chromosome_list,
            'start': start_list,
            'end': end_list,
        }

        self.regions = GenomicDataFrame(data)


class TestBedHandWritten(RegionBasedTestFactory):
    @pytest.fixture(autouse=True)
    def setup_method(self, tmpdir):
        bed_file = hand_written_bed(os.path.join(str(tmpdir), 'test.bed'), fixture_intervals())
        self.regions = Bed(bed_file)


class TestLoadBedHandWritten(RegionBasedTestFactory):
    @pytest.fixture(autouse=True)
    def setup_method(self, tmpdir):
        bed_file = hand_written_bed(os.path.join(str(tmpdir), 'test.bed'), fixture_intervals())
        self.regions = load(bed_file)


class TestBedGraphHandWritten(RegionBasedTestFactory):
    @pytest.fixture(autouse=True)
    def setup_method(self, tmpdir):
        bdg_file = hand_written_bedgraph(os.path.join(str(tmpdir), 'test.bdg'), fixture_intervals())
        self.regions = load(bdg_file)

    def test_get_item(self):
        pass


class TestBedGffHandWritten(RegionBasedTestFactory):
    @pytest.fixture(autouse=True)
    def setup_method(self, tmpdir):
        gff_file = hand_written_gff(os.path.join(str(tmpdir), 'test.gff'), fixture_intervals())
        self.regions = load(gff_file)
        assert isinstance(self.regions, Bed)


class TestBedpeHandWritten(RegionBasedTestFactory):
    @pytest.fixture(autouse=True)
    def setup_method(self, tmpdir):
        bedpe_file = hand_written_bedpe(os.path.join(str(tmpdir), 'test.bedpe'), fixture_intervals())
        self.regions = load(bedpe_file)
        assert isinstance(self.regions, Bedpe)

    @pytest.mark.parametrize("lazy", [True, False])
    def test_region_pairs(self, lazy):
        for (c, s, e), (r1, r2) in zip(fixture_intervals(), self.regions.region_pairs(lazy=lazy)):
            assert (r1.chromosome, r1.start, r1.end) == (c, s, e)
            assert (r2.chromosome, r2.start, r2.end) == (c, s + 1000000, e + 1000000)

    @pytest.mark.parametrize("lazy", [True, False])
    def test_pair_attributes(self, lazy):
        for (c, s, e), r in zip(fixture_intervals(), self.regions.regions(lazy=lazy)):
            assert (r.start, r.start1, r.end1) == (s, s, e)
            assert (r.start2, r.end2) == (s + 1000000, e + 1000000)


class TestTabixBedHandWritten(RegionBasedTestFactory):
    @pytest.fixture(autouse=True)
    def setup_method(self, tmpdir):
        bed_file = hand_written_bed(os.path.join(str(tmpdir), 'test.bed'), fixture_intervals())
        self.regions = Tabix(tabix_file(bed_file, 'bed'))

    def test_get_item(self):
        pass


class TestTabixGffHandWritten(RegionBasedTestFactory):
    @pytest.fixture(autouse=True)
    def setup_method(self, tmpdir):
        gff_file = hand_written_gff(os.path.join(str(tmpdir), 'test.gff'), fixture_intervals())
        self.regions = Tabix(tabix_file(gff_file, 'gff'))

    def test_get_item(self):
        pass


# Two adjacent 1000bp regions: bases 1-1000 and 1001-2000
EDGE_INTERVALS = [('chr1', 1, 1000), ('chr1', 1001, 2000)]


def _build_backend(kind, tmpdir, intervals):
    d = str(tmpdir)
    if kind == 'bed':
        return Bed(hand_written_bed(os.path.join(d, 'e.bed'), intervals))
    if kind == 'gff':
        return load(hand_written_gff(os.path.join(d, 'e.gff'), intervals))
    if kind == 'bedpe':
        return load(hand_written_bedpe(os.path.join(d, 'e.bedpe'), intervals))
    if kind == 'tabix_bed':
        return Tabix(tabix_file(hand_written_bed(os.path.join(d, 'e.bed'), intervals), 'bed'))
    if kind == 'tabix_gff':
        return Tabix(tabix_file(hand_written_gff(os.path.join(d, 'e.gff'), intervals), 'gff'))
    if kind == 'bigwig':
        regions = [GenomicRegion(c, s, e, score=1.0) for c, s, e in intervals]
        return BigWig(write_bigwig(os.path.join(d, 'e.bw'), regions))
    if kind == 'wrapper':
        return RegionWrapper([GenomicRegion(c, s, e) for c, s, e in intervals])
    if kind == 'dataframe':
        return GenomicDataFrame({'chromosome': [i[0] for i in intervals],
                                 'start': [i[1] for i in intervals],
                                 'end': [i[2] for i in intervals]})
    raise ValueError(kind)


ALL_BACKENDS = ['bed', 'gff', 'bedpe', 'tabix_bed', 'tabix_gff', 'bigwig', 'wrapper', 'dataframe']


class TestCoordinateConvention:
    @pytest.mark.parametrize("kind", ALL_BACKENDS)
    @pytest.mark.parametrize("query,expected", [
        ('chr1:1-1000', [(1, 1000)]),
        ('chr1:1000-1000', [(1, 1000)]),
        ('chr1:1001-1001', [(1001, 2000)]),
        ('chr1:1000-1001', [(1, 1000), (1001, 2000)]),
        ('chr1:1-1', [(1, 1000)]),
        ('chr1:2000-2000', [(1001, 2000)]),
        ('chr1:2001-3000', []),
    ])
    def test_subset_edges(self, tmpdir, kind, query, expected):
        rb = _build_backend(kind, tmpdir, EDGE_INTERVALS)
        assert [(r.start, r.end) for r in rb.regions(query)] == expected

    def test_bed_get_regions_with_region(self, tmpdir):
        rb = _build_backend('bed', tmpdir, EDGE_INTERVALS)
        hits = rb._get_regions(GenomicRegion('chr1', 1001, 1001))
        assert [(r.start, r.end) for r in hits] == [(1001, 2000)]
        hits = rb._get_regions(GenomicRegion('chr1', 1000, 1000))
        assert [(r.start, r.end) for r in hits] == [(1, 1000)]

    def test_cross_backend(self, tmpdir):
        expected = [(s, e) for _, s, e in fixture_intervals()]
        for kind in ALL_BACKENDS:
            sub = tmpdir.mkdir(kind)
            rb = _build_backend(kind, sub, fixture_intervals())
            assert [(r.start, r.end) for r in rb.regions] == expected, kind
            assert [(r.start, r.end) for r in rb.regions('chr2')] == expected[9:23], kind

    def test_pbt_region_lazy_and_copy(self, tmpdir):
        rb = _build_backend('bed', tmpdir, EDGE_INTERVALS)
        lazy = [r.copy() for r in rb.regions(lazy=True)]
        assert [(r.chromosome, r.start, r.end) for r in lazy] == EDGE_INTERVALS
        r = rb.regions[0]
        assert 'start' in r.attributes
        assert r.expand(absolute=10).start == 1
        assert (r + 5).start == 6

    def test_bed_thick_start(self, tmpdir):
        bed_file = write_lines(os.path.join(str(tmpdir), 't.bed'),
                               ['chr1\t99\t200\tx\t0\t+\t109\t190'])
        r = next(iter(Tabix(tabix_file(bed_file, 'bed')).regions))
        assert (r.start, r.end, r.thick_start, r.thick_end) == (100, 200, 110, 190)

    def test_dataframe_subset_closed(self):
        df = _build_backend('dataframe', None, EDGE_INTERVALS)
        assert [(r.start, r.end) for r in df.regions('chr1:1000-1000')] == [(1, 1000)]


class TestWriters:
    def test_as_bed_line(self):
        fields = GenomicRegion('chr1', 1, 100, score=1.).as_bed_line().split('\t')
        assert fields[:3] == ['chr1', '0', '100']

    def test_as_gff_line(self):
        fields = GenomicRegion('chr1', 1, 100, score=1.).as_gff_line().split('\t')
        assert fields[3:5] == ['1', '100']

    def test_write_bed_and_gff(self, tmpdir):
        regions = [GenomicRegion(c, s, e) for c, s, e in EDGE_INTERVALS]
        bed_file = write_bed(os.path.join(str(tmpdir), 'w.bed'), regions)
        gff_file = write_gff(os.path.join(str(tmpdir), 'w.gff'), regions)
        with open(bed_file) as f:
            assert [line.split('\t')[1:3] for line in f] == [['0', '1000'], ['1000', '2000']]
        with open(gff_file) as f:
            assert [line.split('\t')[3:5] for line in f] == [['1', '1000'], ['1001', '2000']]

    def test_round_trips(self, tmpdir):
        d = str(tmpdir)
        regions = [GenomicRegion(c, s, e, score=1.0) for c, s, e in fixture_intervals()]
        expected = [(r.chromosome, r.start, r.end) for r in regions]

        bed_file = write_bed(os.path.join(d, 'rt.bed'), regions)
        gff_file = write_gff(os.path.join(d, 'rt.gff'), regions)
        bw_file = write_bigwig(os.path.join(d, 'rt.bw'), regions)
        backends = {
            'bed': load(bed_file),
            'gff': load(gff_file),
            'bigwig': load(bw_file),
            'tabix_bed': Tabix(tabix_file(bed_file, 'bed')),
            'tabix_gff': Tabix(tabix_file(gff_file, 'gff')),
        }
        for kind, rb in backends.items():
            assert [(r.chromosome, r.start, r.end) for r in rb.regions] == expected, kind

        # re-export through the to_* methods and read back again
        for kind, rb in backends.items():
            rb.to_bed(os.path.join(d, kind + '.bed'))
            rb.to_gff(os.path.join(d, kind + '.gff'))
            for ext in ('bed', 'gff'):
                rb2 = load(os.path.join(d, kind + '.' + ext))
                assert [(r.chromosome, r.start, r.end) for r in rb2.regions] == expected, (kind, ext)


class TestClosedIntervalArithmetic:
    def test_len(self):
        assert len(GenomicRegion('chr1', 1, 100)) == 100
        assert len(GenomicRegion('chr1', 5, 5)) == 1

    def test_overlap(self):
        r = GenomicRegion('chr1', 1, 100)
        assert r.overlap(r) == len(r)
        assert r.overlap('chr1:100-200') == 1
        assert r.overlap('chr1:101-200') == 0
        assert r.overlap('chr1:50-60') == 11

    def test_expand_clamps_to_one(self):
        r = GenomicRegion('chr1', 1, 100)
        assert r.expand(absolute=10).start == 1
        assert r.expand(absolute=60, from_center=True).start == 1
        assert GenomicRegion('chr1', 101, 200).expand(relative=1.0).start == 1

    def test_merge_overlapping_regions(self):
        merged = merge_overlapping_regions([GenomicRegion('chr1', 1, 100),
                                            GenomicRegion('chr1', 100, 200),
                                            GenomicRegion('chr1', 201, 300)])
        assert [(r.start, r.end) for r in merged] == [(1, 200), (201, 300)]

    @pytest.mark.parametrize("method", ['unconstrained', 'spacing'])
    def test_randomize_preserves_length(self, method):
        regions = [GenomicRegion('chr1', 1, 100), GenomicRegion('chr1', 151, 160),
                   GenomicRegion('chr1', 301, 1000)]
        lengths = sorted(len(r) for r in regions)
        random_regions = randomize_regions(regions, method=method,
                                           chromosome_sizes={'chr1': 2000})
        assert sorted(len(r) for r in random_regions) == lengths
        for r in random_regions:
            assert 1 <= r.start <= r.end <= 2000
        if method == 'spacing':
            random_regions = sorted(random_regions, key=lambda r: r.start)
            gaps = sorted(b.start - a.end - 1 for a, b in zip(random_regions, random_regions[1:]))
            assert gaps == sorted([50, 140])
