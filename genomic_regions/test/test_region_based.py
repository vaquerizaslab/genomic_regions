import numpy as np
import pytest

from genomic_regions import GenomicRegion, RegionBased, RegionWrapper, load, BigWig
from .test_audit_regressions import MinimalRegionBased


def regions():
    return [GenomicRegion('chr1', 1, 100, score=1.0),
            GenomicRegion('chr1', 101, 200, score=2.0),
            GenomicRegion('chr1', 201, 300, score=3.0),
            GenomicRegion('chr2', 1, 50, score=4.0)]


def coords(rs):
    return [(r.chromosome, r.start, r.end) for r in rs]


@pytest.fixture(params=['minimal', 'wrapper'])
def rb(request):
    if request.param == 'minimal':
        return MinimalRegionBased(regions())
    return RegionWrapper(regions())


class TestAbstractHooks:
    def test_not_implemented(self):
        base = RegionBased()
        for call in (lambda: base._region_iter(), lambda: base._get_regions(0),
                     lambda: base._add_region(None), lambda: list(base.regions)):
            with pytest.raises(NotImplementedError):
                call()
        with pytest.raises(NotImplementedError):
            base.add_region(GenomicRegion('chr1', 1, 2))

    def test_file_type(self):
        assert RegionBased().file_type == 'region'
        assert RegionBased()._estimate_region_bounds is True


class TestDefaults:
    def test_len_and_iter(self, rb):
        assert len(rb) == 4
        assert len(rb.regions) == 4
        assert coords(rb) == coords(regions())
        assert coords(iter(rb.regions)) == coords(regions())

    def test_getitem(self, rb):
        assert rb[1] == GenomicRegion('chr1', 101, 200)
        assert rb.regions[1] == GenomicRegion('chr1', 101, 200)
        assert coords(rb.regions[1:3]) == coords(regions()[1:3])
        assert coords(rb.regions(slice(0, 2))) == coords(regions()[:2])

    def test_chromosomes(self, rb):
        assert list(rb.chromosomes()) == ['chr1', 'chr2']

    def test_chromosome_lengths(self, rb):
        assert rb.chromosome_lengths == {'chr1': 300, 'chr2': 50}

    def test_subset(self, rb):
        assert coords(rb.regions('chr1:150-250')) == [('chr1', 101, 200), ('chr1', 201, 300)]
        assert coords(rb.regions[GenomicRegion('chr1', 150, 250)]) == \
            [('chr1', 101, 200), ('chr1', 201, 300)]
        assert coords(rb.subset('chr1')) == coords(regions()[:3])
        assert coords(rb.region_subset('chr2:1-1')) == [('chr2', 1, 50)]

    def test_region_bins(self, rb):
        assert rb.region_bins('chr1:150-250') == slice(1, 3)
        assert rb.region_bins('chr2') == slice(3, 4)

    def test_regions_dict_with_ix(self):
        rs = regions()
        for i, r in enumerate(rs):
            r.ix = i + 10
        assert sorted(RegionWrapper(rs).regions_dict.keys()) == [10, 11, 12, 13]

    def test_contains(self, rb):
        assert rb.contains('chr1:150-160')
        assert 'chr1:150-160' in rb
        assert not rb.contains('chr3:1-10')
        assert not rb.contains('chr1:301-400')
        assert rb.contains('chr1:150-160', full=True)
        assert not rb.contains('chr1:150-250', full=True)

    def test_region_intervals_raw(self, rb):
        assert rb.region_intervals('chr1:150-250') == [(101, 200, 2.0), (201, 300, 3.0)]
        assert rb.intervals('chr1:150-250') == [(101, 200, 2.0), (201, 300, 3.0)]

    def test_region_intervals_score_field(self):
        rs = [GenomicRegion('chr1', 1, 100, value=7.0)]
        assert RegionWrapper(rs).region_intervals('chr1', score_field='value') == [(1, 100, 7.0)]

    def test_region_intervals_bins(self, rb):
        bins = rb.region_intervals('chr1:1-300', bins=3)
        assert bins == ((1, 100, 1.0), (101, 200, 2.0), (201, 300, 3.0))
        bins = rb.region_intervals('chr1:1-300', bin_size=150)
        assert [b[:2] for b in bins] == [(1, 150), (151, 300)]
        assert bins[0][2] == pytest.approx((100 * 1.0 + 50 * 2.0) / 150, rel=0.02)

    def test_region_intervals_invalid(self, rb):
        with pytest.raises(ValueError):
            rb.region_intervals(5)

    def test_region_intervals_none(self, rb, monkeypatch):
        monkeypatch.setattr(rb, '_region_intervals', lambda *a, **k: None)
        assert rb.region_intervals('chr1') == []

    def test_binned_regions(self, rb):
        br = rb.binned_regions('chr1:1-300', bins=3)
        assert [(r.chromosome, r.start, r.end, r.score) for r in br] == [
            ('chr1', 1, 100, 1.0), ('chr1', 101, 200, 2.0), ('chr1', 201, 300, 3.0)]

    def test_binned_regions_all_chromosomes(self, rb):
        br = rb.binned_regions(bin_size=50)
        assert [(r.chromosome, r.start, r.end) for r in br][-1] == ('chr2', 1, 50)
        assert len(br) == 7


class TestFindRegion:
    @pytest.fixture
    def rw(self):
        return RegionWrapper(regions())

    def test_single(self, rw):
        assert rw.find_region('chr1:120-140') == GenomicRegion('chr1', 101, 200)
        assert rw.find_region(GenomicRegion('chr1', 100, 100)) == GenomicRegion('chr1', 1, 100)

    def test_list(self, rw):
        hits = rw.find_region(['chr1:1-10', GenomicRegion('chr2', 5, 6), 'chr3:1-10', 'chr1:400-500'])
        assert hits == [GenomicRegion('chr1', 1, 100), GenomicRegion('chr2', 1, 50), None, None]

    def test_precomputed(self, rw):
        regions_dict = {'chr1': regions()[:3]}
        region_ends = {'chr1': [100, 200, 300]}
        hit = rw.find_region('chr1:250-260', _regions_dict=regions_dict, _region_ends=region_ends,
                             _chromosomes={'chr1'})
        assert hit == GenomicRegion('chr1', 201, 300)


class TestAddRegion:
    def test_variants(self):
        rw = RegionWrapper([])
        rw.add_region(GenomicRegion('chr1', 1, 100))
        rw.add_region('chr1:101-200')
        rw.add_region({'chromosome': 'chr1', 'start': 201, 'end': 300})
        rw.add_region(('chr1', 301, 400))
        rw.add_region([7, 'chr1', 401, 500])
        assert coords(rw.regions) == [('chr1', s, s + 99) for s in (1, 101, 201, 301, 401)]
        assert rw.regions[4].ix == 7
        assert coords(rw.regions('chr1:150-250')) == [('chr1', 101, 200), ('chr1', 201, 300)]

    def test_copy(self):
        r = GenomicRegion('chr1', 1, 100)
        rw = RegionWrapper([])
        rw.add_region(r)
        assert rw.regions[0] is not r

    def test_invalid(self):
        with pytest.raises(ValueError):
            RegionWrapper([]).add_region(5)

    def test_no_flush(self):
        rw = RegionWrapper([])
        rw.add_region('chr1:1-100', flush=False)
        assert list(rw.regions('chr1:1-100')) == []
        rw.add_region('chr1:101-200')
        assert len(list(rw.regions('chr1:1-200'))) == 2


class TestRegionWrapper:
    def test_unknown_chromosome(self):
        assert list(RegionWrapper(regions()).regions('chrX:1-10')) == []

    def test_sort(self):
        rw = RegionWrapper([GenomicRegion('chr1', 101, 200), GenomicRegion('chr1', 1, 100)])
        assert [r.start for r in rw.regions('chr1:1-200')] == [101, 1]
        assert [r.start for r in rw.regions('chr1:1-200', sort=True)] == [1, 101]

    def test_empty(self):
        rw = RegionWrapper([])
        assert len(rw) == 0
        assert rw.chromosomes() == []


class TestExport:
    def test_to_bed_gff_bigwig(self, tmp_path):
        rw = RegionWrapper(regions())
        for ext, method in (('bed', rw.to_bed), ('gff', rw.to_gff), ('bw', rw.to_bigwig)):
            f = str(tmp_path / ('out.' + ext))
            method(f)
            assert coords(load(f).regions) == coords(regions()), ext

    def test_subset(self, tmp_path):
        rw = RegionWrapper(regions())
        for ext, method in (('bed', rw.to_bed), ('gff', rw.to_gff), ('bw', rw.to_bigwig)):
            f = str(tmp_path / ('sub.' + ext))
            method(f, subset='chr2')
            assert coords(load(f).regions) == [('chr2', 1, 50)], ext

    def test_bigwig_scores(self, tmp_path):
        f = str(tmp_path / 'out.bw')
        RegionWrapper(regions()).to_bigwig(f)
        assert [r.score for r in BigWig(f).regions] == [1.0, 2.0, 3.0, 4.0]


class TestBinIntervals:
    def test_none(self):
        assert RegionBased.bin_intervals(None, 3) == []
        assert RegionBased.bin_intervals_equidistant(None, 10) == []

    def test_no_range_no_intervals(self):
        with pytest.raises(ValueError):
            RegionBased.bin_intervals([], 3)
        with pytest.raises(ValueError):
            RegionBased.bin_intervals_equidistant([], 10)

    def test_range_from_intervals(self):
        bins = RegionBased.bin_intervals([(1, 50, 1.0), (51, 100, 3.0)], 2)
        assert bins == ((1, 50, 1.0), (51, 100, 3.0))
        bins = RegionBased.bin_intervals_equidistant([(1, 50, 1.0), (51, 100, 3.0)], 50)
        assert bins == ((1, 50, 1.0), (51, 100, 3.0))

    def test_bins_region_range(self):
        bins = RegionBased.bin_intervals([(1, 100, 1.0)], 2, interval_range=GenomicRegion('chr1', 1, 100))
        assert [b[:2] for b in bins] == [(1, 50), (51, 100)]

    def test_region_range(self):
        bins = RegionBased.bin_intervals_equidistant([(1, 100, 1.0)], '50bp',
                                                     interval_range=GenomicRegion('chr1', 1, 100))
        assert [b[:2] for b in bins] == [(1, 50), (51, 100)]

    def test_unsorted(self):
        with pytest.raises(ValueError):
            RegionBased.bin_intervals([(20, 30, 1.0), (5, 8, 1.0)], 4, interval_range=(1, 40))

    def test_gaps_are_nan(self):
        bins = RegionBased.bin_intervals([(1, 50, 1.0)], 2, interval_range=(1, 100))
        assert bins[0][2] == 1.0
        assert np.isnan(bins[1][2])

    def test_nan_replacement(self):
        bins = RegionBased.bin_intervals([(1, 50, np.nan), (51, 100, 2.0)], 4, interval_range=(1, 200),
                                         nan_replacement=0.0)
        assert [b[2] for b in bins] == [0.0, 2.0, 0.0, 0.0]

    def test_nan_partial_interval(self):
        # NaN in an interval that straddles a bin boundary
        bins = RegionBased.bin_intervals([(1, 75, np.nan)], 2, interval_range=(1, 100))
        assert all(np.isnan(b[2]) for b in bins)
        bins = RegionBased.bin_intervals([(1, 75, np.nan)], 2, interval_range=(1, 100), nan_replacement=5.0)
        assert [b[2] for b in bins] == pytest.approx([5.0, 5.0])

    def test_zero_to_nan(self):
        bins = RegionBased.bin_intervals([(1, 50, 0.0), (51, 100, 2.0)], 2, interval_range=(1, 100),
                                         zero_to_nan=True)
        assert np.isnan(bins[0][2])
        assert bins[1][2] == 2.0
        # partially contained zero-valued interval
        bins = RegionBased.bin_intervals([(1, 75, 0.0)], 2, interval_range=(1, 100), zero_to_nan=True)
        assert all(np.isnan(b[2]) for b in bins)

    def test_smoothing(self):
        bins = RegionBased.bin_intervals([(1, 10, 1.0), (11, 20, 2.0), (21, 30, 3.0)], 3,
                                         interval_range=(1, 30), smoothing_window=1)
        assert [b[2] for b in bins] == [1.5, 2.0, 2.5]
