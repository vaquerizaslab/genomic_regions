import random

import pytest

from genomic_regions import GenomicRegion
from genomic_regions.permute import (randomize_regions, iter_randomized_regions, chromosome_regions,
                                     _random_regions_spacing)
from .test_regions import write_lines


@pytest.fixture(autouse=True)
def seed():
    random.seed(42)


def regions():
    return [GenomicRegion('chr1', 1, 100, score=1.0, name='a'),
            GenomicRegion('chr1', 201, 250, score=2.0, name='b'),
            GenomicRegion('chr1', 501, 700, score=3.0, name='c'),
            GenomicRegion('chr2', 11, 20, score=4.0, name='d')]


def lengths(rs):
    return sorted((r.chromosome, len(r)) for r in rs)


class TestUnconstrained:
    def test_requires_chromosome_sizes(self):
        with pytest.raises(ValueError):
            randomize_regions(regions(), method='unconstrained')
        with pytest.raises(ValueError):
            next(iter_randomized_regions(regions(), method='unconstrained'))

    def test_dict_sizes(self):
        sizes = {'chr1': 1000, 'chr2': 30}
        rr = randomize_regions(regions(), chromosome_sizes=sizes)
        assert lengths(rr) == lengths(regions())
        for r in rr:
            assert 1 <= r.start <= r.end <= sizes[r.chromosome]
            assert not hasattr(r, 'score')

    def test_region_filling_chromosome(self):
        rr = randomize_regions([GenomicRegion('chr1', 1, 100)], chromosome_sizes={'chr1': 100})
        assert (rr[0].start, rr[0].end) == (1, 100)

    def test_unknown_chromosome_dropped(self):
        rr = randomize_regions(regions(), chromosome_sizes={'chr1': 1000})
        assert {r.chromosome for r in rr} == {'chr1'}
        assert len(rr) == 3

    def test_sizes_file(self, tmp_path):
        f = write_lines(str(tmp_path / 'g.sizes'), ['chr1\t1000', 'chr2\t30'])
        rr = randomize_regions(regions(), chromosome_sizes=f)
        assert lengths(rr) == lengths(regions())

    def test_genome_identifier(self):
        rr = randomize_regions(regions(), chromosome_sizes='hg19')
        assert lengths(rr) == lengths(regions())
        assert any(r.start > 1000 for r in rr)

    def test_preserve_attributes(self):
        rr = randomize_regions(regions(), chromosome_sizes={'chr1': 1000, 'chr2': 30},
                               preserve_attributes=True)
        assert sorted(r.name for r in rr) == ['a', 'b', 'c', 'd']

    def test_iter(self):
        sizes = {'chr1': 1000, 'chr2': 30}
        results = list(iter_randomized_regions(regions(), iterations=3, chromosome_sizes=sizes))
        assert len(results) == 3
        for rr in results:
            assert lengths(rr) == lengths(regions())


class TestSpacing:
    @staticmethod
    def gaps(rs, chromosome):
        rs = sorted((r for r in rs if r.chromosome == chromosome), key=lambda r: r.start)
        return sorted(b.start - a.end - 1 for a, b in zip(rs, rs[1:]))

    def test_preserves_lengths_and_gaps(self):
        rr = randomize_regions(regions(), method='spacing')
        assert lengths(rr) == lengths(regions())
        assert self.gaps(rr, 'chr1') == self.gaps(regions(), 'chr1') == [100, 250]
        assert min(r.start for r in rr if r.chromosome == 'chr1') == 1

    def test_sort(self):
        shuffled = regions()[::-1]
        rr = randomize_regions(shuffled, method='spacing', sort=True)
        assert self.gaps(rr, 'chr1') == [100, 250]

    def test_precomputed_chromosome_regions(self):
        cr = chromosome_regions(regions())
        rr = randomize_regions(None, method='spacing', _chromosome_regions=cr)
        assert lengths(rr) == lengths(regions())

    def test_preserve_attributes_bool(self):
        rr = randomize_regions(regions(), method='spacing', preserve_attributes=True)
        assert sorted(r.name for r in rr) == ['a', 'b', 'c', 'd']
        rr = randomize_regions(regions(), method='spacing', preserve_attributes=False)
        assert not any(hasattr(r, 'name') for r in rr)

    def test_preserve_attributes_list(self):
        rr = randomize_regions(regions(), method='spacing', preserve_attributes=['score'])
        assert sorted(r.score for r in rr) == [1.0, 2.0, 3.0, 4.0]
        assert not any(hasattr(r, 'name') for r in rr)

    def test_preserve_attributes_none(self):
        rr = randomize_regions(regions(), method='spacing', preserve_attributes=None)
        assert not any(hasattr(r, 'name') for r in rr)

    def test_dict_input_sorted_in_place(self):
        cr = {'chr1': [GenomicRegion('chr1', 501, 600), GenomicRegion('chr1', 1, 100)]}
        rr = _random_regions_spacing(cr, sort=True)
        assert [r.start for r in cr['chr1']] == [1, 501]
        assert lengths(rr) == [('chr1', 100), ('chr1', 100)]

    def test_list_input(self):
        rr = _random_regions_spacing(regions(), sort=True)
        assert lengths(rr) == lengths(regions())

    def test_iter(self):
        results = list(iter_randomized_regions(regions(), iterations=2, method='spacing', sort=True))
        assert len(results) == 2
        for rr in results:
            assert self.gaps(rr, 'chr1') == [100, 250]


class TestAttribute:
    def test_shuffles_attribute(self):
        rr = randomize_regions(regions(), method='attribute')
        assert [(r.chromosome, r.start, r.end) for r in rr] == \
            [(r.chromosome, r.start, r.end) for r in regions()]
        assert sorted(r.score for r in rr) == [1.0, 2.0, 3.0, 4.0]
        assert not any(hasattr(r, 'name') for r in rr)

    def test_custom_attribute_preserve(self):
        rr = randomize_regions(regions(), method='attribute', attribute='name', preserve_attributes=True)
        assert sorted(r.name for r in rr) == ['a', 'b', 'c', 'd']
        assert [r.score for r in rr] == [1.0, 2.0, 3.0, 4.0]

    def test_iter(self):
        results = list(iter_randomized_regions(regions(), iterations=2, method='attribute'))
        assert len(results) == 2
        assert all(sorted(r.score for r in rr) == [1.0, 2.0, 3.0, 4.0] for rr in results)

    def test_private_attributes_argument(self):
        from genomic_regions.permute import _random_regions_attribute
        rr = _random_regions_attribute(regions())
        assert sorted(r.score for r in rr) == [1.0, 2.0, 3.0, 4.0]


def test_iter_unknown_method():
    with pytest.raises(ValueError):
        next(iter_randomized_regions(regions(), method='nope'))


class TestChromosomeRegions:
    def test_list(self):
        cr = chromosome_regions(regions()[::-1])
        assert sorted(cr.keys()) == ['chr1', 'chr2']
        assert [r.start for r in cr['chr1']] == [1, 201, 501]

    def test_unsorted(self):
        cr = chromosome_regions(regions()[::-1], sort=False)
        assert [r.start for r in cr['chr1']] == [501, 201, 1]

    def test_copies(self):
        original = regions()
        cr = chromosome_regions(original)
        assert cr['chr1'][0] is not original[0]

    def test_dict(self):
        d = {'chr1': [GenomicRegion('chr1', 5, 6), GenomicRegion('chr1', 1, 2)]}
        assert chromosome_regions(d) is d
        assert [r.start for r in d['chr1']] == [1, 5]
