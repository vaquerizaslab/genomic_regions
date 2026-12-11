import warnings

import numpy as np
import pysam
import pyBigWig
import pytest

from genomic_regions.helpers import (human_format, str_to_int, natural_sort, apply_sliding_func,
                                     intervals_weighted_mean, is_bigwig_or_bigbed, is_sam_or_bam)
from .test_regions import write_lines


class TestHumanFormat:
    @pytest.mark.parametrize('num,precision,expected', [
        (0, 0, '0'),
        (999, 0, '999'),
        (1000, 0, '1k'),
        (1500, 1, '1.5k'),
        (2500000, 1, '2.5M'),
        (3e9, 0, '3G'),
        (4e12, 0, '4T'),
        (5e15, 0, '5P'),
        (-2000, 0, '-2k'),
    ])
    def test_values(self, num, precision, expected):
        assert human_format(num, precision=precision) == expected


class TestStrToInt:
    @pytest.mark.parametrize('value,expected', [
        ('100', 100),
        (100, 100),
        (1.9, 1),
        ('1,000', 1000),
        ('1kb', 1000),
        ('1KB', 1000),
        ('1.5k', 1500),
        ('2mb', 2000000),
        ('2M', 2000000),
        ('3gb', 3000000000),
        ('3g', 3000000000),
        ('7bp', 7),
        ('7b', 7),
        ('-500', -500),
    ])
    def test_valid(self, value, expected):
        assert str_to_int(value) == expected

    def test_custom_separators(self):
        assert str_to_int('1.000', thousand_separator='.') == 1000

    @pytest.mark.parametrize('value', ['x', '', '1.5', '1e6', '5xb', '-5kb'])
    def test_invalid(self, value):
        with pytest.raises(ValueError):
            str_to_int(value)


def test_natural_sort():
    assert natural_sort(['chr10', 'chr2', 'chrX', 'chr1', 'chr1_random']) == \
        ['chr1', 'chr1_random', 'chr2', 'chr10', 'chrX']


class TestApplySlidingFunc:
    def test_mean(self):
        a = np.array([1., 2., 3., 4., 5.])
        assert list(apply_sliding_func(a, 1)) == [1.5, 2., 3., 4., 4.5]

    def test_ignores_nan(self):
        a = np.array([1., np.nan, 3.])
        assert list(apply_sliding_func(a, 1)) == [1., 2., 3.]

    def test_custom_func(self):
        a = np.array([1., 5., 3.])
        assert list(apply_sliding_func(a, 1, func=np.max)) == [5., 5., 5.]

    def test_all_nan_window(self):
        a = np.array([np.nan, np.nan])
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            out = apply_sliding_func(a, 0)
        assert np.all(np.isnan(out))


class TestIntervalsWeightedMean:
    def test_weighted(self):
        # closed intervals: 10 bp at 1.0 and 30 bp at 2.0
        assert intervals_weighted_mean([(1, 10, 1.0), (11, 40, 2.0)]) == pytest.approx(1.75)

    def test_empty(self):
        assert np.isnan(intervals_weighted_mean([]))

    def test_all_nan(self):
        assert np.isnan(intervals_weighted_mean([(1, 10, np.nan)]))

    def test_nan_ignored(self):
        assert intervals_weighted_mean([(1, 10, np.nan), (11, 20, 3.0)]) == 3.0

    def test_non_positive_weight(self):
        # end < start - 1 gives a non-positive weight, which falls back to 1
        assert intervals_weighted_mean([(10, 5, 4.0)]) == 4.0


class TestFileSniffing:
    @pytest.fixture
    def files(self, tmp_path):
        d = {}
        d['bed'] = write_lines(str(tmp_path / 'a.bed'), ['chr1\t0\t100'])
        d['sam'] = write_lines(str(tmp_path / 'a.sam'), [
            '@SQ\tSN:chr1\tLN:1000',
            'r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII'])
        d['bam'] = str(tmp_path / 'a.bam')
        pysam.view('-b', '-o', d['bam'], d['sam'], catch_stdout=False)
        d['bw'] = str(tmp_path / 'a.bw')
        bw = pyBigWig.open(d['bw'], 'w')
        bw.addHeader([('chr1', 1000)])
        bw.addEntries(['chr1'], [0], ends=[100], values=[1.0])
        bw.close()
        d['binary'] = str(tmp_path / 'a.bin')
        with open(d['binary'], 'wb') as f:
            f.write(b'\xff\xfe\x00\x01garbage')
        return d

    def test_is_bigwig_or_bigbed(self, files):
        assert is_bigwig_or_bigbed(files['bw'])
        assert not is_bigwig_or_bigbed(files['bed'])
        assert not is_bigwig_or_bigbed(files['bam'])

    def test_corrupt_bgzf(self, tmp_path):
        f = tmp_path / 'broken.gz'
        f.write_bytes(b'\x1f\x8b\x08\x04' + b'\x00' * 20)
        assert not is_sam_or_bam(str(f))

    def test_is_sam_or_bam(self, files):
        assert is_sam_or_bam(files['sam'])
        assert is_sam_or_bam(files['bam'])
        assert not is_sam_or_bam(files['bed'])
        assert not is_sam_or_bam(files['bw'])
        assert not is_sam_or_bam(files['binary'])
