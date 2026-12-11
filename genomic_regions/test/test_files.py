import io
import os
import shutil

import numpy as np
import pysam
import pytest

from genomic_regions import GenomicRegion, BigWig
from genomic_regions import files
from genomic_regions.files import (create_temporary_copy, create_temporary_output, which,
                                   read_chromosome_sizes, write_bed, write_gff, write_bigwig,
                                   sort_natural_sam)
from .test_regions import write_lines


def regions():
    return [GenomicRegion('chr1', 1, 100, score=1.0, name='a', strand='+'),
            GenomicRegion('chr1', 101, 200, score=2.0, name='b', strand='-')]


class TestTemporaryFiles:
    def test_create_temporary_copy(self, tmp_path):
        src = write_lines(str(tmp_path / 'src.bed'), ['chr1\t0\t100'])
        tmp = create_temporary_copy(src)
        try:
            assert tmp != src
            assert tmp.endswith('.bed')
            with open(tmp) as f:
                assert f.read() == 'chr1\t0\t100\n'
        finally:
            os.remove(tmp)

    def test_create_temporary_copy_no_extension(self, tmp_path):
        src = write_lines(str(tmp_path / 'src.bed'), ['x'])
        tmp = create_temporary_copy(src, preserve_extension=False)
        try:
            assert not tmp.endswith('.bed')
        finally:
            os.remove(tmp)

    def test_create_temporary_output(self):
        tmp = create_temporary_output('/some/where/out.bw')
        try:
            assert tmp.endswith('.bw')
            assert os.path.exists(tmp)
            assert os.path.getsize(tmp) == 0
        finally:
            os.remove(tmp)
        tmp = create_temporary_output('/some/where/out.bw', preserve_extension=False)
        try:
            assert not tmp.endswith('.bw')
        finally:
            os.remove(tmp)


class TestWhich:
    def test_on_path(self):
        assert which('sh') == shutil.which('sh')

    def test_absolute_path(self):
        sh = shutil.which('sh')
        assert which(sh) == sh

    def test_missing(self):
        assert which('this-program-does-not-exist-xyz') is None
        assert which('/no/such/dir/prog') is None


def test_read_chromosome_sizes(tmp_path):
    f = write_lines(str(tmp_path / 'g.chrom.sizes'), ['chr1\t1000', '', 'chr2\t2000'])
    assert read_chromosome_sizes(f) == {'chr1': 1000, 'chr2': 2000}


class TestWriteBed:
    def test_file(self, tmp_path):
        f = write_bed(str(tmp_path / 'o.bed'), regions())
        with open(f) as fh:
            assert fh.read() == 'chr1\t0\t100\ta\t1.0\t+\nchr1\t100\t200\tb\t2.0\t-\n'

    def test_append_mode(self, tmp_path):
        f = str(tmp_path / 'o.bed')
        write_bed(f, regions()[:1])
        write_bed(f, regions()[1:], mode='a')
        with open(f) as fh:
            assert len(fh.readlines()) == 2

    def test_file_like(self):
        buf = io.StringIO()
        assert write_bed(buf, regions()) is buf
        assert not buf.closed
        assert buf.getvalue().count('\n') == 2

    def test_stdout(self, capsys):
        assert write_bed('-', regions()) == '-'
        assert capsys.readouterr().out.startswith('chr1\t0\t100\ta')

    def test_kwargs(self):
        buf = io.StringIO()
        write_bed(buf, [GenomicRegion('chr1', 1, 10, value=3, label='x')],
                  score_field='value', name_field='label')
        assert buf.getvalue() == 'chr1\t0\t10\tx\t3\t.\n'


class TestWriteGff:
    def test_file(self, tmp_path):
        f = write_gff(str(tmp_path / 'o.gff'), regions())
        with open(f) as fh:
            lines = [line.split('\t') for line in fh]
        assert [l[3:5] for l in lines] == [['1', '100'], ['101', '200']]
        assert lines[0][8].strip() == 'name "a";'

    def test_file_like(self):
        buf = io.StringIO()
        assert write_gff(buf, regions()) is buf
        assert buf.getvalue().count('\n') == 2

    def test_stdout(self, capsys):
        write_gff('-', regions())
        assert capsys.readouterr().out.startswith('chr1\t.\t.\t1\t100')


class TestWriteBigWig:
    def test_roundtrip(self, tmp_path):
        f = write_bigwig(str(tmp_path / 'o.bw'), regions())
        bw = BigWig(f)
        assert bw.chromosome_lengths == {'chr1': 200}
        assert [(r.start, r.end, r.score) for r in bw.regions] == [(1, 100, 1.0), (101, 200, 2.0)]

    def test_chromosome_sizes(self, tmp_path):
        f = write_bigwig(str(tmp_path / 'o.bw'), regions(), chromosome_sizes={'chr1': 5000})
        assert BigWig(f).chromosome_lengths == {'chr1': 5000}

    def test_score_field_and_missing_score(self, tmp_path):
        rs = [GenomicRegion('chr1', 1, 100, value=3.0), GenomicRegion('chr1', 101, 200)]
        f = write_bigwig(str(tmp_path / 'o.bw'), rs, score_field='value')
        scores = [r.score for r in BigWig(f).regions]
        assert scores[0] == 3.0
        assert np.isnan(scores[1])

    def test_empty(self, tmp_path):
        f = str(tmp_path / 'o.bw')
        with pytest.raises(ValueError):
            write_bigwig(f, [])
        assert not os.path.exists(f)

    def test_bytes_chromosome(self, tmp_path):
        r = GenomicRegion('chr1', 1, 100, score=1.0)
        r.chromosome = b'chr1'
        f = write_bigwig(str(tmp_path / 'o.bw'), [r])
        assert BigWig(f).chromosomes() == ['chr1']


class TestSortNaturalSam:
    @pytest.fixture
    def bam(self, tmp_path):
        sam = write_lines(str(tmp_path / 'u.sam'), [
            '@SQ\tSN:chr1\tLN:1000',
            'r2\t0\tchr1\t50\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII',
            'r1\t0\tchr1\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII'])
        bam = str(tmp_path / 'u.bam')
        pysam.view('-b', '-o', bam, sam, catch_stdout=False)
        return bam

    @staticmethod
    def names(bam):
        with pysam.AlignmentFile(bam) as f:
            return [r.query_name for r in f]

    def test_output_file(self, bam, tmp_path):
        out = str(tmp_path / 'sorted.bam')
        assert sort_natural_sam(bam, out, _sambamba_path='no-such-sambamba') == out
        assert self.names(out) == ['r1', 'r2']
        assert self.names(bam) == ['r2', 'r1']

    def test_replace_input(self, bam):
        assert sort_natural_sam(bam, sambamba=False) == bam
        assert self.names(bam) == ['r1', 'r2']

    def test_failing_sambamba_falls_back(self, bam, tmp_path, monkeypatch):
        # a "sambamba" on PATH that exits non-zero
        fake = tmp_path / 'fake-sambamba'
        fake.write_text('#!/bin/sh\nexit 1\n')
        fake.chmod(0o755)
        out = str(tmp_path / 'sorted.bam')
        sort_natural_sam(bam, out, _sambamba_path=str(fake))
        assert self.names(out) == ['r1', 'r2']
