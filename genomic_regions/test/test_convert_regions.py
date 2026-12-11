"""
Tests for the convert-regions command (genomic_regions.cli).
"""
import os
import subprocess
import sys

import pytest

from genomic_regions import load, BigWig
from genomic_regions.cli import main, get_parser
from .test_regions import write_lines


@pytest.fixture
def run():
    def _run(*args):
        return main([str(a) for a in args])
    return _run


@pytest.fixture
def bed(tmp_path):
    return write_lines(str(tmp_path / 'in.bed'), ['chr1\t0\t100\ta\t1.0\t+',
                                                  'chr1\t100\t200\tb\t2.0\t-',
                                                  'chr2\t0\t100\tc\t3.0\t+'])


def coords(file_name):
    return [(r.chromosome, r.start, r.end) for r in load(file_name).regions]


EXPECTED = [('chr1', 1, 100), ('chr1', 101, 200), ('chr2', 1, 100)]


class TestConvertRegions:
    def test_default_bigwig_output_name(self, run, bed, tmp_path):
        run(bed)
        out = str(tmp_path / 'in.bw')
        assert isinstance(load(out), BigWig)
        assert coords(out) == EXPECTED

    @pytest.mark.parametrize('fmt,ext', [('bigwig', 'bw'), ('gff', 'gff'), ('gtf', 'gff')])
    def test_default_output_names(self, run, bed, tmp_path, fmt, ext):
        run('-o', fmt, bed)
        assert coords(str(tmp_path / ('in.' + ext))) == EXPECTED

    def test_bed_default_name(self, run, tmp_path):
        gff = write_lines(str(tmp_path / 'g.gff'), ['chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=a'])
        run('-o', 'bed', gff)
        assert coords(str(tmp_path / 'g.bed')) == [('chr1', 1, 100)]

    def test_explicit_output_and_subset(self, run, bed, tmp_path):
        out = str(tmp_path / 'sub.bed')
        run('-o', 'bed', '-s', 'chr1:101-200', bed, out)
        assert coords(out) == [('chr1', 101, 200)]

    def test_unknown_format_without_output(self, run, bed):
        with pytest.raises(SystemExit):
            run('-o', 'xyz', bed)

    def test_unknown_format_with_output(self, run, bed, tmp_path):
        with pytest.raises(SystemExit):
            run('-o', 'xyz', bed, str(tmp_path / 'out.xyz'))

    def test_existing_output(self, run, bed, tmp_path):
        out = tmp_path / 'out.bed'
        out.write_text('old\n')
        with pytest.raises(SystemExit):
            run('-o', 'bed', bed, out)
        assert out.read_text() == 'old\n'
        run('-f', '-o', 'bed', bed, out)
        assert coords(str(out)) == EXPECTED

    def test_chromosome_sizes_file(self, run, bed, tmp_path):
        sizes = write_lines(str(tmp_path / 'g.sizes'), ['chr1\t5000', 'chr2\t6000'])
        out = str(tmp_path / 'out.bw')
        run('-c', sizes, bed, out)
        assert BigWig(out).chromosome_lengths == {'chr1': 5000, 'chr2': 6000}

    def test_chromosome_sizes_genome(self, run, bed, tmp_path):
        out = str(tmp_path / 'out.bw')
        run('-c', 'hg19', bed, out)
        lengths = BigWig(out).chromosome_lengths
        assert lengths['chr1'] == 249250621

    def test_argv_from_sys(self, bed, tmp_path, monkeypatch):
        out = str(tmp_path / 'out.bed')
        monkeypatch.setattr(sys, 'argv', ['convert-regions', '-o', 'bed', bed, out])
        main()
        assert coords(out) == EXPECTED

    def test_parser(self):
        parser = get_parser()
        assert parser.prog == 'convert-regions'
        args = parser.parse_args(['in.bed'])
        assert (args.input, args.output, args.output_format) == ('in.bed', None, 'bw')

    def test_python_m(self):
        result = subprocess.run([sys.executable, '-m', 'genomic_regions.cli', '--help'],
                                capture_output=True, text=True)
        assert result.returncode == 0
        assert result.stdout.startswith('usage: convert-regions')

    def test_work_in_tmp(self, run, bed, tmp_path):
        out = str(tmp_path / 'out.bed')
        run('-tmp', '-o', 'bed', bed, out)
        assert coords(out) == EXPECTED
        assert os.path.exists(bed)
