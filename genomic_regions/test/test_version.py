import os

import genomic_regions
from genomic_regions import _read_version, _version_from_pyproject, _metadata

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PYPROJECT = os.path.join(REPO_ROOT, 'pyproject.toml')


def test_version_matches_pyproject():
    assert os.path.exists(PYPROJECT)
    assert genomic_regions.__version__ == _version_from_pyproject(PYPROJECT)
    assert genomic_regions.__version__ != 'unknown'


def test_helper_names_not_exported():
    namespace = {}
    exec('from genomic_regions import *', namespace)
    assert not {'os', 're', 'metadata'} & set(namespace)


class TestVersionFromPyproject:
    def test_reads_project_table_only(self, tmp_path):
        f = tmp_path / 'pyproject.toml'
        f.write_text('[tool.other]\nversion = "9.9"\n\n'
                     '[project]\nname = "genomic_regions"\nversion = \'1.2.3\'\n\n'
                     '[tool.more]\nversion = "8.8"\n')
        assert _version_from_pyproject(str(f)) == '1.2.3'

    def test_other_project(self, tmp_path):
        f = tmp_path / 'pyproject.toml'
        f.write_text('[project]\nname = "something_else"\nversion = "1.0"\n')
        assert _version_from_pyproject(str(f)) is None

    def test_missing_file(self, tmp_path):
        assert _version_from_pyproject(str(tmp_path / 'pyproject.toml')) is None


class TestReadVersion:
    def test_checkout(self, tmp_path):
        (tmp_path / 'pyproject.toml').write_text('[project]\nname = "genomic_regions"\nversion = "4.5.6"\n')
        assert _read_version(str(tmp_path / 'genomic_regions')) == '4.5.6'

    def test_installed(self, tmp_path, monkeypatch):
        monkeypatch.setattr(_metadata, 'version', lambda name: '7.8.9')
        assert _read_version(str(tmp_path / 'genomic_regions')) == '7.8.9'

    def test_not_installed(self, tmp_path, monkeypatch):
        def not_found(name):
            raise _metadata.PackageNotFoundError(name)
        monkeypatch.setattr(_metadata, 'version', not_found)
        assert _read_version(str(tmp_path / 'genomic_regions')) == 'unknown'
