import os as _os
import re as _re
from importlib import metadata as _metadata

from .regions import *
from .permute import *
from .files import *

_PACKAGE_DIR = _os.path.dirname(_os.path.abspath(__file__))


def _version_from_pyproject(pyproject_file):
    """
    Return [project] version from a genomic_regions pyproject.toml, or None.

    Uses a minimal line-based reader so it works on Python < 3.11 (no tomllib).
    """
    try:
        with open(pyproject_file) as f:
            lines = f.read().splitlines()
    except OSError:
        return None

    in_project = False
    name = version = None
    for line in lines:
        line = line.strip()
        if line.startswith('['):
            in_project = line == '[project]'
            continue
        if not in_project:
            continue
        match = _re.match(r'^(name|version)\s*=\s*["\']([^"\']+)["\']', line)
        if match is not None:
            if match.group(1) == 'name':
                name = match.group(2)
            else:
                version = match.group(2)
    if name != 'genomic_regions':
        return None
    return version


def _read_version(package_dir=_PACKAGE_DIR):
    """
    Package version; pyproject.toml is its only source.

    In a source checkout (PYTHONPATH or editable install) the version is read
    from the pyproject.toml next to the package, so that an older installed
    copy cannot shadow it. Otherwise it comes from the installed package
    metadata, which pip generates from pyproject.toml.
    """
    version = _version_from_pyproject(_os.path.join(_os.path.dirname(package_dir), 'pyproject.toml'))
    if version is not None:
        return version
    try:
        return _metadata.version('genomic_regions')
    except _metadata.PackageNotFoundError:
        return 'unknown'


__version__ = _read_version()
