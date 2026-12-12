![GitHub](https://img.shields.io/github/license/caer200/ocelot_api)
<p align="center"> <img src="https://raw.githubusercontent.com/caer200/ocelot_api/master/docs/_images/api_small.png"></p>


API for conjugate organic molecules.

## Installation

Install with Python 3.9 or later:

```bash
python -m pip install ocelot-api
```

The import name is `ocelot`. To install the additional dependencies used by
the database curator modules, use `python -m pip install "ocelot-api[curator]"`.
Some computational tasks also require separately installed external programs,
such as Gaussian, MOPAC, DFT-D3, or ZINDO.

The updated dependency metadata and curator extra are part of version 0.2.1,
which has not yet been published to PyPI. Until then, install from a checkout
containing those changes with `python -m pip install .` (or
`python -m pip install ".[curator]"` for the curator extra).

Current doc is available [here](https://caer200.github.io/ocelot_api/).

## Development and testing

Install the package and test dependencies from a checkout, then run pytest:

```bash
python -m pip install -e ".[curator,test]"
python -m pytest --cov=ocelot --cov-report=term-missing --cov-fail-under=60
```

The automated suite uses `tests/test_*.py`; older research scripts and their
data under `tests/` are retained as examples and are not collected by default.
Tests do not require a MongoDB server or external quantum chemistry programs.
CI enforces at least 60% line coverage and tests Python 3.9, 3.12 and 3.13
with the newest compatible dependencies.
If using Conda, `conda env create -f venv/environment.yml` creates a minimal
environment; activate it and install the package using pip as above. The
historical platform-specific pinned Conda environment is no longer used.

Curator `DataAccess` now accepts an SPDX license identifier or expression
(for example, `"MIT"` or `"MIT OR Apache-2.0"`) instead of an object from
the discontinued `license` package. Serialized `license` fields must contain
an SPDX expression or `null`; convert any older human-readable license names
to SPDX identifiers before loading them.

## Publishing

Releases are published by `.github/workflows/publish.yml` using PyPI Trusted
Publishing. For the existing PyPI project, add a GitHub publisher in the
[project's publishing settings](https://pypi.org/manage/project/ocelot-api/settings/publishing/)
with owner `caer200`, repository `ocelot_api`, workflow `publish.yml`, and
environment `pypi`. Configure any desired deployment protections on the
matching GitHub environment.

For each release, update the version in `pyproject.toml`, commit and push the
changes, then publish a GitHub release with a matching tag (for example,
`v0.2.1`). The workflow builds and checks both distributions before uploading
them. PyPI does not allow an existing version to be replaced.


If you use OCELOT API, please cite the following:

- Ai, Q.; Bhat, V.; Ryno, S. M.; Jarolimek, K.; Sornberger, P.; Smith, A.; Haley, M. M.; Anthony, J. E.; Risko, C., OCELOT: An infrastructure for data-driven research to discover and design crystalline organic semiconductors. The Journal of Chemical Physics 2021, 154 (17), 174705 [link](https://doi.org/10.1063/5.0048714)
