# Releasing

Releases are built, tested and published by [`.github/workflows/release.yml`](../.github/workflows/release.yml)
with PyPI trusted publishing: GitHub proves to PyPI which workflow is running, so no API token is
stored anywhere.

## One-time setup

1. **PyPI.** Sign in at <https://pypi.org>, open *Your account → Publishing → Add a new pending
   publisher → GitHub*, and enter:

   | Field | Value |
   |---|---|
   | PyPI project name | `viacomplex` |
   | Owner | `jvfe` |
   | Repository name | `viacomplex-py` |
   | Workflow name | `release.yml` |
   | Environment name | `pypi` |

   A *pending* publisher reserves nothing: the project is created by the first upload.
2. **TestPyPI (optional, for a dry run).** The same at <https://test.pypi.org> (a separate account),
   with environment name `testpypi`.
3. **GitHub environments.** In the repository, *Settings → Environments → New environment*: create
   `pypi` (and `testpypi`). On `pypi`, consider *Required reviewers* (yourself), so every publish waits
   for a click, and *Deployment branches and tags → Selected → tag rule* `v*`.

## Each release

1. Set the version in `src/viacomplex/__init__.py` (`__version__ = "X.Y.Z"`; `pyproject.toml` reads it)
   and date its section in `CHANGELOG.md`. Commit and push to `main`.
2. Optional dry run: *Actions → Release → Run workflow* on `main`. It builds, tests the wheel on the
   oldest and newest supported Python, and uploads to TestPyPI. Check with
   `pip install -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ viacomplex`.
3. Tag and push:

   ```sh
   git tag -a vX.Y.Z -m "viacomplex X.Y.Z"
   git push origin vX.Y.Z
   ```

   The workflow fails before publishing if the tag does not match `__version__`, if `twine check`
   fails, or if any test fails on the built wheel. A version can be uploaded to PyPI only once, so a
   broken release is fixed with a new version, not by re-tagging.
4. Optional: create a GitHub release from the tag with the changelog section.
