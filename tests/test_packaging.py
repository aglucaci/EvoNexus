"""The install metadata must describe what the package actually imports.

`openpyxl` was required by every deposit builder and declared in no
dependency file at all. Nobody noticed for months because Anaconda's base
environment ships it, so the only machine that would have caught it was a
genuinely fresh one. That is the worst kind of defect: invisible exactly
where the code is developed, fatal exactly where it is first installed.

These tests close that gap by reading the imports out of the source rather
than trusting anyone's memory. They are deliberately crude — a top-level
`import x` is enough to require a declaration — because the failure mode they
prevent is an omission, not a subtlety.
"""

from __future__ import annotations

import ast
import sys
import tomllib
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "scripts" / "sieve"

#: Import name -> the distribution that provides it, where they differ.
_DISTRIBUTION = {
    "yaml": "pyyaml",
    "docx": "python-docx",
    "dateutil": "python-dateutil",
    "PIL": "pillow",
    "sklearn": "scikit-learn",
}

#: Imported inside a function and guarded, so the package runs without them.
#: Each must still be declared as an optional dependency.
_OPTIONAL_OK = {"pymc", "arviz", "docx", "numpyro", "pytensor"}

#: Needed at run time but never imported by name, so no import scan can see
#: them. `pandas.read_excel` loads openpyxl as an engine. This is exactly the
#: shape of dependency that goes undeclared, so the list is deliberately tiny
#: and each entry says who loads it.
_USED_WITHOUT_IMPORT = {"openpyxl"}


def _top_level_imports(path: Path) -> set[str]:
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                found.add(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            # level > 0 is a relative import, which is our own package
            if node.level == 0 and node.module:
                found.add(node.module.split(".")[0])
    return found


def _third_party_imports() -> set[str]:
    found: set[str] = set()
    for path in sorted(PACKAGE.rglob("*.py")):
        found |= _top_level_imports(path)
    return {
        name for name in found
        if name not in sys.stdlib_module_names
        and name != "sieve"
        and not name.startswith("_")
    }


@pytest.fixture(scope="module")
def pyproject() -> dict:
    return tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))


def _declared(pyproject: dict) -> tuple[set[str], set[str]]:
    def names(specs):
        out = set()
        for spec in specs:
            name = spec.split(";")[0]
            for sep in (">=", "==", "<=", "~=", ">", "<", "[", " "):
                name = name.split(sep)[0]
            out.add(name.strip().lower())
        return out

    required = names(pyproject["project"]["dependencies"])
    optional: set[str] = set()
    for group in pyproject["project"].get("optional-dependencies", {}).values():
        optional |= names(group)
    return required, optional - {"sieve"}


# ---------------------------------------------------------------------------
# The guard that would have caught openpyxl
# ---------------------------------------------------------------------------

def test_every_imported_package_is_declared(pyproject):
    required, optional = _declared(pyproject)
    declared = required | optional

    missing = sorted(
        name for name in _third_party_imports()
        if _DISTRIBUTION.get(name, name).lower() not in declared
    )
    assert not missing, (
        "imported but declared in no dependency group of pyproject.toml: "
        + ", ".join(missing)
    )


def test_openpyxl_is_required_not_optional(pyproject):
    """pandas ships Excel support as an extra, so it never arrives by itself.

    Every deposit builder calls `pd.read_excel`. If this is ever demoted to an
    extra, a fresh install fails on the first `sieve build-*`.
    """
    required, _ = _declared(pyproject)
    assert "openpyxl" in required


def test_nothing_is_declared_that_nothing_imports(pyproject):
    """A dependency nobody imports is install time and a false promise."""
    required, _ = _declared(pyproject)
    imported = {
        _DISTRIBUTION.get(name, name).lower() for name in _third_party_imports()
    }
    unused = sorted(required - imported - _USED_WITHOUT_IMPORT)
    assert not unused, (
        "declared as a hard dependency but imported nowhere: " + ", ".join(unused)
        + " — if something loads it without importing it by name, add it to "
          "_USED_WITHOUT_IMPORT with a note saying who"
    )


def test_optional_imports_are_guarded_not_top_level():
    """An optional dependency imported at module scope is not optional."""
    offenders = []
    for path in sorted(PACKAGE.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in tree.body:  # module scope only
            if isinstance(node, ast.Import):
                names = {a.name.split(".")[0] for a in node.names}
            elif isinstance(node, ast.ImportFrom) and node.level == 0:
                names = {(node.module or "").split(".")[0]}
            else:
                continue
            for name in names & _OPTIONAL_OK:
                offenders.append(f"{path.relative_to(ROOT)}: {name}")
    assert not offenders, (
        "optional dependency imported at module scope: " + "; ".join(offenders)
    )


# ---------------------------------------------------------------------------
# The entry point
# ---------------------------------------------------------------------------

def test_the_console_script_points_at_something_callable(pyproject):
    target = pyproject["project"]["scripts"]["sieve"]
    module_name, _, attribute = target.partition(":")
    module = __import__(module_name, fromlist=[attribute])
    assert callable(getattr(module, attribute))


def test_the_declared_version_matches_the_package(pyproject):
    import sieve

    assert pyproject["project"]["version"] == sieve.__version__


def test_setuptools_is_pointed_at_the_right_directory(pyproject):
    """The package lives under scripts/, not at the repository root."""
    assert pyproject["tool"]["setuptools"]["package-dir"] == {"": "scripts"}
    assert (ROOT / "scripts" / "sieve" / "__init__.py").exists()


# ---------------------------------------------------------------------------
# The conda environment
# ---------------------------------------------------------------------------

def _conda_package_names() -> set[str]:
    spec = yaml.safe_load((ROOT / "environment.yml").read_text(encoding="utf-8"))
    names = set()
    for item in spec["dependencies"]:
        if not isinstance(item, str):
            continue  # a nested pip: block
        name = item
        for sep in (">=", "==", "<=", "=", ">", "<"):
            name = name.split(sep)[0]
        names.add(name.strip().lower())
    return names


def test_the_conda_environment_covers_every_hard_dependency(pyproject):
    required, _ = _declared(pyproject)
    missing = sorted(required - _conda_package_names())
    assert not missing, (
        "in pyproject dependencies but not in environment.yml: "
        + ", ".join(missing)
    )


def test_the_conda_environment_provides_the_archive_reader():
    """`sieve fetch` shells out to bsdtar to open publisher archives."""
    assert "libarchive" in _conda_package_names()


def test_the_ci_requirements_cover_what_the_tests_import():
    """CI installs requirements-ci.txt, not the package; xlsx tests need openpyxl."""
    text = (ROOT / "requirements-ci.txt").read_text(encoding="utf-8")
    declared = {
        line.split(">=")[0].split("==")[0].strip().lower()
        for line in text.splitlines()
        if line.strip() and not line.startswith("#")
    }
    assert "openpyxl" in declared
