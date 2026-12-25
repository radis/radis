# -*- coding: utf-8 -*-
"""
Created on Sat Mar  8 13:11:41 2025

@author: erwan

Keeps pyproject.toml, environment.yml and CITATION.cff in sync.

Paths are resolved from this file's location (not the current working
directory), so the tests work from any CWD. A file that cannot be read is a
test failure, not a silent empty result.
"""

import os
import re

import toml
import yaml

# Repository root, independent of the current working directory.
_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir, os.pardir))


def strip_version(dep):
    """Strip version information from a dependency string.

    We remove:
    - version constraints (e.g. '>=1.0.0')
    - environment markers (e.g. '; sys_platform == "win32"')
    - extras (e.g. '[test]')
    - URL schemes (e.g. 'git+https://
    - python version markers (e.g. 'python_version >= "3.6"')
    """
    dep = re.sub(r"[\s;].*", "", dep)  # Remove everything after a space or semicolon
    dep = re.sub(
        r"[<>=!~].*", "", dep
    )  # Remove version constraints (>=, <, ~=, ==, !=, ~)
    dep = re.sub(r"\[.*\]", "", dep)  # Remove extras
    dep = re.sub(r"^(git\+|https?://)", "", dep)  # Remove URL schemes
    dep = re.sub(r"python_version.*", "", dep)  # Remove python version markers
    return dep


# Written by AI [Qwen 3.8 27B]
# Dependencies intentionally present only in environment.yml.
# New env-only dependencies must be added here (with a reason) or moved to
# pyproject.toml, otherwise the consistency test fails.
EXPECTED_ENV_ONLY = {
    "specutils",  # optional for users: declared in the `docs` extra of pyproject.toml
}


def get_pip_deps_from_pyproject():
    """Extract dependencies from pyproject.toml."""
    data = toml.load(os.path.join(_ROOT, "pyproject.toml"))
    deps = data.get("project", {}).get("dependencies", [])
    return set(strip_version(dep) for dep in deps)


def get_deps_from_conda_env():
    """Extract dependencies from environment.yml."""
    with open(os.path.join(_ROOT, "environment.yml"), "r") as f:
        data = yaml.safe_load(f)

    conda_deps = set()
    pip_deps = set()

    for dep in data.get("dependencies", []):
        if isinstance(dep, str):
            dep_str = strip_version(dep)
            # Ignore "pip" (as a package), "python"
            if dep_str in ["python"]:
                continue
            if dep_str.startswith("pip"):
                continue
            # Exception for Pytables; it's called Tables in pip.
            # ... https://www.pytables.org/usersguide/installation.html
            if dep_str.startswith("pytables"):
                dep_str = dep_str[2:]
            conda_deps.add(dep_str)  # Strip version info
        elif isinstance(dep, dict) and "pip" in dep:
            pip_deps.update(strip_version(pip_dep) for pip_dep in dep["pip"])

    return conda_deps | pip_deps  # Merge conda and pip dependencies


def check_consistency():
    """Compare dependencies between pyproject.toml and environment.yml."""
    pip_deps_pyproject = get_pip_deps_from_pyproject()
    conda_deps_env = get_deps_from_conda_env()

    missing_in_env = pip_deps_pyproject - conda_deps_env
    # Dependencies known to live only in environment.yml (see EXPECTED_ENV_ONLY)
    # are not reported as missing from pyproject.toml.
    missing_in_pyproject = (conda_deps_env - pip_deps_pyproject) - EXPECTED_ENV_ONLY

    print("\n=== Dependency Consistency Check ===")
    if missing_in_env:
        print("⚠️  Missing in environment.yml:", missing_in_env)
    if missing_in_pyproject:
        print("⚠️  Missing in pyproject.toml:", missing_in_pyproject)
    if not missing_in_env and not missing_in_pyproject:
        print("✅ Dependencies are consistent!")
    return missing_in_env, missing_in_pyproject


def test_consistency():
    """Ensures that dependencies are consistent between pyproject.toml and environment.yml."""

    missing_in_env, missing_in_pyproject = check_consistency()
    assert (
        not missing_in_env
    ), f"Missing dependencies in environment.yml: {missing_in_env}"
    assert (
        not missing_in_pyproject
    ), f"Missing dependencies in pyproject.toml: {missing_in_pyproject}"


# Written by AI [Qwen 3.8 27B]
def get_citation_version():
    """Return the ``version`` field of CITATION.cff at the repository root.

    CITATION.cff is a static YAML file: the tools that read it (GitHub, Zenodo, ...)
    cannot resolve dynamic values, so the version is written explicitly in the file.
    """
    with open(os.path.join(_ROOT, "CITATION.cff"), encoding="utf-8") as f:
        cff = yaml.safe_load(f)
    return str(cff.get("version", "")).strip()


# Written by AI [Qwen 3.8 27B]
def get_radis_version():
    """Return the version from radis/__version__.txt."""
    with open(os.path.join(_ROOT, "radis", "__version__.txt"), encoding="utf-8") as f:
        return f.read().strip()


# Written by AI [Qwen 3.8 27B]
def test_citation_version_synced():
    """CITATION.cff must carry the current RADIS version.

    Bump the ``version`` field of CITATION.cff together with
    ``radis/__version__.txt`` at release time.
    """
    cff_version = get_citation_version()
    radis_version = get_radis_version()
    assert cff_version, "CITATION.cff has no 'version' field"
    assert cff_version == radis_version, (
        f"CITATION.cff version ({cff_version!r}) does not match "
        f"radis/__version__.txt ({radis_version!r}). "
        "Update the 'version' field of CITATION.cff."
    )


if __name__ == "__main__":
    test_consistency()
    test_citation_version_synced()
