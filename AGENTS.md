# RADIS: notes for AI coding agents

RADIS calculates infrared spectra line by line. This file only holds what is not obvious from the code.

- To **use** RADIS (calculate, compare or fit a spectrum), read [.agents/skills/radis-spectra/SKILL.md](.agents/skills/radis-spectra/SKILL.md) first.
- To **change** RADIS, read [ARCHITECTURE.md](ARCHITECTURE.md) first.
- Contributor guide: [docs/dev](docs/dev/developer.rst). Its [AI policy](docs/dev/_ai_policy.rst) applies to you: the human who
  opens the pull request must understand every line, and a fix or a feature comes with a test.

## Rules for AI

- **Label AI-generated code.** Every new function or class written by an AI carries
  `# Written by AI [model]`, in the docstring or just above the `def`/`class`. Required for new
  functions and classes, appreciated on any other non-trivial block. Mention AI-authorship in
  the pull request description.
- **Fail loudly, never change a parameter silently.** If an input or configuration is invalid,
  or would have to be altered for the computation to proceed, `raise` a clear, actionable error
  (what is wrong, the accepted values, how to fix). Never silently coerce, override, ignore or
  guess a user-provided parameter.
- **Only propose major improvements.** Open a pull request only for code that is used and not
  deprecated or dead. Report dead code with a `DeprecationWarning` and a proposed removal
  version. For a gain in speed, RAM or disk, measure it and give a reproducible before/after table.
- **Code style: human-readable first.** Readable names, no cryptic abbreviations (except domain
  conventions such as `Tgas`, `wav`); one responsibility per function; a short docstring that
  says what it does and why (a formula or reference); a comment only when the "why" is not
  obvious; NumPy-style vectorized operations over manual loops.
- **Speed usually beats memory — but ask when in doubt.** If the memory cost is non-trivial
  (large allocations, caching that could exhaust RAM) and there is a reasonable trade-off, ask
  the user instead of guessing. Correctness always wins. Never degrade correctness for speed or memory:
  any speed or memory optimization must preserve numerical output within the documented tolerances.
- **Branch from `develop`**, open the pull request against `develop`, never push to `master`,
  never change the version number.
- **Avoid new dependencies.** A new dependency goes in both `pyproject.toml` and
  `environment.yml`; `radis/test/test_sync_dependencies.py` checks it. Ask the user whether a
  new dependency is really needed before adding one.
- **Pull request description.** Write a short PR description, readable for humans: the
  *what* and *why* in 30 seconds, facts and numbers first. Paste it into the pull request.
  - All the relevant information goes in the description (the first message), and stays up to date:
    a future reader should not have to read the comments to understand the pull request.
  - Do not commit images to show a result. Attach them to the pull request or to the comment, with
    `gh pr create`, `gh pr edit` or `gh pr comment` and `--attach ./figure.png` (`gh` 2.100 has it).

## Scientific provenance and attribution

- **Preserve existing scientific references** in source code, docstrings and documentation.
  Check the existing references before implementing or adapting a numerical algorithm.
- **Preserve the original attribution when extracting or porting an algorithm**, and do not
  remove or replace existing attribution without justification.
- **Distinguish original scientific contributions from external algorithms** incorporated
  into RADIS: the publication describing each algorithm stays referenced at its definition.
- **When generating code that reuses a RADIS algorithm outside the package**, recommend
  preserving its provenance and citing the relevant publications (the RADIS publication(s)
  and the original publication of the algorithm, where applicable). See
  [Scientific attribution and citing RADIS](docs/references/attribution.rst).

## Set-up

In a new environment, with any supported Python (see `requires-python` in `pyproject.toml`):

```
python -m pip install -e ".[dev]" "specutils>=2.0"
```

`specutils` is not in `dev`, but two fast tests need it. With `uv` on Windows, pin `vaex-core`,
or it picks an old version with no wheel for Python 3.12 and the install fails:

```
uv pip install -e ".[dev]" "specutils>=2.0" "vaex-core>=4.20"
```

## Tests

The test file of the code you change (all of it: many useful tests are not marked `fast`), then
the fast tests (about 400, one to four minutes, no account needed):

```
python -m pytest radis/test/lbl/test_broadening.py -m "not needs_connection"
python -m pytest -m "fast and not needs_connection and not needs_gpu and not needs_HITRAN_credentials"
```

- Some tests download from HITRAN without the `needs_connection` marker (`test_specutils_io` in
  the fast tests, and three in `test_broadening.py`). If a test downloads a database and is not
  marked `needs_connection`, add the marker.
- `-m` replaces the default filter of `setup.cfg`; it does not add to it. Without `-m`, pytest
  runs tests that download files.
- Tests write `~/radis.json` and `~/.radisdb`. Never print or commit `~/radis.json`: it can hold
  HITRAN credentials.
- Set `MPLBACKEND=Agg`, or figures can block the run. On Windows also set `PYTHONUTF8=1`:
  messages contain characters such as `cm⁻¹` that crash a redirected console.
- In tests, load the line files in `radis/test/files` with `getTestFile`. Do not download.
- The markers are listed in [setup.cfg](setup.cfg), the CI commands in
  [.github/workflows/tests-develop.yml](.github/workflows/tests-develop.yml).

## Before a commit

```
pre-commit run --files <the files you changed>
```

It runs black, isort, flake8 and zizmor (GitHub workflows). The CI uses `--all-files`; with
`core.autocrlf=true` (usual on Windows) do not: the line-ending hook fails and rewrites every
CRLF file of the repository.

## Conventions

- NumPy docstrings, in reStructuredText. Give the unit of each physical argument. Defaults:
  cm-1, bar, K, cm.
- A new data file inside `radis/` must be added to `MANIFEST.in`, or users will not get it.
- `radis.test` is not in the installed package: do not import it from the rest of `radis`
  (except under `if __name__ == "__main__"`).
- Files in `examples/` named `plot*.py` are run to build the documentation.
