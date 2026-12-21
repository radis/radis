#!/usr/bin/env python3
"""Render the versioned conda-forge recipe for a specific radis release.

# Written by AI: conda-forge automation pipeline
# (radis/radis -> conda-forge feed).

Reads the source-of-truth recipe template (conda-forge/recipe/meta.yaml) and
overwrites the ``version`` and the sdist ``sha256`` with the values of the
release being published, writing the result to ``--out``.

The template keeps the *last released* values so the recipe is always
buildable/testable on its own; publish-condaforge.yml calls this script right
before opening the feedstock PR.

Usage::

    python conda-forge/scripts/render_recipe.py \\
        --version 0.18.0 \\
        --sha256 <64 hex chars> \\
        --out rendered/meta.yaml
"""

import argparse
import re
import sys
from pathlib import Path

VERSION_RE = re.compile(r'{%\s*set\s+version\s*=\s*"([0-9A-Za-z][0-9A-Za-z._-]*)"\s*%}')
SHA256_RE = re.compile(r"^(\s*sha256:\s*)[0-9a-f]{64}[ \t\r]*$", re.MULTILINE)


def render(template: str, version: str, sha256: str) -> str:
    """Return the recipe text with ``version`` and ``sha256`` replaced."""
    # Validate inputs loudly (never silently write a broken value).
    if not re.fullmatch(r"[0-9A-Za-z][0-9A-Za-z._-]*", version):
        raise ValueError(f"invalid version: {version!r}")
    if not re.fullmatch(r"[0-9a-f]{64}", sha256):
        raise ValueError(f"sha256 must be 64 lowercase hex chars, got {sha256!r}")

    version_line = f'{{% set version = "{version}" %}}'
    text, n = VERSION_RE.subn(lambda _m: version_line, template, count=1)
    if n != 1:
        raise ValueError(
            'could not find a single `{% set version = "..." %}` in template'
        )
    text, n = SHA256_RE.subn(lambda m: f"{m.group(1)}{sha256}", text, count=1)
    if n != 1:
        raise ValueError("could not find a single `sha256:` line in template")
    return text


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--template",
        default=str(Path(__file__).resolve().parents[1] / "recipe" / "meta.yaml"),
        help="template recipe to stamp (default: conda-forge/recipe/meta.yaml)",
    )
    parser.add_argument("--version", required=True, help="radis version, e.g. 0.18.0")
    parser.add_argument(
        "--sha256", required=True, help="64-char lowercase hex sha256 of the sdist"
    )
    parser.add_argument("--out", required=True, help="destination meta.yaml path")
    args = parser.parse_args(argv)

    template = Path(args.template).read_text(encoding="utf-8")
    out = render(template, args.version, args.sha256)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    # Write LF explicitly: Path.write_text would translate "\n" to os.linesep
    # on Windows, making the rendered recipe CRLF while the template is LF.
    with Path(args.out).open("w", encoding="utf-8", newline="\n") as f:
        f.write(out)
    print(f"rendered {args.out} (version={args.version}, sha256={args.sha256[:8]}...)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
