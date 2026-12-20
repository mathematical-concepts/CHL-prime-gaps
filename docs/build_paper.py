#!/usr/bin/env python3
"""Compile the unified CHL2 manuscript to docs/whitepaper.pdf.

Run build_figures.py first. Requires pdflatex on PATH (TeX Live or MiKTeX).
Uses only the Python standard library. No latexmk, Perl, BibTeX, or manifests.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

if __package__:
    from . import build_figures
else:
    import build_figures

DOCS = Path(__file__).resolve().parent
TEX = DOCS / "whitepaper.tex"
PDF = DOCS / "whitepaper.pdf"
MAX_PASSES = 6


def check_source() -> list[Path]:
    source = TEX.read_text(encoding="utf-8")
    source = re.sub(r"(?<!\\)%[^\n]*", "", source)
    external = re.search(
        r"\\(?:input|include|bibliography|addbibresource|externaldocument|import|subimport)\s*\{", source
    )
    if external:
        raise ValueError("whitepaper.tex must be unified: external TeX/bibliography input found.")
    labels = re.findall(r"\\label\{([^{}]+)\}", source)
    if len(labels) != len(set(labels)):
        raise ValueError("Duplicate LaTeX labels in whitepaper.tex.")
    build_figures.validate(source)
    paths = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^{}]+)\}", source)
    if len(paths) != 12 or len(set(paths)) != 12:
        raise ValueError("Expected twelve distinct generated PDF figures.")
    images = []
    missing = []
    for number, name in enumerate(paths, start=1):
        p = (DOCS / name).resolve()
        if p.parent != DOCS / "figures" or p.suffix.lower() != ".pdf":
            raise ValueError(f"Figure must be a PDF directly inside docs/figures/: {name}")
        if not p.is_file():
            missing.append(name)
        else:
            data = p.read_bytes()
            if not data.startswith(b"%PDF-"):
                raise ValueError(f"Not a PDF file: {p}")
            # RC2 used identical filenames for figures drawn from rounded tables.
            # Check the literal metadata emitted by the pinned Matplotlib backend.
            label = build_figures.FIGURES[number - 1][1]
            title = f"/Title (CHL2 figure {number}: {label})".encode("ascii")
            subject = f"/Subject ({build_figures.FIGURE_SUBJECT})".encode("ascii")
            if title not in data or subject not in data:
                raise ValueError(f"Stale or mismatched figure: {name}. Run python docs/build_figures.py.")
            images.append(p)
    if missing:
        raise ValueError("Missing figures:\n  " + "\n  ".join(missing) +
                         "\nRun python docs/build_figures.py first (from the repository root).")
    return images


def state(directory: Path) -> tuple[bytes, ...]:
    """Track the files governing cross-references, contents, and bookmarks."""
    return tuple(
        (directory / ("whitepaper" + ext)).read_bytes()
        if (directory / ("whitepaper" + ext)).exists() else b""
        for ext in (".aux", ".toc", ".lof", ".lot", ".out")
    )


def log_problems(log: str) -> list[str]:
    markers = (
        r"(?:Reference|Citation) .+? undefined",
        r"There were undefined (?:references|citations)",
        r"There were multiply-defined labels",
        r"Label .+? multiply defined",
        r"Missing character:",
        r"Overfull \\[hv]box",
    )
    return [line.strip() for line in log.splitlines()
            if any(re.search(pattern, line) for pattern in markers)]


def save_failure_log(directory: Path, output: str) -> Path:
    destination = DOCS / "whitepaper.log"
    log = directory / "whitepaper.log"
    if log.is_file():
        shutil.copyfile(log, destination)
    else:
        destination.write_text(output, encoding="utf-8")
    return destination


def compile_paper(executable: str, *, keep_log: bool = False) -> None:
    images = check_source()
    env = os.environ.copy()
    env.setdefault("SOURCE_DATE_EPOCH", "0")
    env.setdefault("FORCE_SOURCE_DATE", "1")
    env.setdefault("TZ", "UTC")
    with tempfile.TemporaryDirectory(prefix=".chl2-latex-", dir=DOCS) as temp:
        work = Path(temp)
        # A previous manual compile may have left .aux/.toc files in docs/.
        # TeX can read those on its first pass even with -output-directory.
        shutil.copyfile(TEX, work / TEX.name)
        (work / "figures").mkdir()
        for image in images:
            shutil.copyfile(image, work / "figures" / image.name)
        previous = None
        log_text = ""
        output = ""
        command = [
            executable, "-interaction=nonstopmode", "-halt-on-error",
            "-file-line-error", "-no-shell-escape", "-recorder",
            TEX.name,
        ]
        try:
            for count in range(1, MAX_PASSES + 1):
                print(f"pdflatex pass {count}/{MAX_PASSES}", flush=True)
                try:
                    result = subprocess.run(
                        command, cwd=work, env=env, capture_output=True,
                        text=True, encoding="utf-8", errors="replace", timeout=180,
                        check=False,
                    )
                except subprocess.TimeoutExpired as exc:
                    raise RuntimeError("pdflatex exceeded 180 seconds in one pass.") from exc
                output = result.stdout + result.stderr
                log_path = work / "whitepaper.log"
                log_text = log_path.read_text(encoding="utf-8", errors="replace") if log_path.exists() else output
                if result.returncode:
                    print("\n".join(output.splitlines()[-40:]), file=sys.stderr)
                    raise RuntimeError(f"pdflatex exited with code {result.returncode}.")
                current = state(work)
                rerun = "Rerun to get" in log_text
                if previous == current and count >= 2 and not rerun:
                    break
                previous = current
            else:
                raise RuntimeError(f"References/contents did not stabilize after {MAX_PASSES} passes.")
            problems = log_problems(log_text)
            if problems:
                raise RuntimeError("LaTeX checks failed:\n  " + "\n  ".join(problems))
            built = work / "whitepaper.pdf"
            if not built.is_file() or built.stat().st_size == 0:
                raise RuntimeError("pdflatex did not produce a nonempty PDF.")
            # Replace only after a successful compilation; an existing PDF is
            # preserved on errors. Work and target are on the same filesystem.
            if keep_log:
                shutil.copyfile(log_path, DOCS / "whitepaper.log")
            built.replace(PDF)
        except (OSError, RuntimeError) as exc:
            logfile = save_failure_log(work, output)
            if isinstance(exc, PermissionError):
                exc = RuntimeError(f"{exc}\nClose any PDF viewer locking whitepaper.pdf, then retry.")
            raise RuntimeError(f"{exc}\nBuild log: {logfile}\nAny previously compiled PDF is unchanged.") from exc
    print(f"\nBuilt {PDF}")
    print("References and contents are stable; no missing glyphs or overfull boxes found.")
    print("Temporary LaTeX files have been removed.")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--keep-log", action="store_true", help="Save the final pass as docs/whitepaper.log")
    parser.add_argument("--pdflatex", default="pdflatex",
                        help="pdflatex executable or full path (default: pdflatex on PATH)")
    args = parser.parse_args()
    try:
        executable = shutil.which(args.pdflatex)
        if not executable:
            raise RuntimeError(
                f"Cannot find {args.pdflatex!r}. Install TeX Live or MiKTeX, "
                "put pdflatex on PATH, or pass --pdflatex with its full path."
            )
        compile_paper(executable, keep_log=args.keep_log)
        return 0
    except PermissionError as exc:
        print(f"Cannot write build files: {exc}\nClose any PDF viewer locking whitepaper.pdf, then retry.", file=sys.stderr)
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"Paper build failed: {exc}", file=sys.stderr)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
