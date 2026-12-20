#!/usr/bin/env python3
"""Builds the arXiv source of the methods paper: paper/arxiv/source/ and paper/arxiv/methods-arxiv.tar.gz.

arXiv compiles the source with pdflatex and does not run BibTeX, so the folder holds:
methods.tex and preamble.tex with the comments removed, methods.bbl, the figures that
methods.tex includes, the generated tables that it inputs, and the generated files of numbers
that define at least one macro that methods.tex or these tables use (the files of the review
paper are left out; preamble.tex loads them only if they exist).

Then it compiles the folder as arXiv does (pdflatex three times, no BibTeX) in a scratch
directory, and stops on an error, an undefined reference or citation, or a missing file.

Usage: python3 scripts/make_arxiv.py   (from paper/, after latexmk -pdf methods.tex)
"""
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

PAPER = Path(__file__).resolve().parents[1]
OUT = PAPER / "arxiv"
SRC = OUT / "source"
MAIN = "methods"


def strip_comments(text):
    """Removes the comments: a line that is only a comment is dropped; elsewhere the text
    after an unescaped % is removed, and the % is kept (it still joins the line to the next)."""
    out = []
    for line in text.split("\n"):
        i = 0
        cut = None
        while i < len(line):
            if line[i] == "\\":
                i += 2
                continue
            if line[i] == "%":
                cut = i
                break
            i += 1
        if cut is None:
            out.append(line)
        elif line[:cut].strip() == "":
            continue
        else:
            out.append(line[:cut].rstrip() + "%")
    return "\n".join(out)


def macros_used(text):
    return set(re.findall(r"\\([A-Za-z]+)", text))


def main():
    tex = (PAPER / f"{MAIN}.tex").read_text()
    pre = (PAPER / "preamble.tex").read_text()
    bbl = PAPER / f"{MAIN}.bbl"
    if not bbl.exists() or bbl.stat().st_mtime < (PAPER / f"{MAIN}.tex").stat().st_mtime - 3600:
        sys.exit(f"{bbl} is missing or old: run latexmk -pdf {MAIN}.tex first")
    shutil.rmtree(SRC, ignore_errors=True)
    (SRC / "figures").mkdir(parents=True)
    (SRC / "generated").mkdir(parents=True)

    (SRC / f"{MAIN}.tex").write_text(strip_comments(tex))
    (SRC / "preamble.tex").write_text(strip_comments(pre))
    shutil.copy(bbl, SRC / f"{MAIN}.bbl")

    figs = sorted(set(re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}", tex)))
    for f in figs:
        shutil.copy(PAPER / f, SRC / f)

    tables = sorted(set(re.findall(r"\\input\{(generated/[^}]*)\}", tex)))
    used = macros_used(tex)
    for t in tables:
        body = (PAPER / t).read_text()
        used |= macros_used(body)
        (SRC / t).write_text(strip_comments(body))

    numbers = re.findall(r"\\IfFileExists\{(generated/[^}]*)\}", pre)
    kept, dropped = [], []
    for f in numbers:
        path = PAPER / f
        if not path.exists():
            continue
        body = path.read_text()
        defined = set(re.findall(r"\\newcommand\{\\([A-Za-z]+)\}", body))
        if defined & used:
            (SRC / f).write_text(strip_comments(body))
            kept.append(f)
        else:
            dropped.append(f)

    # compile as arXiv does: pdflatex, no BibTeX
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) / "src"
        shutil.copytree(SRC, work)
        for _ in range(3):
            r = subprocess.run(["pdflatex", "-interaction=nonstopmode", f"{MAIN}.tex"], cwd=work,
                               capture_output=True, text=True)
        log = (work / f"{MAIN}.log").read_text(errors="replace")
        problems = [l for l in log.splitlines()
                    if l.startswith("!") or "undefined" in l or "File `" in l and "not found" in l]
        if r.returncode != 0 or problems:
            print("\n".join(problems[:20]))
            sys.exit("the arXiv source does not compile cleanly")
        pages = re.search(r"Output written on .*?\((\d+) pages", log.replace("\n", ""))
        shutil.copy(work / f"{MAIN}.pdf", OUT / f"{MAIN}-arxiv.pdf")

    tar = OUT / f"{MAIN}-arxiv.tar.gz"
    with tarfile.open(tar, "w:gz") as tf:
        for p in sorted(SRC.rglob("*")):
            if p.is_file() and not p.name.startswith("."):
                tf.add(p, arcname=str(p.relative_to(SRC)))
    size = tar.stat().st_size
    print(f"{tar}: {size / 1e6:.2f} MB; {pages.group(1) if pages else '?'} pages")
    print(f"figures: {len(figs)}; tables: {len(tables)}; numbers kept: {', '.join(kept)}")
    print(f"numbers left out (no macro used): {', '.join(dropped) or 'none'}")


if __name__ == "__main__":
    main()
