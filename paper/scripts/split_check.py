"""Checks that the split of the paper loses no content.

Reads the source paper (before the split) and the two papers that replace it,
cuts the text of each into units (sentences, rows of tables, lines of code of
the algorithms), and prints the units of the source that are in neither of the
two papers. A unit may be dropped on purpose: write it in DROPPED below, with
the reason, and the check passes.

usage: python3 scripts/split_check.py SOURCE.tex methods.tex review.tex
"""
import re
import sys
from pathlib import Path

# units of the source that are dropped on purpose: (start of the unit, reason)
DROPPED = []


def strip_comments(s):
    return re.sub(r"(?<!\\)%.*", "", s)


def units(tex):
    """The units of a LaTeX file: sentences of the text, rows of tables, lines of
    algorithms. Each unit is normalized (spaces, hyphens, quotes)."""
    s = strip_comments(tex)
    s = s[s.index("\\begin{document}"):] if "\\begin{document}" in s else s
    out = []
    for block in re.split(r"\n\s*\n", s):
        b = block.strip()
        if not b:
            continue
        # rows of tables and lines of algorithms are units of their own
        if "\\\\" in b and ("tabular" in b or "&" in b or "\\State" in b):
            parts = [p for p in b.split("\\\\")]
        else:
            parts = re.split(r"(?<=[.:;])\s+(?=[A-Z\\$(])", b)
        for p in parts:
            n = norm(p)
            if len(n) >= 25:
                out.append(n)
    return out


def norm(s):
    # a reference to the companion paper ("Section 3 of [cite]") is the same unit,
    # and the commands of lists are not text
    s = re.sub(r"\s+of\s+\\cite[a-z]*(\[[^\]]*\])?\{[^}]*\}", " ", s)
    s = re.sub(r"\\(begin|end)\{[^}]*\}(\[[^\]]*\])?", " ", s)
    s = re.sub(r"\\label\{[^}]*\}|\\ref\{[^}]*\}|\\eqref\{[^}]*\}|\\cite[a-z]*\{[^}]*\}", " ", s)
    s = re.sub(r"[~{}$\\]|``|''|--+", " ", s)
    s = re.sub(r"[^0-9A-Za-z .,;:()=/+-]", " ", s)
    return re.sub(r"\s+", " ", s).strip().lower()


def main():
    src, a, b = (Path(x) for x in sys.argv[1:4])
    U = units(src.read_text())
    have = set(units(a.read_text())) | set(units(b.read_text()))
    # a unit is kept if it is in one of the two papers, or if its first words are
    # (the sentence may have been rewritten at its end)
    heads = {u[:60] for u in have}
    lost = [u for u in U if u not in have and u[:60] not in heads]
    lost = [u for u in lost if not any(u.startswith(norm(d[0])) for d in DROPPED)]
    print(f"{src.name}: {len(U)} units; {a.name} and {b.name}: {len(have)}")
    print(f"dropped on purpose: {len(DROPPED)}; lost: {len(lost)}")
    for u in lost:
        print("  LOST:", u[:150])
    return 1 if lost else 0


if __name__ == "__main__":
    sys.exit(main())
