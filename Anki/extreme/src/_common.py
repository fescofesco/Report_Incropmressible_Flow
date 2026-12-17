"""Shared helpers for the card sources. Each chapter module defines CARDS as a
list of dicts built with card(); assemble.py concatenates them in book order."""
import html
import os

BOOK = "Pipe-Flow-Report"
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
CODE_DIR = os.path.join(ROOT, "AdamsBashfort2", "src_matlab")


def card(chapter, source, front, back, exercise=False, front_figure=False):
    tags = ["%s::%s" % (BOOK, chapter)]
    if exercise:
        tags.append("%s::Exercises" % BOOK)
    c = {"front": front.strip(), "back": back.strip(), "source": source, "tags": tags}
    if front_figure:
        c["front_figure"] = True
    return c


def img(name):
    return '<img src="%s">' % name


def code(filename, start=None, end=None):
    """Verbatim MATLAB from the repository, HTML-escaped, in a <pre> block.
    start/end are 1-based inclusive line numbers."""
    with open(os.path.join(CODE_DIR, filename), encoding="utf-8") as fh:
        lines = fh.read().split("\n")
    if lines and lines[-1] == "":
        lines = lines[:-1]
    s = (start or 1) - 1
    e = end or len(lines)
    return "<pre>%s</pre>" % html.escape("\n".join(lines[s:e]), quote=False)
