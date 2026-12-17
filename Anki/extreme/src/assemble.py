"""Concatenate the chapter modules in book order into cards.json."""
import importlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

MODULES = ["c00_fm_ch01_ch02", "c03_numerics", "c04_ch04_to_ch07", "c08_appA_appB", "c09_appC_code"]

cards = []
for m in MODULES:
    if os.path.exists(os.path.join(HERE, m + ".py")):
        cards += importlib.import_module(m).CARDS
# store a bare "&" (LaTeX matrix column separator) as the entity &amp;: Anki
# fields are HTML, and MathJax reads the decoded text, so it still sees "&".
BARE_AMP = re.compile(r"&(?!(?:amp|lt|gt|quot|apos|nbsp|#\d+|#x[0-9a-fA-F]+);)")
for c in cards:
    for k in ("front", "back"):
        c[k] = BARE_AMP.sub("&amp;", c[k])
out = os.path.join(HERE, "..", "cards.json")
with open(out, "w", encoding="utf-8") as fh:
    json.dump(cards, fh, ensure_ascii=False, indent=1)
print(len(cards), "cards ->", os.path.normpath(out))
