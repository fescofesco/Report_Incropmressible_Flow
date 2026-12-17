"""Build the defense deck: .apkg (Anki apps) and .tsv (text import).

    pip install genanki
    python build_deck.py
"""
import html
import json
import os

import genanki

from cards import CARDS

HERE = os.path.dirname(os.path.abspath(__file__))
DECK_NAME = "Defense::Incompressible Pipe Flow"

CSS = """
.card { font-family: -apple-system, Roboto, "Segoe UI", sans-serif; font-size: 19px;
        line-height: 1.45; text-align: left; color: #1f2328; background: #ffffff;
        max-width: 34em; margin: 0 auto; padding: 0.6em 0.9em; }
.front { font-weight: 600; font-size: 20px; }
.flow .back { font-family: ui-monospace, Menlo, Consolas, monospace; font-size: 15px; line-height: 1.5; }
hr#answer { border: 0; border-top: 1px solid #d0d7de; margin: 0.9em 0; }
.nightMode.card, .night_mode .card { color: #e6edf3; background: #0d1117; }
"""

MODEL = genanki.Model(
    1876543210,
    "Defense card (pipe flow)",
    fields=[{"name": "Front"}, {"name": "Back"}, {"name": "Kind"}],
    templates=[{
        "name": "Card 1",
        "qfmt": '<div class="{{Kind}}"><div class="front">{{Front}}</div></div>',
        "afmt": '<div class="{{Kind}}"><div class="front">{{Front}}</div>'
                '<hr id="answer"><div class="back">{{Back}}</div></div>',
    }],
    css=CSS,
)


def to_html(text):
    return html.escape(text, quote=False).replace("\n", "<br>")


def main():
    deck = genanki.Deck(1876543211, DECK_NAME)
    rows = []
    for tag, front, back in CARDS:
        kind = "flow" if tag.endswith("flowcharts") else "plain"
        f, b = to_html(front), to_html(back)
        deck.add_note(genanki.Note(model=MODEL, fields=[f, b, kind], tags=["defense", tag],
                                   guid=genanki.guid_for(front)))
        rows.append((f, b, "defense " + tag))

    apkg = os.path.join(HERE, "Defense_Pipe_Flow.apkg")
    genanki.Package(deck).write_to_file(apkg)

    tsv = os.path.join(HERE, "Defense_Pipe_Flow.tsv")
    with open(tsv, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("#separator:tab\n#html:true\n#tags column:3\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")

    with open(os.path.join(HERE, "cards.json"), "w", encoding="utf-8") as fh:
        json.dump([{"front": f, "back": b, "tags": t} for f, b, t in rows], fh, ensure_ascii=False)

    print(len(rows), "cards ->", apkg)


if __name__ == "__main__":
    main()
