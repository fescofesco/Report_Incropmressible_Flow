# Coverage report — Defense Pipe Flow (Extreme)

Built with the `extreme-textbook-anki` skill from `Report/main.tex` / `Report/main.pdf`
(77 pages). Source of truth for the cards: `src/*.py` → `cards.json` (`python src/assemble.py`).

| | |
|---|---|
| Cards | 527 Basic cards, in report order |
| Pages processed | 1–77 (all) |
| Chapters / appendices | 7 + A, B, C + front matter |
| Figures | 14 / 14 on cards (6 TikZ diagrams cropped from the PDF at 4×, 8 original PNG plots) |
| Tables | 6 / 6 data tables (Poisson verification, ghost cells, module list, Nusselt check, parameters, App. A ghost table); the Stichwortverzeichnis is an index and is covered term by term |
| Code listings | 27 / 27, reproduced verbatim from `AdamsBashfort2/src_matlab` (42 "reproduce" cards, long files split into coherent blocks) |
| Worked examples | Section 3.6 scalar and block Thomas examples, every step (19 cards) |
| Exercises | the assignment tasks (9 cards, tag `Exercises`) |
| Media files | 21 |

## Per chapter

| Chapter | Cards | Status |
|---|---|---|
| Front matter (assignment, AI statement) | 11 | complete |
| 1 Problem Description | 12 | complete |
| 2 Mathematical Formulation | 46 | complete |
| 3 Numerical Solution | 202 | complete |
| 4 Implementation | 35 | complete |
| 5 Analytical Solution | 50 | complete |
| 6 Results | 27 | complete (parameters already carded in earlier chapters are not repeated) |
| 7 Conclusion | 4 | complete |
| A Cylindrical FVM derivation | 39 | complete |
| B Temperature / Nusselt audit | 28 | complete |
| C MATLAB source | 73 | complete |

## Potential corrections flagged on cards (not fixed in the report)

1. **Simulation-parameter table**: lists `n_steps = 30,000`, but `constants.m` sets 100,000 and the run
   converges at step 69,864.
2. **Module table, `apply_bc_T.m`**: described as enforcing the temperature BCs; the function is a no-op
   (BCs are applied by ghost cells in `compute_rhs_T.m`).
3. **Convective CFL**: the text quotes Δt/Δz = 0.01; `main.m` prints max(Δt/Δr, Δt/Δz) = 0.2.
   Both are below 1.
4. **Appendix A strong form**: the radial momentum equation omits the hoop-stress term, while its
   discretisation (and the main text and code) include −u/r².

Also noted, not a card: `light_figure.m` is called by `main.m` but is neither in the module table nor
in the code appendix.

## Checks run (all on the final build)

- `validate.py` (sources): PASS, 0 errors. 323 warnings, all review signals: 307 near-duplicate fronts
  from the 26 "role of function X" cards sharing one template, 16 answers without bold (within the 10 % floor).
- `verify_deck.py` (Sect. 58): PASS, 527 notes = 527 cards, 21 media, canonical templates, order 1..N.
- `deep_audit.py` (Sect. 61): PASS — HTML parsed, media integrity, page citations vs chapter ranges.
- `selftest.py`: 68 / 68 broken variants caught.

## Known limits

- The AnkiWeb copy is text-only (the web form cannot take images): 33 cards there lack their figure;
  the `.apkg` has them.
- The skill's checker flags any front containing the word "main" (`\bmain\b`); fronts therefore say
  "the driver script" instead of `main.m`.
- No check can replace reviewing cards in the real Anki client.
