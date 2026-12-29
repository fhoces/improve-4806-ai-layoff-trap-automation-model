# The AI Layoff Trap (Falk and Tsoukalas, 2026): code written from the paper

The report is at [../IMPROVEMENT-REPORT.md](../IMPROVEMENT-REPORT.md).

- `code/model.py`: the example of Appendix B from its equations (B.1) to (B.8), with switches for the planted errors of the tests.
- `code/run_all.py`: the Nash and coordinated automation rates, the quantities of Table B.1, the transfer, the capacity shares, and the tests.
- `code/figure1.py`: Figure 1 and the page 11 ratio from Proposition 1.
- `inputs/`: the values typed from the paper, with their page, and `SOURCES.tsv`.
- `test/`: printed targets (`targets.tsv`, `cubic.tsv`), the match rule and its test, planted errors, the Figure 1 test, and the paper's
  uniqueness argument in exact arithmetic (`test_uniqueness.py`).
- `out/`: our results, checks, choices and figure. `log/frozen.txt`: the note written before the first run.

Run from this folder: `python3 code/run_all.py inputs`.
