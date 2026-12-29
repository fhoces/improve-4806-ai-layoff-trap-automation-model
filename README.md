# Improvement of "The AI Layoff Trap" (Falk and Tsoukalas)

arXiv 2603.20617, version 4, 20 November 2026.

**What was improved, and how it was checked: see the report, [IMPROVEMENT-REPORT.md](IMPROVEMENT-REPORT.md).**

This repository holds one improvement made by the census of quantitative analyses of AI and the US economy: Python code, written from the paper
by the census project, that solves the worked general equilibrium example of Appendix B (Proposition B.1 and Table B.1), redoes the paper's
proof of uniqueness in exact arithmetic, and redraws Figure 1 from Proposition 1. Everything is in `improved/`. It holds none of the authors'
materials and no data.

## Where to get the original materials

- **The paper**: https://arxiv.org/abs/2603.20617 (version 4). The authors published no code. The paper uses no data.
- **Inputs**: none beyond the paper. The values of the example (B.11, page 66) and of the Figure 1 caption (page 12) are typed, with their
  page, in `improved/inputs/params.tsv` and `improved/inputs/figure1.tsv`.

## Running

Python 3 with sympy, mpmath, numpy and matplotlib. From `improved/`:

    python3 code/run_all.py inputs        # solves the example, draws Figure 1, runs every test (about half a minute)

It writes `out/results.tsv`, `out/checks.txt`, `out/planted.txt` and `out/figure1.png`, and stops with a message if any check fails.
