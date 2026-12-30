# Improvement report: The AI Layoff Trap

| | |
|---|---|
| Study | The AI Layoff Trap |
| Authors | Brett Hemenway Falk and Gerry Tsoukalas, 2026 |
| Version used | arXiv 2603.20617, version 4, 20 November 2026, https://arxiv.org/abs/2603.20617 |
| Census score before | 2 of 6: a theoretical model stated in full, with its assumptions, formulas and proofs printed; no code published |
| Census score after | 6 of 6: the solved general equilibrium example of Appendix B computed again from the printed equations and the authors' own illustrative values; both automation rates agree to all nine printed decimals; mark "a secondary output (Appendix B example); values are the authors' illustrative assumptions" |
| Date | 29 December 2026 |
| Done by | Claude Opus 5.5, under the census project's improvement protocol |
| Cost | 5.06 dollars at API list prices: 2.07 for the searches, the code and its checks and 2.99 for the second check and this repository |

## 1. Summary
The paper's headline is a formula: competing firms automate more than is best for them together, by a gap of l(1 - 1/N)/k (Proposition 1). No code was published, and a formula alone is not a computed number. This repository adds Python code that solves the paper's worked general equilibrium example (Appendix B, Proposition B.1) from its printed equations and values, and redraws Figure 1 from Proposition 1. The Nash automation rate (0.502780412) and the coordinated rate (0.154777371) come out as printed, and so do all 14 cells of Table B.1, which supports a level of 6 for a model that needs no data.

## 2. What the authors published
The paper only. It uses no data (its data statement says so). It says that the replication code that checks one step of the proof of Proposition B.1 in exact arithmetic will come out with a replication package, and that the authors share it on request until then. That code is not public and was not used. On 29 December 2026 we searched GitHub for "AI layoff trap" (four repositories, none by the authors), DataCite (nothing), the arXiv page (still version 4, no code link) and the public repositories of the first author on GitHub (none for this study). The census reading of 26 December had also searched the authors' sites and several archives and found nothing by the authors. Three replications by other people exist (on Zenodo and GitHub); they were not opened or used here.

## 3. What was improved
- `code/model.py` writes the example of Appendix B from its equations. For a given mean automation rate and installation total it solves the two market-clearing equations (B.5) for output and the price of the outside good, with worker income lost as tasks are automated. It then forms the owners' utility (B.7), takes the derivative of a single firm's utility in its own automation rate (the firm moves the mean by 1/N), and finds the symmetric Nash rate where that derivative is zero. The coordinated rate maximizes the owners' utility when all firms move together.
- `code/run_all.py` runs it, computes every quantity of Table B.1 (output, profits, price, the utility of owners, workers and outside owners), the transfer that makes restraint better for everyone, and the share of capacity used, and checks on fine grids that the solution is a global best response.
- `code/figure1.py` redraws the three panels of Figure 1 from Proposition 1 with the caption's values, and computes the page 11 ratio of the Nash to the cooperative rate with many firms.
- `test/` holds the printed targets, the match rule and its own test, the planted-error tests, a test of Figure 1 against Proposition 1, and the paper's own proof of uniqueness redone in exact arithmetic (`test/test_uniqueness.py`). The last three were added at the second check.

## 4. How it was checked
- Main numbers (rule frozen before any run: within 4 percent and rounds to the printed digits): Nash rate 0.502780412 (ours 0.5027804119), coordinated rate 0.154777371 (ours 0.1547773708). Both pass.
- Side numbers, all pass: the 14 cells of Table B.1 to six decimals; p1 = 0.85 and B = 1; the transfer 0.035898310; the gain of each owner group after the transfer, 0.034375, and of workers, 0.973490; output at 18, 30 and 43 percent of capacity; the coordinated rate equals the root of the printed cubic (B.12) and also maximizes joint profits and minimizes the outside price; the page 11 ratio is 2.
- Internal checks: the linear solve agrees with the paper's closed form (B.6) and the utility formula (B.7) agrees with utility built from the preferences and budgets (gaps below 1e-40); the solution stays in the regime the paper assumes (rate floor binds, workers do not borrow); the parameter values agree with the paper's text.
- Planted errors, each shown to fail the main check: worker income that ignores displacement (no interior rate: full automation); a firm that moves the mean one for one (gives the coordinated rate, 0.1548, as Nash); a firm that ignores its effect on the aggregates (0.5524); installation summed without the 1/N (0.3951 and 0.1082); the owners' spending share used for workers (0.3492 and 0.3367). The unchanged model passes. Two more were added at the second check because they land inside the 4 percent band and only the rounding test rejects them: the owners' terminal endowment read as a share per firm (Nash rate 0.5043) and worker income without the endowment term (0.4912 and 0.1512).
- Uniqueness, by the paper's own argument (page 67), redone in exact rational arithmetic at the second check: at symmetry the numerator of the first-order condition has degree six with Bernstein coefficient signs (+, +, +, +, -, -, -); the two sign conditions on the boxes of (B.13) hold, with 160 coefficients of degree (7, 3, 4) and 845 coefficients of degree (12, 4, 12), all positive, as the paper states. The authors' code for this step is not public; this is ours.
- Figure 1: same shapes and boundaries as the printed panels, compared by eye (the paper shades contour bands, ours shades continuously). It prints no digits. A test added at the second check rebuilds each panel's wedge from the cases of Proposition 1 with the caption's definitions, and checks four points of the dashed boundary read off the printed figure (band alone).
- A run from a clean copy gave identical outputs. A second check by a new agent solved the example with its own method (best responses by direct maximization, the Nash rate as their fixed point) and found 0.502780411943 and 0.154777370773, the same to 12 decimals. It planted three errors that the first tests let pass (one panel of Figure 1 drawn with the replacement rate reversed, workers' hours taken as all output, the match rule without its rounding test); each now stops the run. The run also stops on any failed check, where before a failed side check was only written to a file.

## 5. What it does not do
It does not compute the headline: Proposition 1(iii) is a formula, and evaluating it adds nothing. The level rests on the worked example of Appendix B, a secondary output that the paper presents as an existence example, not a calibration. The proof of uniqueness is redone with our own code, not the authors' (which is not public). Nothing here comes from data.

## 6. Choices the paper does not state
The solver and its tolerance (mpmath, 40 digits, tolerance 1e-30). N treated as continuous in Figure 1. The friction k for the page 11 ratio (1, as in Figure 1; the ratio is the same for any k above the cost saving, which the paper assumes there). Details are in `out/choices.tsv`.

## 7. How to get the data
No data are needed. The parameter values are typed from the paper, with their page, in `inputs/params.tsv` and `inputs/figure1.tsv`.

## 8. How to run it
Python 3.11 with sympy 1.13, mpmath 1.3, numpy 1.26 and matplotlib 3.10. From the folder `improved/`: `python3 code/run_all.py inputs` (add `--paper-text <plain text of the paper>` to check the typed values against the paper). It takes about half a minute, writes `out/results.tsv`, `out/checks.txt`, `out/planted.txt` and `out/figure1.png`, runs every test in `test/`, and stops with a message if any fails.

## 9. Files
`code/` (model, runner, figure), `inputs/` (values from the paper and their sources), `test/` (printed targets, match rule and its test, planted errors, Figure 1 test, uniqueness proof), `out/` (results, checks, choices, figure), `log/frozen.txt` (the note frozen before the first run). All of these are in `improved/`.

## Note of 29 December 2026: the 10 percent match rule

On 29 December 2026 the project lead changed the census project's match rule: a re-run number matches when it is within 10 percent of the printed number and in the same direction. The condition that it also round to the printed digits was dropped, and a printed bound is compared as the printed number. The rules for a match stated in this file are those in force when it was written (within 4 percent, and in some cases rounding to the printed digits). Under the new rule the level of this study, 6 of 6, does not change.
