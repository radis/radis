# Figures of the RADIS 2027 paper

The scripts that draw the figures of the line shape section, and the data they need. This folder is not part of the RADIS package. Figure names are those of the draft.

| Figure | Command | Data | Version of RADIS |
|---|---|---|---|
| A, steps of the ladder | `python fig3_ladder_steps.py`: an editable PowerPoint slide (needs `python-pptx`) | none | `dfa5b620` |
| B, same spectrum with LBL, LDM and ladder | `python fig1_accuracy.py` | test files of RADIS | `dfa5b620` |
| C, time against the number of lines | `python fig2_speed.py "1 core of AWS Graviton3" "2.6 GHz, 2 GB RAM"`: the text goes in the legend. About 2 minutes, one thread: set `NUMBA_NUM_THREADS=1` | test files of RADIS | `dfa5b620` |
| D, error against time, RADIS and ten other methods | `cd benchmark`, then `python fig_codes.py figure_D.png` | `radis_opt.csv`, `broadening.csv` | not needed |
| 21, kernels one by one | `python kernels_step_by_step.py kernels.png` | none | `dfa5b620` |

`draw.py` is the style of the figures, `methods.py` the three methods of figures B and C.

**Figures A, B, C and 21 need the version of RADIS given in the table**, a commit of the branch `ladder`: `git worktree add ../radis-paper dfa5b620`, then add that folder to `PYTHONPATH`. In that version the ladder uses the Voigt formula of Whiting (1968), like the reference of figures B and C. Since then the ladder uses the Voigt function of Schreier (2019), so figure B would also show the error of the formula of Whiting, and some functions used by figures A and 21 have other names.

Other figures of the paper are not here: their scripts were written by other authors.

## Data of figure D

    benchmark/runs/<code>_run.py  ->  all_codes.csv, step_runs.jsonl   ->  broadening.py  ->  broadening.csv
    benchmark/runs/radis_opt_run.py  ->  opt_runs.jsonl, score_*.json  ->  radis_opt.py   ->  radis_opt.csv

To draw the figure again, only the last files are needed. To measure again, in `benchmark/runs`, on Linux, with one thread:

1. `prep.py <case>` writes the line list, the same for all codes. Cases: `co` (test file of RADIS), `b1` and `b2` (CO2 and H2O, HITRAN, after `CASE=<case> python b1.py methods`), `hit` (CO2, HITEMP 2024). Line lists are not included.
2. `<code>_run.py <case> ...` runs one code. The first lines of each script give its arguments and the version of the code. The other codes must be installed first. `marfa_timer.py` adds a timer around the broadening step of MARFA.
3. `score.py <case>` gives the error of each spectrum against the exact sum of Voigt profiles, `exact.py`.
4. `collect.py` gathers the results in `code_comparison.csv`, here `all_codes.csv`.

All times of figures C and D were measured on the same type of computer, AWS `c7g.medium`: one core of a Graviton3 processor (ARM Neoverse V1, 2.6 GHz) and 2 GB of memory. In the files, `optold` is RADIS with the Voigt function of Whiting (1968), measured with `dfa5b620`, and `optnew` is RADIS with the one of Schreier (2019), measured with a test version of the branch `ladder` that was not published. `radis_opt_run.py` works with `dfa5b620` and with the branch `ladder`. Measured again with `2c00899c` of that branch, for `co`, `b1` and `b2` (all methods except line by line): same errors, times within 7 %.

Scripts and text written by AI [Claude Opus 5.6].
