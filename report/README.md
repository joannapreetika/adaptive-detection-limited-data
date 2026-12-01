# Project report (IEEE conference format)

Combined report for all four workloads; A, B, C and D are all written. Each owner should read their own sections and correct anything that misrepresents their work.

## Structure

```
report/
├── main.tex                 preamble, title/authors, \input of every section (IEEEtran, conference, a4paper)
├── refs.bib                 references (BibTeX, IEEEtran style)
├── figures/                 every image used in the report (prefix a_, b_, c_, d_ by workload)
└── sections/
    ├── 0_abstract.tex        shared
    ├── 1_introduction.tex    shared
    ├── 2_background.tex      shared + Workload C (diagonal loading) + B/D (robustness)
    ├── 3_methodology.tex     shared + one subsection per workload
    ├── 4_setup.tex           scenario table (shared) + experiments table (one block per workload)
    ├── 5_results.tex         only \input's the four files below
    ├── 5a_validation.tex     Workload A
    ├── 5b_finite_k.tex       Workload B
    ├── 5c_loading.tex        Workload C
    ├── 5d_robustness.tex     Workload D
    ├── 6_discussion.tex      one paragraph block per workload, marked with % ---- Workload X ----
    ├── 7_conclusion.tex      one bullet per workload
    └── appendix.tex          derivations and tables for A and C (optional, not counted in the 8 pages)
```

## Editing your part

1. Your results are in your own `5x_*.tex` file; your parts of the shared sections are marked `% ---- Workload X ----`. The `\todo{...}` macro (red text) is still available for notes to each other; remove all of them before submission.
2. Put figures in `figures/` with your prefix (e.g. `b_pd_vs_snr.png`) and include them with `\includegraphics{b_pd_vs_snr.png}`.
   - Use **light-background** figures (white background) so they print well; export at 300 dpi.
   - Multi-panel figures: use `figure*` (full page width).
3. Add references to `refs.bib` and cite with `\cite{key}`. Existing keys: `reed1974`, `kelly1986`, `robey1992`, `demaio2007`, `carlson1988`, `hudson1981`, `kay1998`.
4. Before submission: no `\todo` left.

## Rules from the brief

- IEEE conference template, A4, font ≥ 10 pt, margins ≥ 0.5 in: `\documentclass[conference,a4paper]{IEEEtran}` gives this. **Do not edit `IEEEtran.cls`.**
- **Max 8 pages**, excluding references and the appendix. The body now ends on page 8 (references start in its second column), so there is **almost no spare space**: anything added must replace something or go to the appendix.
- Simple English, explain what each result shows; keep all results, no unnecessary formulas or plots.
- Repository link is in the abstract and introduction (`\repo` macro in `main.tex`).

## Compiling

**Overleaf:** New Project → *IEEE Conference Template* (https://www.overleaf.com/latex/templates/ieee-conference-template/grfzhhncsfqn) → delete the template's example `.tex` → upload `main.tex`, `refs.bib`, `sections/` and `figures/` → Menu → Main document: `main.tex`. The template already provides `IEEEtran.cls`.

**Locally:** `pdflatex main`, `bibtex main`, `pdflatex main`, `pdflatex main` (needs the `IEEEtran` package, included in MiKTeX/TeX Live). Build files are git-ignored.

## Notes

- `figures/c_*.png` are light-theme exports of `workload-c/c2_pd_vs_loading.m` and `c5_k_vs_j.m` (same seeds, same numbers as `workload-c/results/`).
- `figures/a_pd_exact_vs_mc.png` is a light-background rerun of experiment A5 (`Workload_A/code/python/run_workload_A.py A5`, same seed 505, same numbers) with a light copy of `plotstyle.py`; the repo's own `A5_pd.png` stays dark.
- `figures/b_pd_vs_snr.png` was re-plotted (light theme) from `workload-b/results/task1_finiteK.mat`, with no new simulation.
- `figures/d_steering_mismatch.png` is a light-theme export of `workload-d/d1_steering_mismatch.m` (same seeds, same numbers).
- `main.tex` allows two full-width figures per page (`dbltopnumber`) so they stay near their sections; this does not touch `IEEEtran.cls`.
- Workload C quotes Workload B's unloaded "SNR for P_D = 0.9" (Table V); keep them consistent if B's numbers change.
