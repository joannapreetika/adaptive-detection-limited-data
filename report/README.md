# Project report (IEEE conference format)

Combined report for all four workloads. Workloads A and C are written; B and D have red `[TODO: ...]` placeholders.

## Structure

```
report/
├── main.tex                 preamble, title/authors, \input of every section (IEEEtran, conference, a4paper)
├── refs.bib                 references (BibTeX, IEEEtran style)
├── figures/                 every image used in the report (prefix a_, b_, c_, d_ by workload)
└── sections/
    ├── 0_abstract.tex        shared
    ├── 1_introduction.tex    shared
    ├── 2_background.tex      shared + Workload C (diagonal loading) + slot for B/D related work
    ├── 3_methodology.tex     shared + one subsection per workload
    ├── 4_setup.tex           scenario table (shared) + experiments table (one block per workload)
    ├── 5_results.tex         only \input's the four files below
    ├── 5a_validation.tex     Workload A
    ├── 5b_finite_k.tex       Workload B  (TODO)
    ├── 5c_loading.tex        Workload C
    ├── 5d_robustness.tex     Workload D  (TODO)
    ├── 6_discussion.tex      one paragraph block per workload, marked with % ---- Workload X ----
    ├── 7_conclusion.tex      one bullet per workload
    └── appendix.tex          one appendix section per workload (optional, not counted in the 8 pages)
```

## Adding your part

1. Search for `TODO` and your workload letter; replace each `\todo{...}` with your text. Results go in your own `5x_*.tex` file.
2. Put figures in `figures/` with your prefix (e.g. `b_pd_vs_snr.png`) and include them with `\includegraphics{b_pd_vs_snr.png}`.
   - Use **light-background** figures (white background) so they print well; export at 300 dpi.
   - Multi-panel figures: use `figure*` (full page width).
3. Add references to `refs.bib` and cite with `\cite{key}`. Existing keys: `reed1974`, `kelly1986`, `robey1992`, `demaio2007`, `carlson1988`, `hudson1981`, `kay1998`.
4. Before submission: no `\todo` left.

## Rules from the brief

- IEEE conference template, A4, font ≥ 10 pt, margins ≥ 0.5 in: `\documentclass[conference,a4paper]{IEEEtran}` gives this. **Do not edit `IEEEtran.cls`.**
- **Max 8 pages**, excluding references and the appendix. With A and C written, the body is ~5.7 pages, so **B and D have ~1 page each** (text + one figure or table). Move derivations and extra tables to the appendix.
- Simple English, explain what each result shows; keep all results, no unnecessary formulas or plots.
- Repository link is in the abstract and introduction (`\repo` macro in `main.tex`).

## Compiling

**Overleaf:** New Project → *IEEE Conference Template* (https://www.overleaf.com/latex/templates/ieee-conference-template/grfzhhncsfqn) → delete the template's example `.tex` → upload `main.tex`, `refs.bib`, `sections/` and `figures/` → Menu → Main document: `main.tex`. The template already provides `IEEEtran.cls`.

**Locally:** `pdflatex main`, `bibtex main`, `pdflatex main`, `pdflatex main` (needs the `IEEEtran` package, included in MiKTeX/TeX Live). Build files are git-ignored.

## Notes

- `figures/c_*.png` are light-theme exports of `workload-c/c2_pd_vs_loading.m` and `c5_k_vs_j.m` (same seeds, same numbers as `workload-c/results/`).
- `figures/a_pd_exact_vs_mc.png` is `Workload_A/results/figures/A5_pd.png`, which has a **dark** background; replace it with a light version.
- Workload C quotes Workload B's unloaded "SNR for P_D = 0.9" (Table V); keep them consistent if B's numbers change.
