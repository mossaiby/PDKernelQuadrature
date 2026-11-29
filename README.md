# PDKernelQuadrature

Manuscript, figures and data for the paper

> **Kernel-adapted quadratures with reduced integration for three-dimensional peridynamics**
> M. Sotudeh, F. Mossaiby (corresponding author)
> Target journal: *Computers & Mathematics with Applications* (Elsevier)

The paper builds quadrature rules for complete spherical horizons on the uniform grid, as a
replacement for the partial-volume nodal sums of the standard meshfree scheme. The weights are
positive and follow from exactness conditions on a basis of Cartesian monomials divided by the
squared bond length, of degree 0 (Q0) or 2 (Q2). Reduced rules (Q0-R, Q2-R) put nonzero weights
on a symmetric subset of the family only. The same weights serve the bond-based (BB) model and
the ordinary state-based linear peridynamic solid (OSB in the file names). The rules are tested on
the dispersion of plane waves and on three dynamic fracture problems in 3D.

## Contents

```
paper/
  main.tex, main.bib     manuscript (elsarticle) and bibliography
  highlights.tex         highlights for submission
  notes.md               argument sheet, outline, open questions for the authors
  notation.md            terms and symbols used in the paper
  Figures/
    *.tex                TikZ sources of the schematics (standalone)
    *.plt                gnuplot scripts of the plots
    *.pdf, *.eps         built figures, used by main.tex
    data/dispersion/     dispersion errors, BB and OSB, m = 3..6, L/T/V waves, full and reduced rules
    data/damage/         damage fields of Examples 2-4, standard and reduced rules
quadrature/               supplementary data: points and weights of the Q0 and Q2 rules, full and
                          reduced, m = 3..6 (tables, CSV, JSON), the Python code that derives
                          them and a check script; see its README
draft-v0/                the authors' first draft, kept for reference
```

The raw simulation output (four zip archives, about 67 MB) is not in the repository.

## Building

The manuscript needs a TeX distribution with pdflatex, bibtex and the `stix2` and `zi4` fonts
(MiKTeX or TeX Live):

```
cd paper
pdflatex main
bibtex main
pdflatex main
pdflatex main
```

The figures are already built. To rebuild them, run from `paper/Figures`:

```
pdflatex Horizon-Grid                          # each TikZ schematic
gnuplot -e "fmt='pdf'" Dispersion-BB-M3.plt    # PDF of a plot
gnuplot Dispersion-BB-M3.plt                   # EPS of a plot
gnuplot -e "rel=1" Dispersion-BB-M3.plt        # relative-error version
```

The plots use the STIX Two Text font through gnuplot's cairo terminals.

## Data format

Dispersion files (`data/dispersion/<model>-<Total|Reduce>-M<m>-<L|T|V>.csv`) hold the wavenumber
k [1/m] and the errors |omega_h - omega| of the standard scheme and of the Q0 and Q2 rules, all
divided by the bar wave speed c0 = sqrt(E/rho), so they are in 1/m; the last column is the exact
omega/c0. The horizon is delta = 1 mm for every m, and the grid spacing is delta/m.

Damage files (`data/damage/Ex<n>-<model>-<standard|reduced>.csv`) hold x [mm], y [mm] and the
damage on the mid-thickness plane; the first line names the source run.

## Still to do

- Make the repository public once the paper is accepted.
