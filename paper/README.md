# Holomorphic Feynman diagrams in four dimensions and the quantum BPS ring

Botao Li, Kangning Liu and Chi-Ming Chang

[Read the flagship paper (PDF)](three_part_paper.pdf) · [Results by gauge group](../guide/README.md) · [Calculations](../algorithms/README.md) · [Data](../data/README.md)

## Rebuild the manuscript

Run the following commands from this directory with a full TeX Live installation. The first pass writes the cross-references and the following passes resolve the table of contents, equation numbers and citations.

~~~sh
pdflatex -interaction=nonstopmode -halt-on-error -jobname=three_part_paper main.tex
pdflatex -interaction=nonstopmode -halt-on-error -jobname=three_part_paper main.tex
pdflatex -interaction=nonstopmode -halt-on-error -jobname=three_part_paper main.tex
~~~

[main.tex](main.tex) sets the reading order. [preamble.tex](preamble.tex) defines the notation and layout. [chapters/](chapters/) contains the text, appendices and bibliography. [figures/](figures/) contains the figures used by the manuscript.
