#!/bin/sh
# Computes the examples and typesets the showcase.
cd "$(dirname "$0")"
export TEXINPUTS="../Development:$TEXINPUTS"   # the common style, n4sd4q.sty
SRC=examples.wl OUT=examples math -script ../Development/run_examples.wl > examples.log 2>&1 || exit 1
SRC=problems.wl OUT=examples math -script ../Development/run_examples.wl > problems.log 2>&1 || exit 1      # those of the first section
python3 make_figures.py || exit 1
pdflatex -recorder -interaction=nonstopmode -halt-on-error FermiWick_Showcase.tex > /dev/null && for run in 2 3; do pdflatex -recorder -interaction=nonstopmode FermiWick_Showcase.tex > /dev/null; done
grep -E "Warning|Overfull|Error|missing example" FermiWick_Showcase.log | grep -v "Font Warning" | head
sh ../Development/pdf_sources.sh --record FermiWick_Showcase      # what the PDF is made from, to tell when it is out of date
rm -f FermiWick_Showcase.fls FermiWick_Showcase.aux FermiWick_Showcase.out FermiWick_Showcase.toc
