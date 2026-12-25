#!/bin/sh
# Computes the examples and typesets the manual.
cd "$(dirname "$0")"
export TEXINPUTS="../Development:$TEXINPUTS"   # the common style, n4sd4q.sty
SRC=examples.wl OUT=examples math -script ../Development/run_examples.wl > examples.log 2>&1 || exit 1
pdflatex -recorder -interaction=nonstopmode -halt-on-error FermiWick_Manual.tex > /dev/null && for run in 2 3; do pdflatex -recorder -interaction=nonstopmode FermiWick_Manual.tex > /dev/null; done
grep -E "Warning|Overfull|Error|missing example" FermiWick_Manual.log | grep -v "Font Warning" | head
sh ../Development/pdf_sources.sh --record FermiWick_Manual      # what the PDF is made from, to tell when it is out of date
rm -f FermiWick_Manual.fls FermiWick_Manual.aux FermiWick_Manual.out FermiWick_Manual.toc
