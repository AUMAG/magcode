# MAGCODE makefile
#
#   make test  - run the test suite (requires `matlab` on the PATH)
#   make doc   - typeset magcode-matlab.pdf from magcode-matlab.tex
#   make clean - remove LaTeX auxiliary files
#
# The documentation reads the .m files directly (see \PrettyPrintFile in
# the .tex source). It also needs the bibliography files journals.bib and
# phd.bib, which are not part of this repository; place them on the BibTeX
# search path before running `make doc`.

Name = magcode-matlab

.PHONY: help test doc clean

help:
	@echo 'Targets: test, doc, clean'

test:
	matlab -batch "runtestsuite"

doc: $(Name).pdf

$(Name).pdf: $(Name).tex $(wildcard *.m) $(wildcard private/*.m)
	pdflatex $(Name)
	bibtex $(Name)
	pdflatex $(Name)
	pdflatex $(Name)

clean:
	rm -f $(Name).aux $(Name).bbl $(Name).blg $(Name).log $(Name).out \
	      $(Name).toc $(Name).run.xml $(Name)-blx.bib
