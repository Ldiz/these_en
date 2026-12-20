all:
	latexmk --pdf these.tex

pspdf:
	latexmk --pdf these.tex
	pdftops these.pdf
	pstopdf these.ps

clean:
	latexmk -CA
