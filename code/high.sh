#!/bin/bash

highlight --style edit-emacs -l -f --syntax=scilab -O \
    latex --font ttfamily -i GaussHermite.sci -o GaussHermite.sci.tex

highlight --style edit-emacs -l -f --syntax=scilab -O \
    latex --font ttfamily -i gazKn.sci -o gazKn.sci.tex

highlight --style edit-emacs -l -f --syntax=scilab -O \
    latex --font ttfamily -i boltzmannBGK.sci -o boltzmannBGK.sci.tex

highlight --style edit-emacs -l -f --syntax=cpp -O latex \
    --font ttfamily -i geoforge.cpp -o geoforge.cpp.tex

highlight --style edit-emacs -l -f --syntax=cpp -O latex \
    --font ttfamily -i poiseuille_fext.cpp -o poiseuille_fext.cpp.tex

highlight --style edit-emacs -l -f --syntax=cpp -O latex \
    --font ttfamily -i poiseuille_pr.cpp -o poiseuille_pr.cpp.tex

highlight --style edit-emacs -l -f --syntax=cpp -O latex \
    --font ttfamily -i maBLB.hpp -o maBLB.hpp.tex

highlight --style edit-emacs -l -f --syntax=cpp -O latex \
    --font ttfamily -i globals.hpp -o globals.hpp.tex

highlight --style edit-emacs -l -f --syntax=cpp -O latex \
    --font ttfamily -i geometry.hpp -o geometry.hpp.tex

highlight --style edit-emacs -l -f --syntax=cpp -O latex \
    --font ttfamily -i vspace.hpp -o vspace.hpp.tex

highlight --style edit-emacs -l -f --syntax=cpp -O latex \
    --font ttfamily -i node.hpp -o node.hpp.tex

highlight --style edit-emacs -l -f --syntax=cpp -O latex \
    --font ttfamily -i lattice.hpp -o lattice.hpp.tex

highlight --style edit-emacs -l -f --syntax=sh -O latex \
    --font ttfamily -i png2txt.sh -o png2txt.sh.tex


#cp -f ./highlight.sty ../highlight.sty
