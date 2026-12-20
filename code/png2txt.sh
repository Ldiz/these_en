#!/bin/bash
#
# File : png2txt.sh
# Deps : awk, imagemagick.

if [ $# -eq 0 ] then
    echo "Usage: $0  (input.png || directory/input*.png)" 
    exit 1
fi

echo  $(identify $1 | awk '{print $3}' | uniq | tr "x" " ") "$#"

for i in $*
do
    convert -flip $i txt:- | awk -F "[,: )(]" '$1 != "#" {print and($7,255)/255}'
done

exit 0
