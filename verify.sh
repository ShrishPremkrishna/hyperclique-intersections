#!/bin/sh
# Run from any directory. All generated files go in a fresh temporary directory.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
python3 -I check.py > "$out/check.txt"
diff -u check.expected "$out/check.txt"
echo 'Python checks match check.expected.'
g++ -std=c++17 -O2 -Wall -Wextra -fsanitize=undefined \
    -fno-sanitize-recover audit.cpp -o "$out/audit"
"$out/audit" > "$out/audit.txt"
diff -u audit.expected "$out/audit.txt"
echo 'C++ checks match audit.expected.'

export SOURCE_DATE_EPOCH=1797854400 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$out" \
        hypercliques.tex > "$out/console" || { cat "$out/console"; exit 1; }
done
if grep -E 'Warning|Overfull|Underfull' "$out/hypercliques.log"; then
    exit 1
fi
if cmp -s hypercliques.pdf "$out/hypercliques.pdf"; then
    echo 'Rebuilt PDF matches byte for byte.'
else
    echo 'PDF bytes differ. Comparing extracted text with Poppler.'
    pdftotext -layout hypercliques.pdf "$out/included.txt"
    pdftotext -layout "$out/hypercliques.pdf" "$out/rebuilt.txt"
    diff -u "$out/included.txt" "$out/rebuilt.txt"
    echo 'Rebuilt PDF matches in extracted text only.'
fi
