#!/usr/bin/env bash
# Build the canvas: PDF in build/look/, and index.html with the SVG inlined into view-template.html.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build/look
typst compile --root ../.. xb2-canvas.typ build/look/xb2-canvas.pdf
typst compile --root ../.. xb2-canvas.typ build/look/xb2-canvas.svg
awk -v svg=build/look/xb2-canvas.svg '
  /<!--SVG-->/ { i = index($0, "<!--SVG-->"); printf "%s", substr($0, 1, i - 1)
                 while ((getline line < svg) > 0) print line
                 print substr($0, i + 10); next }
  { print }' view-template.html > index.html
