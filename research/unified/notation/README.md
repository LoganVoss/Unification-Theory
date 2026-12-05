# The illustrated LV operator

The two letters come from the final chalkboard illustration in the supplied second version of *Anchored Information and Emergent Geometry* (4 December 2026). The source image is 1536 × 1024 pixels. This encoding preserves the capital L's upper and lower flourishes, its enclosed counter, the flared foot, both ends of the V, and the space between the letters.

Select **LV Manuscript** and type **LV**. An OpenType standard ligature maps this pair to the operator. The same design is available directly at Unicode private-use U+E000. Both character outlines keep their original positions when ligatures are disabled. The font contains these characters, one space and the operator. Normal text should use the surrounding manuscript font.

The vector PDF and SVG use the same quadratic boundaries as the font. The PDF is suitable for LaTeX; scale it to 0.848 em in height and lower it by 0.080 em to reproduce the font's design size and baseline. The PNG has a transparent background. The facsimile PNG retains the chalk texture with the board removed. The source comparison aligns the crop, overlaid edge and printable outline. A second specimen shows the installed font at five raster sizes.

## Trace and verification

The lossless grayscale crop covers the half-open rectangle x = 922–1218, y = 301–513 in the native source. Its SHA-256 over raw grayscale pixels is recorded in `verification.json`. Broad selection polygons exclude the adjacent exponent, subscript, argument and ellipse. Local contrast, connected-component filtering and a subpixel quadratic approximation determine the outlines. The two letters use one shared coordinate transform. Stroke widths, relative position and spacing received no manual redesign. Paper grain and isolated chalk holes are consolidated for small type. The source crop remains available when the original tonal detail is required.

At the source resolution the TrueType glyph has 0.991 intersection-over-union with the selected one-color silhouette, and the rendered vector PDF has 0.995. The font covers 99.9% of the high-contrast pixels inside the two selection gates. The minimum distance of selected pixel centers between the letters is 6 native pixels. These metrics concern the geometric outline. The lossless source crop and texture facsimile preserve the distinct tonal records.

Rebuild with Python 3, NumPy, SciPy, Pillow, contourpy, fontTools, ReportLab and pypdfium2. Running `python draw.py` uses the accompanying crop and verifies its pixel checksum. The optional `--source` accepts the original image or the companion PDF with its embedded image; the PDF path additionally uses pypdf. The optional `--out` selects a destination directory. The script independently rasterizes the output font and PDF and checks the source alignment, including literal L followed by V.


For LaTeX, place [lv-notation.sty](lv-notation.sty) and [lv.pdf](lv.pdf) beside the document, then load the package. The anchor, iteration and argument are ordinary mathematical notation.

```tex
\usepackage{lv-notation}
% In math mode
\[ \LV_a^{\,n}(x) = U_a^n(x) \]
```
