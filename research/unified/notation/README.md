# LV operator · copy and use

| Use | Copy | Encoding |
|---|---|---|
| Manuscript symbol, with the LV Manuscript font | **** | One private-use character, U+E000. [Copy the exact character from LV.txt](LV.txt). |
| Portable plain text or Markdown | **ℒ𝒱** | Two Unicode script capitals, U+2112 and U+1D4B1. |
| ASCII or a keyboard with standard ligatures enabled | **LV** | U+004C and U+0056. |
| TeX math | `\LV` | Load the supplied macro package. |

A blank box in the first row means that the viewer lacks a font for U+E000. The portable spelling works wherever the reader's fonts include both script capitals. Copying a ligature typed as two letters generally retains those two underlying characters. Use [LV.txt](LV.txt) when software requires one code point.

## Read an equation

`ℒ𝒱_a(s)x` applies a specified reversible operation for parameter value *s* to state *x*, keeping reference *a* fixed. Identify the state, reference, and generator or control before evaluating it. The operation can be a time evolution, a calibrated change of preparation, or a change of basis.

| Expression in plain text | Meaning |
|---|---|
| `ℒ𝒱_a(0)x = x` | Zero parameter gives the identity. |
| `ℒ𝒱_a(−s) ℒ𝒱_a(s)x = x` | The inverse restores the anchored state. |
| `(ℒ𝒱_E^Σ)^n z` | On the two-sided return domain at fixed energy *E*, advance *z* by *n* upward probe crossings. |
| `D(ℒ𝒱_a(s)x)` | Read detector *D* after advancing the state. An autonomous detector evolution requires the fiber criterion. |

The manuscript derives the detector criterion and the signed work per crossing. [Anchored evolution](../foundations/anchors.tex) · [Return-area theorem](../area/chapter.tex).

## Use the font in a document

Download [LV-Manuscript.ttf](LV-Manuscript.ttf). On macOS open the file in Font Book and select **Install**. On Windows open the font and select **Install**. On Linux install it with your font manager or copy it to `~/.local/share/fonts/` and refresh the font cache. In the editor, select **LV Manuscript** for just the symbol and paste ****. You can also type **LV** or **ℒ𝒱** in this font. Its OpenType standard ligature produces the same outline. Use the document's regular typeface for indices, arguments and surrounding text. [Actual-size specimen at 13–58 pixels](inline-sizes.png).

## Typeset copyable mathematics

Put [lv-notation.sty](lv-notation.sty), [LV-Manuscript.ttf](LV-Manuscript.ttf), and [lv.pdf](lv.pdf) beside the TeX document. This example compiles with Tectonic or XeLaTeX. Both load the font by filename. The package scales the mark for inline text, displayed equations, subscripts and nested subscripts.

```tex
\documentclass{article}
\usepackage{lv-notation}
\begin{document}
The detector reads $D(\LV_a(s)x)$.
\[
  \LV_a(-s)\,\LV_a(s)x=x,\qquad
  (\LV_E^{\Sigma})^{n}z .
\]
\end{document}
```

On pdfLaTeX the package uses the vector PDF with the accessible text `LV`. For the single U+E000 character in extraction from a Tectonic PDF, compile with the font, then add its Unicode character map. From the repository root, with the original Tectonic output at `build/manuscript.pdf`, run

```sh
python research/unified/notation/embed_unicode.py build/manuscript.pdf build/manuscript-copyable.pdf
```

The mapping tool uses fontTools, pypdf and pypdfium2. It checks each page's extracted operator count with two readers before writing the requested output. It requires the embedded LV font and its accessibility spans. [Unicode mapping script](embed_unicode.py) · [Repository build instructions](../../../REPRODUCE.md).

## Source and verification

The outline follows the two letters in the author's archived chalkboard illustration. The 1536 × 1024 source was cropped at x = 922–1218 and y = 301–513 with the upper bounds excluded. The upper and lower flourishes and the space between the letters share one coordinate transformation. The TrueType outline has 0.991 intersection-over-union with the selected silhouette, and the vector PDF has 0.995. Both typed spellings render identically to the direct glyph in the font regression. [Source comparison](comparison.png) · [Texture facsimile](lv-facsimile.png) · [Verification data](verification.json).

From this directory, `python draw.py` rebuilds the font and specimens from the checksum-verified crop using NumPy, SciPy, Pillow, contourpy, fontTools, ReportLab and pypdfium2. The optional `--out` argument selects a separate output directory. [Drawing and verification script](draw.py).
