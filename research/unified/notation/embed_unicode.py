"""Attach the published operator's Unicode mapping to a Tectonic-produced PDF."""
import argparse
from pathlib import Path

import pypdfium2 as pdfium
from fontTools.ttLib import TTFont
from pypdf import PdfReader, PdfWriter
from pypdf.generic import DecodedStreamObject, NameObject

HERE = Path(__file__).resolve().parent
SYMBOL = "\ue000"


def embed(source, destination):
    font = TTFont(HERE / "LV-Manuscript.ttf")
    gid = font.getGlyphID(font.getBestCmap()[ord(SYMBOL)])
    with pdfium.PdfDocument(source) as original:
        counts = [page.get_textpage().get_text_bounded().count(SYMBOL) for page in original]
    if sum(counts) == 0:
        raise ValueError("Input lacks ActualText for the LV character.")
    writer = PdfWriter(clone_from=source)
    seen = set()
    for page in writer.pages:
        fonts = page["/Resources"].get("/Font")
        if fonts is None:
            continue
        for ref in fonts.get_object().values():
            obj = ref.get_object()
            if ref.idnum in seen or not str(obj.get("/BaseFont", "")).endswith("LV-Manuscript"):
                continue
            if obj["/Encoding"] != "/Identity-H" or obj["/Subtype"] != "/Type0":
                raise ValueError("Unrecognized font encoding")
            seen.add(ref.idnum)
            cmap = DecodedStreamObject()
            cmap.set_data(f"""% Adobe character map
/CIDInit /ProcSet findresource begin
12 dict begin begincmap
/CIDSystemInfo << /Registry (Adobe) /Ordering (UCS) /Supplement 0 >> def
/CMapName /LV-Private-Use def /CMapType 2 def
1 begincodespacerange <0000> <FFFF> endcodespacerange
1 beginbfchar <{gid:04X}> <E000> endbfchar
endcmap CMapName currentdict /CMap defineresource pop end end
""".encode("ascii"))
            obj[NameObject("/ToUnicode")] = writer._add_object(cmap)
    if not seen:
        raise ValueError("Embedded LV font missing")
    temporary = destination.with_suffix(".unicode.tmp")
    try:
        writer.write(temporary)
        pdf = PdfReader(temporary)
        if [p.extract_text().count(SYMBOL) for p in pdf.pages] != counts:
            raise ValueError("Embedded glyph codes and accessible text disagree")
        with pdfium.PdfDocument(temporary) as pdf:
            if [p.get_textpage().get_text_bounded().count(SYMBOL) for p in pdf] != counts:
                raise ValueError("Second extractor disagrees")
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)
    print(f"{sum(counts)} copyable LV operators on {sum(bool(n) for n in counts)} pages")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    embed(args.input, args.output)
