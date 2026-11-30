"""Assemble final-size PDF and editable SVG pages from matching vector panels."""
import argparse
import re
from io import BytesIO
from subprocess import run
from xml.etree import ElementTree as ET

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from figure_grid import ROOT, ROWS, WIDTH, grid

PT = 72 / 25.4
SVG = "http://www.w3.org/2000/svg"
XLINK = "http://www.w3.org/1999/xlink"
ET.register_namespace("", SVG)
ET.register_namespace("xlink", XLINK)
from matplotlib import font_manager

pdfmetrics.registerFont(TTFont("Arial Bold", font_manager.findfont(
    font_manager.FontProperties(family="Arial", weight="bold"))))


def append_svg(page, path, key, x, y, width, height):
    src = ET.parse(path).getroot()
    _, _, w, h = map(float, src.get("viewBox").split())
    assert abs(width - w) < .002 and abs(height - h) < .002
    # Preserve internal references when different panels use the same marker or clip ID.
    ids = {e.get("id"): key + "-" + e.get("id") for e in src.iter() if e.get("id")}
    for el in src.iter():
        for attr, value in list(el.attrib.items()):
            if attr == "id":
                el.set(attr, ids[value])
            elif attr in ("href", f"{{{XLINK}}}href") and value.startswith("#"):
                el.set(attr, "#" + ids[value[1:]])
            elif "url(#" in value:
                el.set(attr, re.sub(r"url\(#([^)]*)\)", lambda m: "url(#" + ids[m[1]] + ")", value))
    group = ET.SubElement(page, "g", id="panel-" + key, transform=f"translate({x:.7f},{y:.7f})")
    group.extend(e for e in src if e.tag != f"{{{SVG}}}metadata")


def assemble(name):
    height, slots = grid(name)
    dims = (WIDTH * PT, height * PT)
    writer = PdfWriter()
    out = writer.add_blank_page(*dims)
    buf = BytesIO()
    letters = Canvas(buf, pagesize=dims)
    letters.setFont("Arial Bold", 9)
    letters.setFillColorRGB(.1,.1,.1)
    svg = ET.Element(f"{{{SVG}}}svg", width=f"{WIDTH}mm", height=f"{height}mm",
                     viewBox=f"0 0 {dims[0]:.7f} {dims[1]:.7f}")
    ET.SubElement(svg,"rect",width="100%",height="100%",fill="white")
    for key, x, y, w, h in slots:
        panel = ROOT / "panels" / key
        src = PdfReader(panel.with_suffix(".pdf")).pages[0]
        assert abs(float(src.mediabox.width) - w * PT) < .002
        assert abs(float(src.mediabox.height) - h * PT) < .002
        out.merge_transformed_page(src, Transformation().translate(x*PT, (height-y-h)*PT))
        append_svg(svg, panel.with_suffix(".svg"), key, x*PT, y*PT, w*PT, h*PT)
        left, baseline = (x+.30)*PT, (y+2.66)*PT
        letters.drawString(left, dims[1]-baseline, key[-1])
        ET.SubElement(svg, "text", x=str(left), y=str(baseline), attrib={
            "font-family": "Arial", "font-weight": "bold", "font-size": "9", "fill": "#1a1a1a",
            "id": "letter-" + key}).text = key[-1]
    letters.save()
    out.merge_page(PdfReader(buf).pages[0])
    writer.add_metadata({"/Title": name.replace("_", " ")})
    pdf = ROOT / (name + ".pdf")
    writer.write(pdf)
    ET.ElementTree(svg).write(ROOT / (name + ".svg"), xml_declaration=True, encoding="utf-8")
    run(["pdftoppm", "-r", "300", "-png", "-singlefile", str(pdf), str(ROOT / name)], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--supplement-only", action="store_true")
    for name in (["Figure_S1"] if parser.parse_args().supplement_only else ROWS):
        assemble(name)
