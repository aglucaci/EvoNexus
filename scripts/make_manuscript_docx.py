"""Build docs/MANUSCRIPT.docx from docs/MANUSCRIPT.md.

pandoc does the structure; this adds the manuscript typography pandoc has no
opinion about (Letter, 1in margins, a serif body, journal-style table rules)
and keeps inline code monospaced so flags and filenames stay distinguishable
from prose.

Run:  python scripts/make_manuscript_docx.py
Needs: pandoc, python-docx.
"""
from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

import docx
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

SRC = Path("docs/MANUSCRIPT.md")
DST = Path("docs/MANUSCRIPT.docx")
SERIF, MONO, BODY = "Times New Roman", "Menlo", 11
USABLE = 9360  # dxa across Letter inside 1in margins


def column_widths(n: int) -> tuple[int, ...]:
    """A wider first column, the rest split evenly.

    Keyed off the column count rather than the table's position, because the
    manuscript gains and loses tables as it is edited and a positional map
    silently puts the wrong widths on the wrong table.
    """
    if n < 2:
        return (USABLE,)
    first = int(USABLE * (0.34 if n <= 3 else 0.26))
    rest = (USABLE - first) // (n - 1)
    widths = [first] + [rest] * (n - 1)
    widths[-1] += USABLE - sum(widths)  # absorb the rounding
    return tuple(widths)


def _fonts(el, name: str) -> None:
    rPr = el.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = rPr.makeelement(qn("w:rFonts"), {})
        rPr.append(rFonts)
    for slot in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rFonts.set(qn(slot), name)


def set_font(run, name=SERIF, size=None, bold=None):
    run.font.name = name
    _fonts(run._element, name)
    if size is not None:
        run.font.size = Pt(size)
    if bold is not None:
        run.font.bold = bold


def style(d, name, size, bold=False, italic=False, before=0, after=0,
          spacing=None, color=None, keep_next=False):
    st = d.styles[name]
    st.font.name = SERIF
    _fonts(st.element, SERIF)
    st.font.size, st.font.bold, st.font.italic = Pt(size), bold, italic
    if color is not None:
        st.font.color.rgb = color
    pf = st.paragraph_format
    pf.space_before, pf.space_after = Pt(before), Pt(after)
    if spacing is not None:
        pf.line_spacing = spacing
    pf.keep_with_next = keep_next


def rule(el, tag, sz):
    el.append(el.makeelement(qn(tag), {
        qn("w:val"): "single", qn("w:sz"): str(sz),
        qn("w:space"): "0", qn("w:color"): "000000"}))


def main() -> int:
    if not SRC.exists():
        print(f"missing {SRC}", file=sys.stderr)
        return 1
    with tempfile.TemporaryDirectory() as tmp:
        raw = Path(tmp) / "raw.docx"
        subprocess.run(["pandoc", str(SRC), "-f", "gfm+tex_math_dollars", "-t", "docx",
                        "-o", str(raw)], check=True)
        d = docx.Document(str(raw))

    for s in d.sections:
        s.page_width, s.page_height = Inches(8.5), Inches(11)
        s.top_margin = s.bottom_margin = Inches(1)
        s.left_margin = s.right_margin = Inches(1)

    black = RGBColor(0, 0, 0)
    style(d, "Normal", BODY, after=8, spacing=1.4)
    style(d, "Body Text", BODY, after=8, spacing=1.4)
    style(d, "First Paragraph", BODY, after=8, spacing=1.4)
    style(d, "Compact", BODY, after=4, spacing=1.25)
    style(d, "Heading 1", 17, bold=True, after=14, spacing=1.15,
          color=black, keep_next=True)
    style(d, "Heading 2", 13, bold=True, before=18, after=7, spacing=1.15,
          color=black, keep_next=True)
    style(d, "Heading 3", 11.5, bold=True, before=13, after=5, spacing=1.15,
          color=black, keep_next=True)
    style(d, "Block Text", 10, italic=True, before=8, after=10, spacing=1.25,
          color=RGBColor(0x44, 0x44, 0x44))

    def walk(paragraphs):
        for p in paragraphs:
            for r in p.runs:
                if r.style is not None and r.style.name == "Verbatim Char":
                    set_font(r, MONO, BODY - 1.5)
                else:
                    set_font(r)

    walk(d.paragraphs)
    for t in d.tables:
        for row in t.rows:
            for cell in row.cells:
                walk(cell.paragraphs)

    for idx, t in enumerate(d.tables):
        tblPr = t._tbl.tblPr
        for old in tblPr.findall(qn("w:tblBorders")):
            tblPr.remove(old)
        borders = tblPr.makeelement(qn("w:tblBorders"), {})
        rule(borders, "w:top", 12)
        rule(borders, "w:bottom", 12)
        tblPr.append(borders)
        widths = column_widths(len(t.columns))
        if widths and len(widths) == len(t.columns):
            assert sum(widths) == USABLE, (idx, sum(widths))
            grid = t._tbl.find(qn("w:tblGrid"))
            if grid is not None:
                for col, w in zip(grid.findall(qn("w:gridCol")), widths):
                    col.set(qn("w:w"), str(w))
            for row in t.rows:
                for cell, w in zip(row.cells, widths):
                    tcPr = cell._tc.get_or_add_tcPr()
                    for old in tcPr.findall(qn("w:tcW")):
                        tcPr.remove(old)
                    tcPr.append(tcPr.makeelement(
                        qn("w:tcW"), {qn("w:w"): str(w), qn("w:type"): "dxa"}))
            t.autofit = False
        for i, row in enumerate(t.rows):
            for cell in row.cells:
                for p in cell.paragraphs:
                    p.paragraph_format.space_before = Pt(2)
                    p.paragraph_format.space_after = Pt(2)
                    p.paragraph_format.line_spacing = 1.0
                    for r in p.runs:
                        set_font(r, r.font.name or SERIF, 9.5,
                                 True if i == 0 else None)
            if i == 0:
                for cell in row.cells:
                    tcPr = cell._tc.get_or_add_tcPr()
                    tcPr.append(tcPr.makeelement(qn("w:shd"), {
                        qn("w:val"): "clear", qn("w:color"): "auto",
                        qn("w:fill"): "EEF3F5"}))
                    for old in tcPr.findall(qn("w:tcBorders")):
                        tcPr.remove(old)
                    tcB = tcPr.makeelement(qn("w:tcBorders"), {})
                    rule(tcB, "w:bottom", 6)
                    tcPr.append(tcB)
                trPr = row._tr.get_or_add_trPr()
                trPr.append(trPr.makeelement(qn("w:tblHeader"), {}))

    footer = d.sections[0].footer
    fp = footer.paragraphs[0] if footer.paragraphs else footer.add_paragraph()
    fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = fp.add_run()
    for kind, val in (("w:fldChar", "begin"), ("w:instrText", None),
                      ("w:fldChar", "end")):
        if kind == "w:instrText":
            el = run._element.makeelement(qn(kind),
                                          {qn("xml:space"): "preserve"})
            el.text = " PAGE "
        else:
            el = run._element.makeelement(qn("w:fldChar"),
                                          {qn("w:fldCharType"): val})
        run._element.append(el)
    set_font(run, SERIF, 9)

    d.save(str(DST))
    print("wrote", DST)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
