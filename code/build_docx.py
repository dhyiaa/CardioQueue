"""Build synchronized Word copies of the 226-input CardioQueue drafts."""

from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.style import WD_STYLE_TYPE
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[1]
PAIRS = [
    ("MS.md", "MS.docx"),
    ("SI.md", "SI.docx"),
]
BLACK = RGBColor(0, 0, 0)
EDITORIAL_RED = RGBColor(170, 0, 0)


def set_style(style, size, bold=False, color=None, before=0, after=0, line=2.0):
    style.font.name = "Times New Roman"
    style.font.size = Pt(size)
    style.font.bold = bold
    if color:
        style.font.color.rgb = color
    fmt = style.paragraph_format
    fmt.space_before = Pt(before)
    fmt.space_after = Pt(after)
    fmt.line_spacing = line


def set_cell_shading(cell, fill):
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:fill"), fill)
    tc_pr.append(shd)


def set_cell_width(cell, width_dxa):
    tc_pr = cell._tc.get_or_add_tcPr()
    tcw = tc_pr.find(qn("w:tcW"))
    if tcw is None:
        tcw = OxmlElement("w:tcW")
        tc_pr.append(tcw)
    tcw.set(qn("w:w"), str(width_dxa))
    tcw.set(qn("w:type"), "dxa")


def set_table_geometry(table, widths):
    table.autofit = False
    table.alignment = WD_TABLE_ALIGNMENT.LEFT
    tbl_pr = table._tbl.tblPr
    tblw = tbl_pr.find(qn("w:tblW"))
    tblw.set(qn("w:w"), str(sum(widths)))
    tblw.set(qn("w:type"), "dxa")
    ind = tbl_pr.find(qn("w:tblInd"))
    if ind is None:
        ind = OxmlElement("w:tblInd")
        tbl_pr.append(ind)
    ind.set(qn("w:w"), "120")
    ind.set(qn("w:type"), "dxa")
    grid = table._tbl.tblGrid
    for child in list(grid):
        grid.remove(child)
    for width in widths:
        col = OxmlElement("w:gridCol")
        col.set(qn("w:w"), str(width))
        grid.append(col)
    for row in table.rows:
        for cell, width in zip(row.cells, widths):
            set_cell_width(cell, width)
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            tc_mar = cell._tc.get_or_add_tcPr().find(qn("w:tcMar"))
            if tc_mar is None:
                tc_mar = OxmlElement("w:tcMar")
                cell._tc.get_or_add_tcPr().append(tc_mar)
            for edge, amount in [("top", 80), ("bottom", 80), ("start", 120), ("end", 120)]:
                node = tc_mar.find(qn("w:" + edge))
                if node is None:
                    node = OxmlElement("w:" + edge)
                    tc_mar.append(node)
                node.set(qn("w:w"), str(amount))
                node.set(qn("w:type"), "dxa")


def inline(paragraph, value):
    """Translate the limited inline Markdown used by these two drafts."""
    token = re.compile(r"(\[([^\]]+)\]\((https?://[^)]+)\)|\*\*([^*]+)\*\*|\*([^*]+)\*|`([^`]+)`)")
    pos = 0
    for match in token.finditer(value):
        if match.start() > pos:
            paragraph.add_run(value[pos:match.start()])
        if match.group(2):
            paragraph.add_run(match.group(2) + " (" + match.group(3) + ")")
        else:
            run = paragraph.add_run(match.group(4) or match.group(5) or match.group(6))
            run.bold = bool(match.group(4))
            run.italic = bool(match.group(5))
        pos = match.end()
    if pos < len(value):
        paragraph.add_run(value[pos:])


def add_numbering(doc):
    root = doc.part.numbering_part.element
    existing_abstract = [int(x.get(qn("w:abstractNumId"))) for x in root.findall(qn("w:abstractNum"))]
    existing_num = [int(x.get(qn("w:numId"))) for x in root.findall(qn("w:num"))]
    abstract_id = max(existing_abstract, default=0) + 1
    num_id = max(existing_num, default=0) + 1
    abstract = OxmlElement("w:abstractNum")
    abstract.set(qn("w:abstractNumId"), str(abstract_id))
    level = OxmlElement("w:lvl")
    level.set(qn("w:ilvl"), "0")
    for name, value in [("start", "1"), ("numFmt", "decimal"), ("lvlText", "%1.")]:
        node = OxmlElement("w:" + name)
        node.set(qn("w:val"), value)
        level.append(node)
    ppr = OxmlElement("w:pPr")
    ind = OxmlElement("w:ind")
    ind.set(qn("w:left"), "540")
    ind.set(qn("w:hanging"), "280")
    ppr.append(ind)
    level.append(ppr)
    abstract.append(level)
    root.append(abstract)
    num = OxmlElement("w:num")
    num.set(qn("w:numId"), str(num_id))
    ref = OxmlElement("w:abstractNumId")
    ref.set(qn("w:val"), str(abstract_id))
    num.append(ref)
    root.append(num)
    return num_id


def number_paragraph(paragraph, num_id):
    ppr = paragraph._p.get_or_add_pPr()
    numpr = OxmlElement("w:numPr")
    level = OxmlElement("w:ilvl")
    level.set(qn("w:val"), "0")
    num = OxmlElement("w:numId")
    num.set(qn("w:val"), str(num_id))
    numpr.extend((level, num))
    ppr.append(numpr)


def add_table(doc, lines):
    rows = [[part.strip() for part in line.strip().strip("|").split("|")] for line in lines]
    if len(rows) > 1 and all(re.fullmatch(r":?-{3,}:?", part) for part in rows[1]):
        rows.pop(1)
    width = max(len(r) for r in rows)
    header = rows[0][0] if rows else ""
    if width == 5 and header == "Window":
        widths = [1250, 2350, 1600, 2560, 1600]
    elif width == 3 and header == "Input category":
        widths = [3150, 800, 5410]
    elif width == 3 and header == "Measure":
        widths = [2350, 3010, 4000]
    elif width == 6 and header == "Selected records":
        widths = [1250, 1150, 1740, 1740, 1740, 1740]
    elif width == 6 and header == "Model / criterion":
        widths = [2400, 1000, 1490, 1490, 1490, 1490]
    elif width == 4 and header.startswith("Evaluation source"):
        widths = [4140, 1480, 1870, 1870]
    elif width == 4 and header == "First ranked records":
        widths = [2440, 2130, 2510, 2280]
    elif width == 6 and header == "First records":
        widths = [1250, 1050, 1900, 1400, 2100, 1660]
    else:
        widths = [int(9360 / width)] * width
        widths[-1] = 9360 - sum(widths[:-1])
        if width >= 4:
            widths[0] += 800
            widths[-1] -= 800
    table = doc.add_table(rows=len(rows), cols=width)
    table.style = "Table Grid"
    for r, row in enumerate(rows):
        trpr = table.rows[r]._tr.get_or_add_trPr()
        trpr.append(OxmlElement("w:cantSplit"))
        for c, value in enumerate(row):
            cell = table.cell(r, c)
            cell.text = ""
            p = cell.paragraphs[0]
            inline(p, value)
            if r == 0:
                p.paragraph_format.keep_with_next = True
                for run in p.runs:
                    run.bold = True
            for run in p.runs:
                run.font.name = "Times New Roman"
                run.font.size = Pt(10)
        if r == 0:
            trpr = table.rows[0]._tr.get_or_add_trPr()
            repeat = OxmlElement("w:tblHeader")
            repeat.set(qn("w:val"), "true")
            trpr.append(repeat)
    set_table_geometry(table, widths)
    doc.add_paragraph().paragraph_format.space_after = Pt(0)


def add_figure(doc, alt, relative_path):
    path = (ROOT / relative_path).resolve()
    figures = (ROOT / "figures").resolve()
    if not path.is_relative_to(figures) or not path.exists():
        raise ValueError(f"Missing or unexpected figure path: {relative_path}")
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.keep_together = True
    p.paragraph_format.space_after = Pt(12)
    import json
    qa = ROOT / "figures_final" / (path.stem + ".qa.json")
    width_mm = json.loads(qa.read_text())["width_mm"] if qa.exists() else 165.1
    if width_mm > 165.1:
        p.paragraph_format.left_indent = Inches(-.1)
        p.paragraph_format.right_indent = Inches(-.1)
    shape = p.add_run().add_picture(str(path), width=Inches(width_mm / 25.4))
    shape._inline.docPr.set("descr", alt)


def build(source, target):
    doc = Document()
    section = doc.sections[0]
    section.page_width, section.page_height = Inches(8.5), Inches(11)
    section.top_margin = section.bottom_margin = section.left_margin = section.right_margin = Inches(1)
    section.header_distance = section.footer_distance = Inches(0.492)
    styles = doc.styles
    set_style(styles["Normal"], 12, after=0)
    styles["Normal"].paragraph_format.alignment = WD_ALIGN_PARAGRAPH.LEFT
    title_style = styles.add_style("BMC Manuscript Title", WD_STYLE_TYPE.PARAGRAPH)
    title_style.base_style = styles["Normal"]
    set_style(title_style, 14, bold=True, color=BLACK, after=12)
    set_style(styles["Heading 1"], 12, bold=True, color=BLACK, before=12, after=0)
    set_style(styles["Heading 2"], 12, bold=True, color=BLACK, before=12, after=0)
    set_style(styles["Heading 3"], 12, bold=True, color=BLACK, before=12, after=0)
    set_style(styles["List Bullet"], 12, after=0)
    set_style(styles["List Number"], 12, after=0)
    # BMC requests continuous line numbers and page numbers for manuscript review.
    sectpr = section._sectPr
    line_numbers = sectpr.find(qn("w:lnNumType"))
    if line_numbers is None:
        line_numbers = OxmlElement("w:lnNumType")
        sectpr.append(line_numbers)
    line_numbers.set(qn("w:countBy"), "1")
    line_numbers.set(qn("w:restart"), "continuous")
    line_numbers.set(qn("w:distance"), "360")
    footer = section.footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = footer.add_run()
    run.font.name = "Times New Roman"
    run.font.size = Pt(10)
    field = OxmlElement("w:fldSimple")
    field.set(qn("w:instr"), "PAGE")
    footer._p.append(field)
    num_id = add_numbering(doc)
    lines = source.read_text(encoding="utf-8").splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line:
            i += 1
            continue
        if line.startswith("|"):
            table_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                table_lines.append(lines[i])
                i += 1
            add_table(doc, table_lines)
            continue
        figure = re.fullmatch(r"!\[([^\]]+)\]\((figures/[^)]+\.png)\)", line)
        if figure:
            add_figure(doc, figure.group(1), figure.group(2))
            i += 1
            continue
        heading = re.match(r"^(#{1,4})\s+(.+)$", line)
        if heading:
            depth = len(heading.group(1))
            style = "BMC Manuscript Title" if depth == 1 and i == 0 else f"Heading {min(depth - 1, 3)}"
            # H2 in Markdown is the manuscript's major section.
            if style == "Heading 0":
                style = "Heading 1"
            p = doc.add_paragraph(style=style)
            inline(p, heading.group(2))
            p.paragraph_format.keep_with_next = True
            i += 1
            continue
        bullet = re.match(r"^[-*]\s+(.+)$", line)
        numbered = re.match(r"^\d+\.\s+(.+)$", line)
        if bullet or numbered:
            p = doc.add_paragraph(style="List Bullet" if bullet else "List Number")
            if numbered:
                if re.match(r"^1\.\s", line):
                    num_id = add_numbering(doc)
                number_paragraph(p, num_id)
            inline(p, (bullet or numbered).group(1))
            i += 1
            continue
        body = [line.removesuffix("\\")]
        i += 1
        while i < len(lines) and lines[i].strip() and not re.match(r"^(#|\||[-*] |\d+\. )", lines[i].strip()):
            body.append("\n" if lines[i - 1].endswith(("  ", "\\")) else " ")
            body.append(lines[i].strip().removesuffix("\\"))
            i += 1
        p = doc.add_paragraph()
        inline(p, "".join(body))
        if line.startswith("**Figure "):
            p.paragraph_format.keep_with_next = True
        elif line.startswith("**Table "):
            next_line = next((v.strip() for v in lines[i:] if v.strip()), "")
            p.paragraph_format.keep_with_next = next_line.startswith("|")
            p.paragraph_format.keep_together = True
        if body[0].startswith("[REQUIRED"):
            p.paragraph_format.keep_together = True
    # The author requested any discussion of exploratory alternative model
    # selection to appear in red in review Word files. The published wording
    # remains in the Markdown source and must not be mistaken for confirmation.
    for p in doc.paragraphs:
        if any(phrase in p.text for phrase in (
            "The 226-input architecture was selected after exploratory",
            "CardioQueue was selected after inspection",
            "The 226-input architecture was selected after exploratory evaluation",
        )):
            for run in p.runs:
                run.font.color.rgb = EDITORIAL_RED
    doc.core_properties.title = lines[0].removeprefix("# ")
    doc.core_properties.author = ""
    doc.save(target)
    return len(doc.paragraphs), len(doc.tables)


if __name__ == "__main__":
    for md, docx in PAIRS:
        source, target = ROOT / md, ROOT / docx
        paragraphs, tables = build(source, target)
        print(f"{target.name}: {paragraphs} paragraphs, {tables} tables")
