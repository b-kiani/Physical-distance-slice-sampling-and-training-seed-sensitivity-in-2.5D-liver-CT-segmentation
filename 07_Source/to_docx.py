"""pandoc conversion + Word post-processing for the Scientific Reports manuscript."""
import subprocess, re, copy, sys
from pathlib import Path
from docx import Document
from docx.shared import Pt, RGBColor, Inches, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING, WD_COLOR_INDEX
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

B = Path("/home/claude/stage2/build")
FONT = "Times New Roman"


def make_reference():
    ref = B / "reference.docx"
    subprocess.run(["pandoc", "-o", str(ref), "--print-default-data-file", "reference.docx"], check=True)
    d = Document(ref)
    st = d.styles

    def setf(name, size=None, bold=None, italic=None, color=True, before=None, after=None, spacing=None, align=None, keep=None):
        s = next((x for x in st if (x.name or "").lower() == name.lower() or x.style_id.lower() == name.replace(" ", "").lower()), None)
        if s is None:
            print("style not found", name); return
        r = s.font; r.name = FONT
        rpr = s.element.get_or_add_rPr(); rf = rpr.find(qn("w:rFonts"))
        if rf is None:
            rf = OxmlElement("w:rFonts"); rpr.append(rf)
        for a in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
            rf.set(qn(a), FONT)
        for a in ("w:asciiTheme", "w:hAnsiTheme", "w:cstheme", "w:eastAsiaTheme"):
            if rf.get(qn(a)) is not None:
                del rf.attrib[qn(a)]
        if size: r.size = Pt(size)
        if bold is not None: r.bold = bold
        if italic is not None: r.italic = italic
        if color: r.color.rgb = RGBColor(0, 0, 0)
        if not hasattr(s, "paragraph_format"):
            return
        pf = s.paragraph_format
        if before is not None: pf.space_before = Pt(before)
        if after is not None: pf.space_after = Pt(after)
        if spacing is not None: pf.line_spacing = spacing
        if align is not None: pf.alignment = align
        if keep is not None: pf.keep_with_next = keep

    for n in ("Normal", "Body Text", "First Paragraph", "Compact"):
        setf(n, 12, spacing=1.5, after=6, before=0, align=WD_ALIGN_PARAGRAPH.LEFT)
    setf("Compact", 9, spacing=1.0, after=0)
    setf("Title", 16, bold=True, before=0, after=12, spacing=1.15, align=WD_ALIGN_PARAGRAPH.LEFT)
    setf("Heading 1", 14, bold=True, before=18, after=6, spacing=1.15, keep=True)
    setf("Heading 2", 12, bold=True, italic=False, before=12, after=4, spacing=1.15, keep=True)
    setf("Table Caption", 11, bold=True, before=12, after=4, spacing=1.15, keep=True)
    setf("Image Caption", 10, spacing=1.0)
    setf("Hyperlink", None, color=False)
    for n in ("Title", "Heading 1", "Heading 2", "Heading 3"):
        try:
            sty = next((x for x in st if x.style_id == n.replace(" ", "")), None)
            if sty is None: continue
            c = sty.element.get_or_add_rPr().find(qn("w:color"))
            if c is not None:
                for a in ("w:themeColor", "w:themeShade", "w:themeTint"):
                    if c.get(qn(a)) is not None: del c.attrib[qn(a)]
                c.set(qn("w:val"), "000000")
        except KeyError:
            pass
    bt = next((x for x in st if x.style_id in ("BlockText",)), None)
    if bt is not None:
        bt.font.size = Pt(10); bt.font.name = FONT
        pf = bt.paragraph_format; pf.left_indent = Inches(0.15); pf.right_indent = Inches(0.15); pf.space_after = Pt(2); pf.space_before = Pt(2); pf.line_spacing = 1.15
        ppr = bt.element.get_or_add_pPr()
        for old in ppr.findall(qn("w:pBdr")) + ppr.findall(qn("w:shd")): ppr.remove(old)
        bdr = OxmlElement("w:pBdr")
        for edge in ("top", "left", "bottom", "right"):
            e = OxmlElement(f"w:{edge}"); e.set(qn("w:val"), "single"); e.set(qn("w:sz"), "6"); e.set(qn("w:space"), "4"); e.set(qn("w:color"), "4F63A0"); bdr.append(e)
        shd = OxmlElement("w:shd"); shd.set(qn("w:val"), "clear"); shd.set(qn("w:color"), "auto"); shd.set(qn("w:fill"), "F3F5F9")
        # schema order inside pPr: ... pBdr, shd, tabs, ..., spacing, ind, ..., jc
        anchor = None
        for tag in ("w:tabs", "w:suppressAutoHyphens", "w:spacing", "w:ind", "w:jc", "w:outlineLvl", "w:rPr"):
            anchor = ppr.find(qn(tag))
            if anchor is not None: break
        if anchor is not None: anchor.addprevious(bdr); bdr.addnext(shd)
        else: ppr.append(bdr); ppr.append(shd)
    sec = d.sections[0]
    sec.page_width, sec.page_height = Inches(8.27), Inches(11.69)
    for m in ("left_margin", "right_margin"): setattr(sec, m, Inches(1))
    sec.top_margin = sec.bottom_margin = Inches(1)
    d.save(ref)
    return ref


def page_number_footer(sec):
    p = sec.footer.paragraphs[0] if sec.footer.paragraphs else sec.footer.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    add_suppress(p._p.get_or_add_pPr())
    for t, txt in (("begin", None), (None, "PAGE"), ("end", None)):
        r = p.add_run(); r.font.name = FONT; r.font.size = Pt(10)
        if t:
            fc = OxmlElement("w:fldChar"); fc.set(qn("w:fldCharType"), t); r._r.append(fc)
        else:
            it = OxmlElement("w:instrText"); it.set(qn("xml:space"), "preserve"); it.text = txt; r._r.append(it)


PPR_ORDER = ["pStyle","keepNext","keepLines","pageBreakBefore","framePr","widowControl","numPr","suppressLineNumbers"]


def add_suppress(ppr):
    """Insert w:suppressLineNumbers at its schema position inside a pPr."""
    if ppr.find(qn("w:suppressLineNumbers")) is not None:
        return
    el = OxmlElement("w:suppressLineNumbers")
    prev = None
    for child in ppr:
        tag = child.tag.split("}")[1]
        if tag in PPR_ORDER[:-1]:
            prev = child
    if prev is not None:
        prev.addnext(el)
    else:
        ppr.insert(0, el)


def split_runs(p, marker):
    """Split runs so that each author-action marker starts a run and each closing bracket ends one."""
    for r in list(p.runs):
        t = r.text
        if marker not in t and "]" not in t:
            continue
        pieces = re.split(r"(\[AUTHOR TO COMPLETE|\])", t)
        merged, buf = [], ""
        for x in pieces:
            if x == "[AUTHOR TO COMPLETE":
                if buf: merged.append(buf)
                buf = x
            elif x == "]":
                buf += x; merged.append(buf); buf = ""
            else:
                buf += x
        if buf: merged.append(buf)
        if len(merged) <= 1:
            continue
        r.text = merged[0]
        prev = r._r
        for m in merged[1:]:
            new = copy.deepcopy(r._r)
            for tnode in new.findall(qn("w:t")):
                new.remove(tnode)
            tn = OxmlElement("w:t"); tn.set(qn("xml:space"), "preserve"); tn.text = m; new.append(tn)
            prev.addnext(new); prev = new


def postprocess(path):
    d = Document(path)
    sec = d.sections[0]
    sp = sec._sectPr
    ln = OxmlElement("w:lnNumType"); ln.set(qn("w:countBy"), "1"); ln.set(qn("w:restart"), "continuous"); ln.set(qn("w:distance"), "283")
    # schema order: lnNumType comes after pgMar/paperSrc; insert before pgNumType/cols if present
    anchor = sp.find(qn("w:cols"))
    if anchor is None: anchor = sp.find(qn("w:docGrid"))
    if anchor is not None: anchor.addprevious(ln)
    else: sp.append(ln)
    pm = sp.find(qn("w:pgMar"))
    for a, v in (("w:header", "708"), ("w:footer", "708"), ("w:gutter", "0")):
        if pm.get(qn(a)) is None: pm.set(qn(a), v)
    page_number_footer(sec)
    n_eq = n_aa = 0
    for p in d.paragraphs:
        txt = p.text
        if "EQNMARK" in txt:
            n_eq += 1
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            for r in p.runs:
                if "EQNMARK" in r.text: r.text = r.text.replace("EQNMARK", "").lstrip()
                if "EQNNUM" in r.text: r.text = re.sub(r"EQNNUM\((\d+)\)", r"  (\1)", r.text)
        if "[AUTHOR TO COMPLETE" in txt:
            split_runs(p, "[AUTHOR TO COMPLETE")
            inside = False
            for r in p.runs:
                if r.text.startswith("[AUTHOR TO COMPLETE"): inside = True
                if inside:
                    r.font.color.rgb = RGBColor(0xC0, 0, 0); r.font.highlight_color = WD_COLOR_INDEX.YELLOW; n_aa += 1
                if inside and r.text.rstrip().endswith("]"): inside = False
        # keep figure labels with their images
        if re.fullmatch(r"Figure \d", txt.strip()):
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.page_break_before = True
    # tables: full width, proportional column widths
    from docx.shared import Twips
    for ti, t in enumerate(d.tables):
        tblPr = t._tbl.tblPr
        w = tblPr.find(qn("w:tblW"))
        if w is None: w = OxmlElement("w:tblW"); tblPr.append(w)
        w.set(qn("w:type"), "pct"); w.set(qn("w:w"), "5000")
        lay = OxmlElement("w:tblLayout"); lay.set(qn("w:type"), "fixed"); tblPr.append(lay)
        ncol = len(t.columns); total = 9026  # A4 text width in twips at 1-inch margins
        first = 0.17 if ncol > 6 else 0.34
        widths = [int(total * first)] + [int(total * (1 - first) / (ncol - 1))] * (ncol - 1)
        grid = t._tbl.tblGrid
        for gc, wv in zip(grid.findall(qn("w:gridCol")), widths): gc.set(qn("w:w"), str(wv))
        for row in t.rows:
            for c, wv in zip(row.cells, widths):
                c.width = Twips(wv)
    # tables: borders + small font + header bold + no line numbers inside tables
    for t in d.tables:
        tblPr = t._tbl.tblPr
        b = OxmlElement("w:tblBorders")
        for edge in ("top", "bottom", "insideH"):
            e = OxmlElement(f"w:{edge}"); e.set(qn("w:val"), "single"); e.set(qn("w:sz"), "4"); e.set(qn("w:color"), "000000"); b.append(e)
        old = tblPr.find(qn("w:tblBorders"))
        if old is not None: tblPr.remove(old)
        tblPr.append(b)
        for i, row in enumerate(t.rows):
            for c in row.cells:
                for p in c.paragraphs:
                    add_suppress(p._p.get_or_add_pPr())
                    for r in p.runs:
                        r.font.size = Pt(8)
                        if i == 0: r.font.bold = True
    order = ["tblStyle","tblpPr","tblOverlap","bidiVisual","tblStyleRowBandSize","tblStyleColBandSize","tblW","jc","tblCellSpacing","tblInd","tblBorders","shd","tblLayout","tblCellMar","tblLook","tblCaption","tblDescription"]
    for t in d.tables:
        tp = t._tbl.tblPr; kids = list(tp)
        for k in kids: tp.remove(k)
        kids.sort(key=lambda e: order.index(e.tag.split("}")[1]) if e.tag.split("}")[1] in order else 99)
        for k in kids: tp.append(k)
    for para in list(d.paragraphs):
        if para.style.name == "Block Text" and para.text.startswith(("Algorithm 2.", "Algorithm 3.")):
            gap = OxmlElement("w:p"); gpr = OxmlElement("w:pPr"); gsp = OxmlElement("w:spacing"); gsp.set(qn("w:before"), "0"); gsp.set(qn("w:after"), "0"); gsp.set(qn("w:line"), "120"); gsp.set(qn("w:lineRule"), "exact")
            gpr.append(OxmlElement("w:suppressLineNumbers")); gpr.append(gsp); gap.append(gpr); para._p.addprevious(gap)
    d.save(path)
    print("equations:", n_eq, "author-action runs:", n_aa, "tables:", len(d.tables))


if __name__ == "__main__":
    ref = make_reference()
    out = B / "Manuscript_SciRep.docx"
    subprocess.run(["pandoc", str(B / "manuscript_resolved.tex"), "-f", "latex", "-t", "docx", "--reference-doc", str(ref), "-o", str(out)], check=True)
    postprocess(out)
