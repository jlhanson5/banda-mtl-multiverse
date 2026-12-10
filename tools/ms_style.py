# ms_style.py — give the pandoc-built supplement the main manuscript's formatting.
# Jamie, 2026-12-10: "Make the supplement's formatting the same, as the main manuscript".
# Manuscript (read from its docx): Arial 11 pt, black, double-spaced body with a blank line between paragraphs;
# section headings bold, capitals, centred; subheadings italic and underlined; table titles plain; figure titles and
# captions italic; tables 9 pt, single-ish spacing (1.15), top and bottom rules only; page number top right,
# none on the first page; 1-inch margins.
import re

ARIAL = '<w:rFonts w:ascii="Arial" w:eastAsia="Arial" w:hAnsi="Arial" w:cs="Arial" />'
BODY_SP = '<w:spacing w:before="0" w:after="480" w:line="480" w:lineRule="auto" />'   # blank double line after each paragraph
HEAD_SP = '<w:spacing w:before="0" w:after="0" w:line="480" w:lineRule="auto" />'
CELL_SP = '<w:spacing w:before="0" w:after="0" w:line="276" w:lineRule="auto" />'
TBL_BORDERS = ('<w:tblBorders><w:top w:val="single" w:sz="8" w:space="0" w:color="000000" />'
               '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="000000" /></w:tblBorders>')
HEADER_XML = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
              '<w:hdr xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
              '<w:p><w:pPr><w:jc w:val="right" /></w:pPr><w:r><w:fldChar w:fldCharType="begin" /></w:r>'
              '<w:r><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r><w:r><w:fldChar w:fldCharType="separate" /></w:r>'
              '<w:r><w:t>1</w:t></w:r><w:r><w:fldChar w:fldCharType="end" /></w:r></w:p></w:hdr>')
HDR_ID = "rIdMsHeader1"


def _set_style(x, sid, ppr, rpr):
    m = re.search(r'(<w:style [^>]*w:styleId="' + sid + r'"[^>]*>)(.*?)(</w:style>)', x, re.S)
    if not m:
        return x
    body = re.sub(r"<w:pPr>.*?</w:pPr>|<w:pPr\s*/>|<w:rPr>.*?</w:rPr>|<w:rPr\s*/>", "", m.group(2), flags=re.S)
    return x[:m.start(2)] + body + f"<w:pPr>{ppr}</w:pPr><w:rPr>{rpr}</w:rPr>" + x[m.end(2):]


def styles(x):
    x = re.sub(r"<w:docDefaults>.*?</w:docDefaults>",
               f'<w:docDefaults><w:rPrDefault><w:rPr>{ARIAL}<w:color w:val="000000" /><w:sz w:val="22" /><w:szCs w:val="22" />'
               '<w:lang w:val="en-US" w:eastAsia="zh-CN" w:bidi="ar-SA" /></w:rPr></w:rPrDefault>'
               '<w:pPrDefault><w:pPr><w:spacing w:before="0" w:after="0" /></w:pPr></w:pPrDefault></w:docDefaults>', x, flags=re.S)
    x = re.sub(r"<w:rFonts\b[^>]*/>", ARIAL, x)                     # every style: Arial (no theme or code fonts)
    x = re.sub(r"<w:color\b[^>]*/>", "", x)                         # black text everywhere, links included
    x = re.sub(r"<w:(sz|szCs)\b[^>]*/>", "", x)                     # 11 pt everywhere; tables set 9 pt on their runs
    x = _set_style(x, "BodyText", BODY_SP, "")
    x = _set_style(x, "FirstParagraph", BODY_SP, "")
    x = _set_style(x, "Compact", CELL_SP, "")
    x = _set_style(x, "Heading1", f'<w:keepNext /><w:keepLines />{HEAD_SP}<w:jc w:val="center" /><w:outlineLvl w:val="0" />',
                   '<w:b /><w:bCs /><w:caps />')
    x = _set_style(x, "Heading2", f'<w:keepNext /><w:keepLines />{HEAD_SP}<w:outlineLvl w:val="1" />',
                   '<w:i /><w:iCs /><w:u w:val="single" />')
    return x


def _add_rpr(p, props):
    p = re.sub(r"<w:r>(?!<w:rPr>)", f"<w:r><w:rPr>{props}</w:rPr>", p)
    return re.sub(r"<w:r><w:rPr>", f"<w:r><w:rPr>{props}", p)


def document(s):
    # tables: no table style; top and bottom rules only, as in Table 1
    s = re.sub(r'<w:tblStyle w:val="[^"]*" ?/>', "", s)
    s = re.sub(r"<w:tblBorders>.*?</w:tblBorders>", "", s, flags=re.S)
    s = s.replace("<w:tblPr>", "<w:tblPr>" + TBL_BORDERS)
    # table titles plain; figure titles italic, not underlined; the caption under each figure title italic
    def heading(m):
        p = m.group(0)
        txt = "".join(re.findall(r"<w:t[^>]*>([^<]*)</w:t>", p))
        if re.match(r"Table S\d+\.", txt):
            return _add_rpr(p, '<w:i w:val="0" /><w:iCs w:val="0" /><w:u w:val="none" />')
        if re.match(r"Figure S\d+\.", txt):
            return _add_rpr(p, '<w:u w:val="none" />')
        return p
    s = re.sub(r"<w:p>(?:(?!</w:p>).)*?Heading2.*?</w:p>", heading, s, flags=re.S)
    s = re.sub(r'(<w:p>(?:(?!</w:p>).)*?Heading2(?:(?!</w:p>).)*?Figure S\d+\..*?</w:p>)(<w:p>(?:(?!</w:p>).)*?</w:p>)',
               lambda m: m.group(1) + (_add_rpr(m.group(2), "<w:i /><w:iCs />") if "<w:drawing>" not in m.group(2) else m.group(2)),
               s, flags=re.S)
    # page number top right on every page but the first
    secs = list(re.finditer(r"<w:sectPr>", s))
    assert secs, "no sections"
    s = s.replace("<w:sectPr>", f'<w:sectPr><w:headerReference w:type="default" r:id="{HDR_ID}" />')
    first = re.search(r"<w:sectPr>.*?</w:sectPr>", s, re.S)
    s = s[:first.start()] + re.sub(r"(<w:pgMar [^>]*/>)", r"\1<w:titlePg />", first.group(0), count=1) + s[first.end():]
    return s


def package(files):
    """files: dict name -> bytes for the whole docx; adds the header part, its relationship and content type."""
    files["word/header1.xml"] = HEADER_XML.encode("utf-8")
    rels = files["word/_rels/document.xml.rels"].decode("utf-8")
    rels = rels.replace("</Relationships>", f'<Relationship Id="{HDR_ID}" '
                        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/header" Target="header1.xml"/></Relationships>')
    files["word/_rels/document.xml.rels"] = rels.encode("utf-8")
    ct = files["[Content_Types].xml"].decode("utf-8")
    if "/word/header1.xml" not in ct:
        ct = ct.replace("</Types>", '<Override PartName="/word/header1.xml" '
                        'ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.header+xml"/></Types>')
    files["[Content_Types].xml"] = ct.encode("utf-8")
    files["word/styles.xml"] = styles(files["word/styles.xml"].decode("utf-8")).encode("utf-8")
    return files
