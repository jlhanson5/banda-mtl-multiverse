# track_changes.py — write revisions into the manuscript docx as Word tracked changes (w:ins / w:del).
# Jamie, 2026-12-07 interview: "Tracked changes (Recommended)", author "Jamie Hanson (Recommended)".
# Used by the authors' manuscript edit scripts (not in this repository). The docx is a Google Docs export:
# no paragraph styles, headings by direct formatting, blank paragraphs as spacers.
#
# Text markup accepted in new text: *italic*, **bold**. Everything else is literal.
import re, zipfile, shutil, difflib, html

AUTHOR = "Jamie Hanson"
DATE = "2026-12-08T00:00:00Z"
BODY_PPR = '<w:pPr><w:spacing w:line="480" w:lineRule="auto"/>{mark}</w:pPr>'
PLAIN = '<w:rtl w:val="0"/>'
_id = [9000]


def nid():
    _id[0] += 1
    return _id[0]


def attrs():
    return f'w:id="{nid()}" w:author="{AUTHOR}" w:date="{DATE}"'


def esc(t):
    return html.escape(t, quote=False)


# ---------------------------------------------------------------- parsing
BLOCK = re.compile(r'<w:(p|tbl)\b[^>]*?(?:/>|>.*?</w:\1>)', re.S)
RUN = re.compile(r'<w:r\b[^>]*>(.*?)</w:r>', re.S)


class Doc:
    def __init__(self, path):
        self.path = path
        self.z = zipfile.ZipFile(path)
        self.xml = self.z.read("word/document.xml").decode("utf-8")
        start = self.xml.index("<w:body>") + len("<w:body>")
        end = self.xml.rindex("<w:sectPr")
        self.head, self.tail = self.xml[:start], self.xml[end:]
        self.blocks = [m.group(0) for m in BLOCK.finditer(self.xml[start:end])]
        assert "".join(self.blocks) == self.xml[start:end], "unparsed content between blocks"
        self.after = {i: [] for i in range(len(self.blocks))}    # inserted blocks after index i
        self.before = {i: [] for i in range(len(self.blocks))}
        self.rels = self.z.read("word/_rels/document.xml.rels").decode("utf-8")
        self.media = {}                                   # zip name -> bytes, for inserted images

    def text(self, i):
        return "".join(html.unescape(t) for t in re.findall(r'<w:t[^>]*>([^<]*)</w:t>', self.blocks[i]))

    def expect(self, i, startswith):
        t = self.text(i)
        assert t.startswith(startswith), f"block {i} starts {t[:60]!r}, expected {startswith!r}"

    # ------------------------------------------------------------ edits
    def replace(self, i, new, min_ratio=0.35):
        """Word-level tracked diff of paragraph i against new text (keeps the paragraph's pPr)."""
        p = self.blocks[i]
        ppr = re.search(r'<w:pPr>.*?</w:pPr>', p, re.S)
        ppr = ppr.group(0) if ppr else ""
        old = old_tokens(p)
        newt = new_tokens(new)
        a = [t for t, _ in old]; b = [t for t, _ in newt]
        sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
        out = []
        if sm.ratio() < min_ratio:                       # mostly rewritten: delete all, insert all
            out.append(dele(old)); out.append(ins(newt))
        else:
            for op, a0, a1, b0, b1 in sm.get_opcodes():
                if op == "equal":
                    out.append(plain(old[a0:a1]))
                else:
                    if a1 > a0: out.append(dele(old[a0:a1]))
                    if b1 > b0: out.append(ins(newt[b0:b1]))
        open_tag = re.match(r'<w:p\b[^>]*>', p).group(0)
        self.blocks[i] = open_tag + ppr + "".join(out) + "</w:p>"

    def delete(self, i):
        """Tracked deletion of a paragraph (incl. its mark) or a whole table."""
        b = self.blocks[i]
        if b.startswith("<w:tbl"):
            def tr(m):
                row = m.group(0)
                row = re.sub(r'<w:r\b[^>]*>.*?</w:r>', lambda r: del_run(r.group(0)), row, flags=re.S)
                if "<w:trPr>" in row:
                    row = row.replace("<w:trPr>", f"<w:trPr><w:del {attrs()}/>", 1)
                else:
                    row = re.sub(r'(<w:tr\b[^>]*>)', rf'\1<w:trPr><w:del {attrs()}/></w:trPr>', row, count=1)
                return row
            self.blocks[i] = re.sub(r'<w:tr\b.*?</w:tr>', tr, b, flags=re.S)
            return
        b = re.sub(r'<w:r\b[^>]*>.*?</w:r>', lambda r: del_run(r.group(0)), b, flags=re.S)
        b = mark_para(b, "del")
        self.blocks[i] = b

    def insert_after(self, i, paras):
        """Insert paragraphs after block i. Each item: str (body text; "" = blank spacer) or raw XML (starts with '<')."""
        for x in paras:
            self.after[i].append(x if x.startswith("<") else new_para(x))

    def image(self, png, width_in=6.5):
        """Register a PNG; return an inline drawing run (wrapped as an insertion)."""
        import struct
        data = open(png, "rb").read()
        w, h = struct.unpack(">II", data[16:24])
        n = 1
        while f"word/media/rev_image{n}.png" in self.media or f"word/media/rev_image{n}.png" in self.z.namelist():
            n += 1
        name = f"rev_image{n}.png"; self.media["word/media/" + name] = data
        rid = f"rIdRev{n}"
        self.rels = self.rels.replace("</Relationships>", f'<Relationship Id="{rid}" '
            'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" '
            f'Target="media/{name}"/></Relationships>')
        cx = int(width_in * 914400); cy = int(cx * h / w); pid = 5000 + n
        drawing = (f'<w:drawing><wp:inline distB="114300" distT="114300" distL="114300" distR="114300"><wp:extent cx="{cx}" cy="{cy}"/>'
            f'<wp:effectExtent b="0" l="0" r="0" t="0"/><wp:docPr id="{pid}" name="{name}"/><a:graphic>'
            '<a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/picture"><pic:pic><pic:nvPicPr>'
            f'<pic:cNvPr id="0" name="{name}"/><pic:cNvPicPr preferRelativeResize="0"/></pic:nvPicPr><pic:blipFill>'
            f'<a:blip r:embed="{rid}"/><a:srcRect b="0" l="0" r="0" t="0"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
            f'<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm><a:prstGeom prst="rect"/><a:ln/></pic:spPr>'
            '</pic:pic></a:graphicData></a:graphic></wp:inline></w:drawing>')
        return f'<w:ins {attrs()}><w:r>{drawing}</w:r></w:ins>'

    def figure(self, title, png, caption, width_in=6.5):
        """Title (italic), image, caption (italic) as inserted paragraphs, as in the submitted file."""
        ital = '<w:i w:val="1"/><w:iCs w:val="1"/>' + PLAIN
        def para(inner):
            mark = f'<w:rPr><w:ins {attrs()}/></w:rPr>'
            return f'<w:p>{BODY_PPR.format(mark=mark)}{inner}</w:p>'
        t = lambda x: ins([(x, ital)])
        return [para(t(title)), para(self.image(png, width_in)), para(t(caption))]

    def save(self, out):
        blocks = []
        for i, b in enumerate(self.blocks):
            blocks += self.before[i] + [b] + self.after[i]
        xml = self.head + "".join(blocks) + self.tail
        tmp = out + ".tmp"
        with zipfile.ZipFile(self.path) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zo:
            for it in zin.infolist():
                data = xml.encode("utf-8") if it.filename == "word/document.xml" else zin.read(it.filename)
                if it.filename == "word/_rels/document.xml.rels":
                    data = self.rels.encode("utf-8")
                zo.writestr(it, data)
            for name, data in self.media.items():
                zo.writestr(name, data)
        shutil.move(tmp, out)


# ---------------------------------------------------------------- runs and tokens
TOK = re.compile(r'\s+|[\w\u00b2\u00b3.\u2212-]+|[^\w\s]', re.U)


def old_tokens(p):
    """(token, rPr) pairs from a paragraph's runs."""
    out = []
    for m in re.finditer(r'<w:r\b[^>]*>(.*?)</w:r>', p, re.S):
        body = m.group(1)
        rpr = re.search(r'<w:rPr>(.*?)</w:rPr>', body, re.S)
        rpr = rpr.group(1) if rpr else ""
        for t in re.findall(r'<w:t[^>]*>([^<]*)</w:t>', body):
            for tok in TOK.findall(html.unescape(t)):
                out.append((tok, rpr))
    return out


def new_tokens(s):
    out = []
    for seg in re.split(r'(\*\*[^*]+\*\*|\*[^*]+\*)', s):
        if not seg:
            continue
        rpr = PLAIN
        if seg.startswith("**"):
            seg, rpr = seg[2:-2], '<w:b w:val="1"/><w:bCs w:val="1"/>' + PLAIN
        elif seg.startswith("*"):
            seg, rpr = seg[1:-1], '<w:i w:val="1"/><w:iCs w:val="1"/>' + PLAIN
        out += [(tok, rpr) for tok in TOK.findall(seg)]
    return out


def runs(toks, deleted=False):
    out, cur, buf = [], None, ""
    tag = "w:delText" if deleted else "w:t"
    for t, r in toks + [(None, None)]:
        if r != cur and buf:
            out.append(f'<w:r><w:rPr>{cur}</w:rPr><{tag} xml:space="preserve">{esc(buf)}</{tag}></w:r>')
            buf = ""
        if t is None:
            break
        cur = r; buf += t
    return "".join(out)


def plain(toks): return runs(toks)
def ins(toks): return f'<w:ins {attrs()}>{runs(toks)}</w:ins>' if toks else ""
def dele(toks): return f'<w:del {attrs()}>{runs(toks, True)}</w:del>' if toks else ""


def del_run(r):
    r2 = re.sub(r'<w:t(\b[^>]*)>', r'<w:delText\1>', r).replace("</w:t>", "</w:delText>")
    return f'<w:del {attrs()}>{r2}</w:del>'


def mark_para(p, kind):
    m = f'<w:{kind} {attrs()}/>'
    if re.search(r'<w:pPr>.*?<w:rPr/>.*?</w:pPr>', p, re.S):
        return re.sub(r'(<w:pPr>.*?)<w:rPr/>', rf'\1<w:rPr>{m}</w:rPr>', p, count=1, flags=re.S)
    if re.search(r'<w:pPr>.*?<w:rPr>', p, re.S):
        return re.sub(r'(<w:pPr>.*?<w:rPr>)', rf'\1{m}', p, count=1, flags=re.S)
    if "<w:pPr>" in p:
        return p.replace("</w:pPr>", f"<w:rPr>{m}</w:rPr></w:pPr>", 1)
    return re.sub(r'(<w:p\b[^>]*>)', rf'\1<w:pPr><w:rPr>{m}</w:rPr></w:pPr>', p, count=1)


def new_para(text, ppr_extra=""):
    mark = f'{ppr_extra}<w:rPr><w:ins {attrs()}/></w:rPr>'
    body = ins(new_tokens(text)) if text else ""
    return f'<w:p>{BODY_PPR.format(mark=mark)}{body}</w:p>'


def heading(text):
    """Italic underlined subheading, as in the submitted file."""
    r = '<w:i w:val="1"/><w:iCs w:val="1"/><w:u w:val="single"/>' + PLAIN
    mark = f'<w:rPr><w:ins {attrs()}/></w:rPr>'
    return (f'<w:p>{BODY_PPR.format(mark=mark)}<w:ins {attrs()}><w:r><w:rPr>{r}</w:rPr>'
            f'<w:t xml:space="preserve">{esc(text)}</w:t></w:r></w:ins></w:p>')


def ins_table(tbl_xml):
    """Mark every row and run of a table (e.g. from pandoc) as inserted."""
    def tr(m):
        row = m.group(0)
        row = re.sub(r'(<w:r\b[^>]*>.*?</w:r>)', lambda r: f'<w:ins {attrs()}>{r.group(1)}</w:ins>', row, flags=re.S)
        row = re.sub(r'(<w:tr\b[^>]*>)', rf'\1<w:trPr><w:ins {attrs()}/></w:trPr>', row, count=1) \
            if "<w:trPr>" not in row else row.replace("<w:trPr>", f"<w:trPr><w:ins {attrs()}/>", 1)
        return row
    return re.sub(r'<w:tr\b.*?</w:tr>', tr, tbl_xml, flags=re.S)


def table_from_md(md, sz=18):
    """Pipe-table markdown -> inserted Word table (pandoc), no table style, top/bottom rules, sz half-points."""
    import subprocess, io
    x = subprocess.run(["pandoc", "-f", "markdown", "-t", "docx", "-o", "/dev/stdout"], input=md.encode(),
                       capture_output=True, check=True).stdout
    tx = zipfile.ZipFile(io.BytesIO(x)).read("word/document.xml").decode()
    tbl = re.search(r"<w:tbl>.*</w:tbl>", tx, re.S).group(0)
    tbl = re.sub(r'<w:tblStyle w:val="[^"]*" ?/>', "", tbl)
    tbl = tbl.replace("<w:tblPr>", '<w:tblPr><w:tblBorders><w:top w:val="single" w:sz="8" w:space="0" w:color="000000"/>'
                      '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="000000"/></w:tblBorders>', 1)
    s = f'<w:sz w:val="{sz}"/><w:szCs w:val="{sz}"/>'
    tbl = re.sub(r"<w:r>(<w:rPr>)?", lambda m: f'<w:r><w:rPr>{s}' if m.group(1) else f'<w:r><w:rPr>{s}</w:rPr>', tbl)
    return ins_table(tbl)
