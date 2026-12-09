# accept_changes.py — write a clean copy of a tracked-changes docx (all revisions accepted). Run from the repository root.
# Usage: python3 tools/accept_changes.py IN.docx OUT.docx
# Written 2026-12-09 because Word's AppleScript "accept all revisions" timed out and crashed Word on the full manuscript.
# Handles what tools/track_changes.py writes: w:ins / w:del around runs, deleted paragraph marks (whole paragraphs),
# and inserted / deleted table rows. A deleted mark on a paragraph that still has text is just unmarked (track_changes.py never writes one).
import re, sys, zipfile, shutil

src, out = sys.argv[1], sys.argv[2]


DEL_RUNS = re.compile(r'<w:del\b[^>]*[^/]>.*?</w:del>', re.S)        # wrapped deletions (not self-closing marks)
INS_RUNS = re.compile(r'<w:ins\b[^>]*[^/]>(.*?)</w:ins>', re.S)
MARK = lambda kind: re.compile(r'(<w:pPr>(?:(?!</w:pPr>).)*?<w:rPr>(?:(?!</w:rPr>).)*?)<w:' + kind + r'\b[^>]*/>', re.S)


def accept(x):
    # rows: drop deleted rows, unmark inserted rows
    x = re.sub(r'<w:tr\b(?:(?!</w:tr>).)*?<w:trPr>(?:(?!</w:trPr>).)*?<w:del\b[^>]*/>.*?</w:tr>', '', x, flags=re.S)
    x = re.sub(r'(<w:trPr>(?:(?!</w:trPr>).)*?)<w:ins\b[^>]*/>', r'\1', x, flags=re.S)
    x = x.replace('<w:trPr></w:trPr>', '')
    # tables left with no rows
    x = re.sub(r'<w:tbl>(?:(?!<w:tr\b)(?!</w:tbl>).)*</w:tbl>', '', x, flags=re.S)

    def para(m):
        p = DEL_RUNS.sub('', m.group(0))
        p = INS_RUNS.sub(r'\1', p)
        p = MARK("ins").sub(r'\1', p)
        if MARK("del").search(p):                     # paragraph mark deleted
            if not re.search(r'<w:t[ >]|<w:drawing>', p):
                return ''                             # whole paragraph deleted
            p = MARK("del").sub(r'\1', p)
        return p
    # paragraphs (incl. those in table cells); drawings sit inside runs, so no nested w:p
    x = re.sub(r'<w:p\b[^>]*>(?:(?!</w:p>).)*?</w:p>', para, x, flags=re.S)
    return x


tmp = out + ".tmp"
with zipfile.ZipFile(src) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
    for it in zin.infolist():
        b = zin.read(it.filename)
        if it.filename == "word/document.xml":
            s = accept(b.decode("utf-8"))
            assert "<w:ins " not in s and "<w:del " not in s and "<w:delText" not in s, "revisions left"
            b = s.encode("utf-8")
        zout.writestr(it, b)
shutil.move(tmp, out)
print("clean copy ->", out)
