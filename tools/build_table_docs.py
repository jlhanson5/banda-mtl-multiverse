# build_table_docs.py — assembles the table review documents from the owner outputs. Run from the repository root.
# Jamie, 2026-12-04: "let's output and then review all the tables", then "Apply all" (landscape Word output).
# Inputs: output/table1.md (13_table1.R), output/main_tables/table2.md and supplement/supplement_tables_revised.md (38_tables.R).
# Writes output/main_tables/tables_main.{md,docx} and all_tables_review.{md,docx}: landscape pages, 9-pt table text, column widths fitted to content. Also sets landscape on 38_tables.R's supplement_tables_revised.docx and table2.docx.
import subprocess, datetime, zipfile, shutil, re

# pandoc 3.14 writes an empty <w:sectPr/>, ignoring a reference doc's page setup, so landscape is set after conversion.
SECT = ('<w:sectPr><w:pgSz w:w="15840" w:h="12240" w:orient="landscape"/>'
        '<w:pgMar w:top="1080" w:right="1080" w:bottom="1080" w:left="1080" w:header="720" w:footer="720" w:gutter="0"/></w:sectPr>')


TEXT_W = 13680          # usable width in twips (11 in page - 2 x 0.75 in margins)
CHAR_W = 100            # approx. twips per character at 9 pt
SZ = '<w:sz w:val="18"/><w:szCs w:val="18"/>'   # 9 pt table text


PAD = 230               # twips of cell margin (left + right) per column


def fit_table(t):
    """Fixed column widths from content length, 9-pt text. Each column gets at least its longest word plus cell
    margins, so no word breaks mid-word; if the table is too wide, only the room above that minimum is shrunk.
    (2026-12-09: padding and the per-word floor added after Word broke "Hippocampus" and "Median" mid-word.)"""
    rows = re.findall(r"<w:tr\b.*?</w:tr>", t, flags=re.S)
    want, floor = [], []
    for k, r in enumerate(rows):
        for j, c in enumerate(re.findall(r"<w:tc>.*?</w:tc>", r, flags=re.S)):
            txt = "".join(re.findall(r"<w:t[^>]*>([^<]*)</w:t>", c))
            word = max((len(w) for w in txt.split()), default=1)
            n = word if k == 0 else len(txt)                  # header wraps at spaces; body cells prefer one line
            n, word = min(max(n, 4), 60) + 1, word + 1
            if j >= len(want):
                want.append(n); floor.append(word)
            else:
                want[j] = max(want[j], n); floor[j] = max(floor[j], word)
    want = [max(a, b) * CHAR_W + PAD for a, b in zip(want, floor)]
    floor = [b * CHAR_W + PAD for b in floor]
    w = want
    if sum(want) > TEXT_W:
        f = max(0.0, (TEXT_W - sum(floor)) / (sum(want) - sum(floor)))
        w = [int(m + (x - m) * f) for x, m in zip(want, floor)]
    grid = "<w:tblGrid>" + "".join(f'<w:gridCol w:w="{x}" />' for x in w) + "</w:tblGrid>"
    t = re.sub(r"<w:tblGrid>.*?</w:tblGrid>", grid, t, flags=re.S)
    t = re.sub(r'<w:tblW [^>]*/>', f'<w:tblW w:type="dxa" w:w="{sum(w)}" /><w:tblLayout w:type="fixed" />', t, count=1)
    t = re.sub(r"<w:r>(?!<w:rPr>)", f"<w:r><w:rPr>{SZ}</w:rPr>", t)
    t = re.sub(r"<w:r><w:rPr>(?!<w:sz)", "<w:r><w:rPr>" + SZ, t)
    return t


def landscape(docx):
    tmp = docx + ".tmp"
    with zipfile.ZipFile(docx) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for it in zin.infolist():
            b = zin.read(it.filename)
            if it.filename == "word/document.xml":
                s = b.decode("utf-8")
                s, n = re.subn(r"<w:sectPr\b[^>]*?/>|<w:sectPr\b.*?</w:sectPr>", "", s, flags=re.S)
                s = s.replace("</w:body>", SECT + "</w:body>")
                s = re.sub(r"<w:tbl>.*?</w:tbl>", lambda m: fit_table(m.group(0)), s, flags=re.S)
                b = s.encode("utf-8")
            zout.writestr(it, b)
    shutil.move(tmp, docx)


def main_table(path):
    """First line is the title; make it a level-3 heading."""
    lines = open(path, encoding="utf-8").read().rstrip("\n").split("\n")
    return ["### " + lines[0]] + lines[1:]


def supplement_tables():
    lines = open("supplement/supplement_tables_revised.md", encoding="utf-8").read().split("\n")
    start = next(i for i, l in enumerate(lines) if l.startswith("## Table S"))
    return [("#" + l) if l.startswith("## Table S") else l for l in lines[start:]]


def pandoc(md, docx):
    subprocess.run(["pandoc", md, "-o", docx], check=True)
    landscape(docx)


if __name__ == "__main__":     # importable for fit_table (tools/build_supplement.py)
    today = datetime.date.today().isoformat()
    main = main_table("output/table1.md") + ["", ""] + main_table("output/main_tables/table2.md")
    open("output/main_tables/tables_main.md", "w", encoding="utf-8").write("\n".join(["# Main-text tables", ""] + main) + "\n")
    pandoc("output/main_tables/tables_main.md", "output/main_tables/tables_main.docx")

    review = [f"# IMAG-26-0806 — all tables (review copy, {today})", "", "## Main text", ""] + main + \
             ["", "", "## Supplement", ""] + supplement_tables()
    open("output/main_tables/all_tables_review.md", "w", encoding="utf-8").write("\n".join(review) + "\n")
    pandoc("output/main_tables/all_tables_review.md", "output/main_tables/all_tables_review.docx")
    for f in ["supplement/supplement_tables_revised.docx", "output/main_tables/table2.docx"]:   # written by 38_tables.R
        landscape(f)
    print("Wrote output/main_tables/tables_main.{md,docx} and all_tables_review.{md,docx}")
