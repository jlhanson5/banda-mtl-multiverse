# build_supplement.py — builds the revised Supplementary Material docx. Run from the repository root, after 64_tables.R.
# Jamie's rulings, 2026-12-09: format "Clean new docx (Recommended)"; numbering "Keep topic order (Recommended)";
# contents "Contents list (Recommended)" + "Note on full results (Recommended)".
# Inputs: supplement/supplement_tables_revised.md (Tables S1-S18, 64_tables.R); figure captions from the
# "## Supplementary figures" section of supplement/figure_captions.md; locked PNGs checked against supplement/LOCKED_figures.csv.
# Output: supplement/Supplementary_Material.docx (portrait front matter and figures, landscape tables).
import csv, hashlib, re, subprocess, sys, zipfile, shutil, struct
sys.path.insert(0, "tools")
from build_table_docs import fit_table

OUT = sys.argv[1] if len(sys.argv) > 1 else "supplement/Supplementary_Material.docx"
MD = "supplement/supplement_final.md"
TITLE = "Lifetime Stress and Amygdala and Hippocampal Volume: A Multiverse Analysis in Adolescents"
AUTHORS = "Parnika Sivakumar & Jamie Hanson"

# ---------------------------------------------------------------- tables
tl = open("supplement/supplement_tables_revised.md", encoding="utf-8").read().split("\n")
tl = tl[next(i for i, l in enumerate(tl) if l.startswith("## Table S")):]
tables = [re.match(r"## (Table S\d+)\. (.*)", l).groups() for l in tl if l.startswith("## Table S")]
assert [t[0] for t in tables] == [f"Table S{i}" for i in range(1, 19)], tables

# ---------------------------------------------------------------- figures
sm = open("supplement/figure_captions.md", encoding="utf-8").read()
fig_md = sm[sm.index("## Supplementary figures") + len("## Supplementary figures"):]
FIXES = [("in Table S-G", "in Supplementary Table S6"),                       # provisional letter -> final number
         ("(Moved from main-text Figure 1.)", "(Figure 1 in the submitted manuscript.)"),
         ("(Moved from main-text Figure 2.)", "(Figure 2 in the submitted manuscript.)")]
for a, b in FIXES:
    assert fig_md.count(a) == 1, a
    fig_md = fig_md.replace(a, b)
assert not re.search(r"S-[A-Z]", fig_md), "provisional table letter left in a caption"
figs = re.findall(r"\*\*(Figure S(\d+))\. ([^*]+?)\*\*(.*?)\n\n!\[[^\]]*\]\(([^)]+)\)", fig_md, flags=re.S)
assert [int(f[1]) for f in figs] == list(range(1, 16)), [f[1] for f in figs]

lock = {r["provisional_no"]: r for r in csv.DictReader(open("supplement/LOCKED_figures.csv"))}
fig_blocks = []
for label, n, title, caption, png in figs:
    row = lock[f"S{n}"]
    assert row["file"] == png, (n, png, row["file"])
    assert hashlib.sha256(open(f"supplement/{png}", "rb").read()).hexdigest() == row["sha256"], f"checksum S{n}"
    w, h = struct.unpack(">II", open(f"supplement/{png}", "rb").read()[16:24])
    width = min(6.5, 5.8 * w / h)                                   # image at most 5.8 in tall, so caption + image fit one page
    fig_blocks += [f"## {label}. {title.rstrip('.')}", "", caption.strip(), "",
                   f"![](supplement/{png}){{width={width:.2f}in}}", ""]

# ---------------------------------------------------------------- assemble
title_of = lambda s: s.rstrip(".")
md = [f"# Supplementary Material", "", f"**{TITLE}**", "", AUTHORS, "",
      "Per-specification results for every model in the primary multiverse (576 specifications per region; estimate, "
      "standard error, partial *r* with 95% CI, *p* and the options at each decision node) are in the project's GitHub "
      "repository (https://github.com/jlhanson5/banda-mtl-multiverse): `TableS_full_multiverse_common_sample.csv` (N = 187) and "
      "`TableS_full_multiverse_available_case.csv` (each model fitted to everyone with data for its variables).", "",
      "## Contents", "", "**Supplementary Tables**", ""]
md += [f"{t}. {title_of(x)}  " for t, x in tables] + ["", "**Supplementary Figures**", ""]
md += [f"{f[0]}. {title_of(f[2])}  " for f in figs] + ["", "SECTION-PORTRAIT", "",
       "# Supplementary Tables", ""]
md += tl + ["", "SECTION-LANDSCAPE", "", "# Supplementary Figures", ""] + fig_blocks
open(MD, "w", encoding="utf-8").write("\n".join(md) + "\n")

tmp = OUT + ".pandoc.docx"
subprocess.run(["pandoc", MD, "-o", tmp], check=True)

MARG = '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440" w:header="720" w:footer="720" w:gutter="0"/>'
PORT = f'<w:sectPr><w:pgSz w:w="12240" w:h="15840"/>{MARG}</w:sectPr>'
LAND = ('<w:sectPr><w:pgSz w:w="15840" w:h="12240" w:orient="landscape"/>'
        '<w:pgMar w:top="1080" w:right="1080" w:bottom="1080" w:left="1080" w:header="720" w:footer="720" w:gutter="0"/></w:sectPr>')
with zipfile.ZipFile(tmp) as zin, zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED) as zout:
    for it in zin.infolist():
        b = zin.read(it.filename)
        if it.filename == "word/document.xml":
            s = b.decode("utf-8")
            s = re.sub(r"<w:sectPr\b[^>]*?/>|<w:sectPr\b.*?</w:sectPr>", "", s, flags=re.S)
            for mark, sect in [("SECTION-PORTRAIT", PORT), ("SECTION-LANDSCAPE", LAND)]:
                s, n = re.subn(r"<w:p>(?:(?!<w:p>).)*?" + mark + r".*?</w:p>", f"<w:p><w:pPr>{sect}</w:pPr></w:p>", s, flags=re.S)
                assert n == 1, (mark, n)
            s = s.replace("</w:body>", PORT + "</w:body>")
            # each table and figure (after the first of each) starts a page; pageBreakBefore never leaves a blank page
            def brk(m):
                p = m.group(0)
                txt = "".join(re.findall(r"<w:t[^>]*>([^<]*)</w:t>", p))
                if re.match(r"(Table|Figure) S\d+\.", txt) and not re.match(r"(Table|Figure) S1\.", txt):
                    p = p.replace('<w:pStyle w:val="Heading2" />', '<w:pStyle w:val="Heading2" /><w:pageBreakBefore />', 1)
                return p
            s = re.sub(r"<w:p>(?:(?!</w:p>).)*?Heading2.*?</w:p>", brk, s, flags=re.S)
            assert s.count("<w:pageBreakBefore />") == 17 + 14, s.count("<w:pageBreakBefore />")
            s = re.sub(r"<w:tbl>.*?</w:tbl>", lambda m: fit_table(m.group(0)), s, flags=re.S)
            s = s.replace("<w:trPr><w:tblHeader w:val=\"on\" />", "<w:trPr><w:cantSplit /><w:tblHeader w:val=\"on\" />")   # header repeats on each page
            s = re.sub(r"<w:tr>(?!<w:trPr>)", "<w:tr><w:trPr><w:cantSplit /></w:trPr>", s)       # rows never split
            b = s.encode("utf-8")
        zout.writestr(it, b)
import os; os.remove(tmp)
print(f"{len(tables)} tables, {len(figs)} figures (checksums verified) ->", OUT)
