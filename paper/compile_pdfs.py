"""Compile the full submission package from paper/manuscript_src.md and paper/build/supplement.md:
  - paper/build/manuscript.md, manuscript.docx, manuscript.pdf
  - paper/build/supplement.pdf
  - Copies submission_manuscript.pdf, submission_manuscript.docx, and submission_supplement.pdf
    to the parent workspace folder if writable, for immediate review.
Usage: uv run paper/compile_pdfs.py [output_dir]   (default: paper/build)
"""
# /// script
# requires-python = ">=3.11"
# dependencies = ["pypandoc-binary>=1.14", "typst>=0.12"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
import re
import shutil
import sys
from pathlib import Path
import pypandoc
import typst

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"
OUTDIR = Path(sys.argv[1]) if len(sys.argv) > 1 else PAPER / "build"
OUTDIR.mkdir(parents=True, exist_ok=True)

TYPST_PREAMBLE = """
#set page(
  paper: "us-letter",
  margin: (x: 2.3cm, y: 2.3cm),
  numbering: "1",
)
#set text(
  font: "New Computer Modern",
  size: 10.5pt,
  lang: "en",
)
#set par(justify: true, leading: 0.58em)
#show heading.where(level: 1): it => block(above: 0.4em, below: 0.75em)[
  #set par(justify: false, leading: 0.42em)
  #text(size: 15pt, weight: "bold", it.body)
]
#show heading.where(level: 2): it => block(above: 1.15em, below: 0.5em)[
  #set par(justify: false)
  #text(size: 12pt, weight: "bold", it.body)
]
#show heading.where(level: 3): it => block(above: 0.95em, below: 0.4em)[
  #set par(justify: false)
  #text(size: 10.5pt, weight: "bold", it.body)
]
#show figure.where(kind: table): set block(breakable: true, width: 100%)
#show figure.where(kind: table): set align(left)
#set table(
  stroke: none,
  align: left,
  inset: (x: 3.5pt, y: 3pt),
)
#show table: set text(size: 9pt)
#show table: set par(justify: false, leading: 0.45em)
#show table.cell.where(y: 0): set text(weight: "bold")
"""


def count_manuscript_words(md_text: str) -> tuple[int, int, int]:
    """Return (body_refs_legends_words, abstract_no_headings, abstract_with_headings) matching CGH rules."""
    m_abs = re.search(r"## Abstract\s+(.*?)\s+\*\*Keywords:\*\*", md_text, re.S)
    assert m_abs, "Abstract section not found"
    abs_raw = m_abs.group(1).strip()
    abs_plain = re.sub(r"\*\*", "", abs_raw)
    abs_with_headings = len(abs_plain.split())
    abs_no_headings = len(
        re.sub(r"^(Background & Aims:|Methods:|Results:|Conclusions:)\s*", "", abs_plain, flags=re.M).split()
    )

    # CGH word count includes Main Text (Intro..Discussion), References, Figure legends, and Table titles/footnotes
    # (excludes Title page, Abstract, Declarations, Table cell bodies, and Supplement list)
    m_intro_disc = re.search(r"(## Introduction\s+.*?)\s+## Declarations", md_text, re.S)
    m_figs_tabs = re.search(r"(## Figure legends\s+.*?)\s+## Supplementary material", md_text, re.S)
    assert m_intro_disc and m_figs_tabs, "Expected manuscript sections not found"
    combined = m_intro_disc.group(1) + "\n" + m_figs_tabs.group(1)
    lines = []
    for line in combined.splitlines():
        s = line.strip()
        if s.startswith("![") or s.startswith("|"):
            continue
        s = re.sub(r"^##+\s*", "", s)
        s = re.sub(r"\^([0-9,–-]+)\^", "", s)
        s = re.sub(r"[*_`]", "", s)
        lines.append(s)
    body_words = len(" ".join(lines).split())
    return body_words, abs_no_headings, abs_with_headings


def latex_directives_to_typst(md_text: str) -> str:
    """Replace raw LaTeX layout commands in supplement.md with underscore-free sentinel tokens."""
    m_yaml = re.match(r"^---\r?\n(.*?)\r?\n---\r?\n", md_text, re.S)
    prefix = ""
    if m_yaml:
        yaml_body = m_yaml.group(1)
        t_m = re.search(r'^title:\s*"(.*)"', yaml_body, re.M)
        a_m = re.search(r'^author:\s*"(.*)"', yaml_body, re.M)
        md_text = md_text[m_yaml.end():]
        if t_m:
            prefix += f"# {t_m.group(1)}\n\n"
        if a_m:
            prefix += f"**Author:** {a_m.group(1)}\n\n"

    md_text = prefix + md_text
    md_text = md_text.replace("\\blandscape", "\n\nTYPSTBEGINLANDSCAPE\n\n")
    md_text = md_text.replace("\\elandscape", "\n\nTYPSTENDLANDSCAPE\n\n")
    md_text = md_text.replace("\\newpage", "\n\nTYPSTPAGEBREAK\n\n")
    md_text = md_text.replace("\\begingroup\\scriptsize", "\n\nTYPSTBEGINSCRIPTSIZE\n\n")
    md_text = md_text.replace("\\begingroup\\footnotesize", "\n\nTYPSTBEGINFOOTNOTESIZE\n\n")
    md_text = md_text.replace("\\endgroup", "\n\nTYPSTENDSIZE\n\n")
    return md_text


def add_booktabs_rules(typ_src: str, is_supplement: bool = False) -> str:
    """Add booktabs-style toprule and bottomrule around every Pandoc `#table(...)`."""
    target = "#table("
    out = []
    i = 0
    while True:
        pos = typ_src.find(target, i)
        if pos == -1:
            out.append(typ_src[i:])
            break
        out.append(typ_src[i:pos])
        p_open = pos + len("#table")
        depth = 0
        j = p_open
        in_str = False
        esc = False
        while j < len(typ_src):
            ch = typ_src[j]
            if in_str:
                if esc:
                    esc = False
                elif ch == "\\":
                    esc = True
                elif ch == '"':
                    in_str = False
            else:
                if ch == '"':
                    in_str = True
                elif ch == "(":
                    depth += 1
                elif ch == ")":
                    depth -= 1
                    if depth == 0:
                        break
            j += 1
        inner = typ_src[p_open + 1 : j]
        # Replace `align: (auto,...),` with `align: left,` and add top/bottom hlines
        inner = re.sub(r"align:\s*\([^)]*\),", "align: left,", inner, count=1)
        inner = re.sub(
            r"(table\.header\([^)]*\),)",
            r"table.hline(stroke: 0.8pt),\n    \1",
            inner,
            count=1,
            flags=re.S,
        )
        inner = inner.replace("table.hline(),", "table.hline(stroke: 0.5pt),", 1)
        inner = inner.rstrip()
        if not inner.endswith(","):
            inner += ","
        inner += "\n    table.hline(stroke: 0.8pt),\n  "
        # If table has >= 9 columns on a portrait page, step down slightly to 8pt so long headers never touch
        m_cols = re.search(r"columns:\s*\(([^)]*)\)", inner)
        n_cols = m_cols.group(1).count("%") if m_cols else 0
        prefix = "#[\n#show table: set text(size: 8pt)\n" if (not is_supplement and n_cols >= 9) else ""
        suffix = "\n]" if prefix else ""
        out.append(prefix + "#table(" + inner + ")" + suffix)
        i = j + 1
    return "".join(out)


def postprocess_typst(typ_src: str, is_supplement: bool = False) -> str:
    """Turn sentinel tokens into native Typst layout blocks and apply booktabs table rules."""
    typ_src = typ_src.replace("\r\n", "\n")
    typ_src = re.sub(r"TYPSTPAGEBREAK\s+TYPSTBEGINLANDSCAPE", "TYPSTBEGINLANDSCAPE", typ_src)
    typ_src = re.sub(r"TYPSTENDLANDSCAPE\s+TYPSTPAGEBREAK", "TYPSTENDLANDSCAPE", typ_src)

    typ_src = typ_src.replace(
        "TYPSTBEGINLANDSCAPE",
        "#page(flipped: true, margin: (x: 1.4cm, y: 1.5cm))[",
    )
    typ_src = typ_src.replace("TYPSTENDLANDSCAPE", "]")
    typ_src = typ_src.replace("TYPSTPAGEBREAK", "#pagebreak(weak: true)")
    typ_src = typ_src.replace(
        "TYPSTBEGINSCRIPTSIZE",
        "#[\n#show table: set text(size: 6.4pt)\n#set text(size: 7.2pt)\n#set table(inset: (x: 2.2pt, y: 2.0pt))",
    )
    typ_src = typ_src.replace(
        "TYPSTBEGINFOOTNOTESIZE",
        "#[\n#show table: set text(size: 7.8pt)\n#set text(size: 8.5pt)\n#set table(inset: (x: 3.0pt, y: 2.4pt))",
    )
    typ_src = typ_src.replace("TYPSTENDSIZE", "\n]")
    typ_src = add_booktabs_rules(typ_src, is_supplement=is_supplement)
    return TYPST_PREAMBLE + "\n" + typ_src


def main():
    # 1. Build main manuscript (.md, .docx, .pdf)
    ms_src_path = PAPER / "manuscript_src.md"
    ms_md = ms_src_path.read_text(encoding="utf-8")
    body_w, abs_w, abs_hw = count_manuscript_words(ms_md)
    ms_md = re.sub(
        r"\*\*Word count:\*\* [0-9,]+ \(main text, references, and figure and table legends; limit 6,000\); abstract \d+ words \(\d+ with section headings\)",
        f"**Word count:** {body_w:,} (main text, references, and figure and table legends; limit 6,000); abstract {abs_w} words ({abs_hw} with section headings)",
        ms_md,
    )
    ms_src_path.write_text(ms_md, encoding="utf-8")
    (OUTDIR / "manuscript.md").write_text(ms_md, encoding="utf-8")

    pypandoc.convert_text(
        ms_md,
        to="docx",
        format="markdown+superscript",
        outputfile=str(OUTDIR / "manuscript.docx"),
        extra_args=[f"--resource-path={ROOT}"],
    )

    ms_typ = pypandoc.convert_text(
        ms_md,
        to="typst",
        format="markdown+superscript",
    )
    ms_typ_full = postprocess_typst(ms_typ).replace('image("paper/build/', 'image("/paper/build/')
    ms_typ_path = OUTDIR / "manuscript.typ"
    ms_typ_path.write_text(ms_typ_full, encoding="utf-8")
    typst.compile(str(ms_typ_path), output=str(OUTDIR / "manuscript.pdf"), root=str(ROOT))
    print(f"Compiled {OUTDIR / 'manuscript.pdf'} and {OUTDIR / 'manuscript.docx'} (words: {body_w:,}; abstract: {abs_w}/{abs_hw})")

    # 2. Build Supplementary Material PDF from paper/build/supplement.md
    supp_md_path = OUTDIR / "supplement.md"
    if not supp_md_path.exists():
        raise SystemExit(f"Missing {supp_md_path}; run `uv run paper/build_supplement.py` first.")
    supp_md = supp_md_path.read_text(encoding="utf-8")
    supp_prepped = latex_directives_to_typst(supp_md)
    supp_typ = pypandoc.convert_text(
        supp_prepped,
        to="typst",
        format="markdown+superscript-raw_tex",
    )
    supp_typ_full = postprocess_typst(supp_typ, is_supplement=True)
    supp_typ_path = OUTDIR / "supplement.typ"
    supp_typ_path.write_text(supp_typ_full, encoding="utf-8")
    typst.compile(str(supp_typ_path), output=str(OUTDIR / "supplement.pdf"), root=str(ROOT))
    print(f"Compiled {OUTDIR / 'supplement.pdf'}")

    parent = ROOT.parent
    if parent.exists():
        shutil.copy2(OUTDIR / "manuscript.pdf", parent / "submission_manuscript.pdf")
        shutil.copy2(OUTDIR / "manuscript.docx", parent / "submission_manuscript.docx")
        shutil.copy2(OUTDIR / "supplement.pdf", parent / "submission_supplement.pdf")
        print(f"Copied submission_manuscript.pdf, submission_manuscript.docx, and submission_supplement.pdf to {parent}")


if __name__ == "__main__":
    main()
