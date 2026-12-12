#!/usr/bin/env python
"""Figure 4g: sequence logos at junction breakpoints (splicing / readthrough, 5' / 3').

Reads a 15-position nucleotide count matrix in TRANSFAC format (columns: PO, A, C, G, T),
renders the sequence logo PDF via WebLogo (https://github.com/WebLogo/weblogo), and
rewrites Ghostscript's symbolic TrueType fonts as WinAnsi non-symbolic fonts so the
embedded Arial text opens cleanly in Adobe Illustrator.

Usage:
  sequence_logo.py [input.tsv] [output.pdf]
  (With no arguments, renders all four logos in the current directory.)
"""
import io
import os
import re
import shutil
import subprocess
import sys

import pypdf
from fontTools.ttLib import TTFont
from fontTools.ttLib.tables._c_m_a_p import cmap_format_4
from pypdf.generic import NameObject, NumberObject, StreamObject

DEFAULT_LOGOS = [
    "splicing_5prime",
    "splicing_3prime",
    "readthrough_5prime",
    "readthrough_3prime",
]
FIRST_INDEX = {"5prime": -3, "3prime": -12}
SYMBOLIC, NONSYMBOLIC = 4, 32


def resolve_weblogo():
    if os.environ.get("WEBLOGO"):
        return os.environ["WEBLOGO"]
    sibling = os.path.join(os.path.dirname(sys.executable), "weblogo")
    if os.path.isfile(sibling) and os.access(sibling, os.X_OK):
        return sibling
    found = shutil.which("weblogo")
    if found:
        return found
    sys.exit("weblogo executable not found; set WEBLOGO or install the weblogo package")


def parse_count_matrix(tsv_path):
    rows = []
    with open(tsv_path, encoding="utf-8") as fh:
        header = fh.readline().split()
        if header != ["PO", "A", "C", "G", "T"]:
            sys.exit(f"{tsv_path}: expected header 'PO A C G T', got {header}")
        for line in fh:
            if not line.strip():
                continue
            parts = line.split()
            counts = [int(x) for x in parts[1:]]
            if len(counts) != 4:
                sys.exit(f"{tsv_path}: expected 4 base counts on line {line!r}")
            rows.append(sum(counts))
    if not rows or len(set(rows)) != 1:
        sys.exit(f"{tsv_path}: inconsistent total junction counts across positions: {set(rows)}")
    return rows[0]


def infer_mechanism_and_end(tsv_path):
    stem = os.path.splitext(os.path.basename(tsv_path))[0]
    m = re.match(r"^(splicing|readthrough)_(5prime|3prime)$", stem)
    if not m:
        sys.exit(f"Cannot infer mechanism and end from '{stem}'; expected <splicing|readthrough>_<5prime|3prime>.tsv")
    return m.group(1), m.group(2)


def _to_unicode_cmap(code_to_uni):
    lines = [
        "/CIDInit /ProcSet findresource begin",
        "12 dict begin",
        "begincmap",
        "/CIDSystemInfo << /Registry (Adobe) /Ordering (UCS) /Supplement 0 >> def",
        "/CMapName /Adobe-Identity-UCS def",
        "/CMapType 2 def",
        "1 begincodespacerange",
        "<00> <FF>",
        "endcodespacerange",
        f"{len(code_to_uni)} beginbfchar",
    ]
    lines += [f"<{c:02X}> <{ord(u):04X}>" for c, u in sorted(code_to_uni.items())]
    lines += [
        "endbfchar",
        "endcmap",
        "CMapName currentdict /CMap defineresource pop",
        "end",
        "end",
    ]
    return "\n".join(lines).encode()


def _fix_font(font, writer):
    desc = font["/FontDescriptor"].get_object()
    flags = int(desc.get("/Flags", 0))
    if font.get("/Subtype") != "/TrueType" or "/FontFile2" not in desc:
        return False
    if not (flags & SYMBOLIC) and "/Encoding" in font:
        return False

    ff = desc["/FontFile2"].get_object()
    tt = TTFont(io.BytesIO(ff.get_data()))
    sym = tt["cmap"].getcmap(3, 0) or tt["cmap"].getcmap(1, 0)
    if sym is None:
        sys.exit(f"{font['/BaseFont']}: no (3,0) or (1,0) cmap to rebuild from")

    first, last = int(font["/FirstChar"]), int(font["/LastChar"])
    widths = font["/Widths"]
    code_to_uni, uni_map = {}, {}
    for code in range(first, last + 1):
        if not widths[code - first]:
            continue
        glyph = sym.cmap.get(0xF000 + code) or sym.cmap.get(code)
        if glyph is None:
            continue
        uni = bytes([code]).decode("cp1252", errors="strict")
        code_to_uni[code] = uni
        uni_map[ord(uni)] = glyph

    new_cmap = cmap_format_4(4)
    new_cmap.platformID, new_cmap.platEncID, new_cmap.language = 3, 1, 0
    new_cmap.cmap = uni_map
    tt["cmap"].tables = [new_cmap]
    buf = io.BytesIO()
    tt.save(buf)
    data = buf.getvalue()
    ff.set_data(data)
    ff[NameObject("/Length1")] = NumberObject(len(data))

    desc[NameObject("/Flags")] = NumberObject((flags & ~SYMBOLIC) | NONSYMBOLIC)
    font[NameObject("/Encoding")] = NameObject("/WinAnsiEncoding")
    tu = StreamObject()
    tu.set_data(_to_unicode_cmap(code_to_uni))
    font[NameObject("/ToUnicode")] = writer._add_object(tu)
    return True


def fix_pdf_fonts(pdf_path):
    writer = pypdf.PdfWriter(clone_from=pdf_path)
    for page in writer.pages:
        fonts = page.get("/Resources", {}).get("/Font", {})
        for _, ref in fonts.items():
            _fix_font(ref.get_object(), writer)
    tmp = pdf_path + ".tmp"
    with open(tmp, "wb") as fh:
        writer.write(fh)
    os.replace(tmp, pdf_path)


def render_logo(weblogo_bin, in_tsv, out_pdf):
    mechanism, end = infer_mechanism_and_end(in_tsv)
    n = parse_count_matrix(in_tsv)
    title = f"SV-induced {mechanism} (n={n:,})"
    first_index = FIRST_INDEX[end]

    env = os.environ.copy()
    font_dir = os.path.expanduser("~/.local/share/fonts")
    if os.path.isdir(font_dir):
        gs_opt = f"-sFONTPATH={font_dir}"
        env["GS_OPTIONS"] = f"{env['GS_OPTIONS']} {gs_opt}".strip() if env.get("GS_OPTIONS") else gs_opt

    cmd = [
        weblogo_bin,
        "-f", in_tsv,
        "-D", "transfac",
        "-o", out_pdf,
        "-F", "pdf",
        "-A", "dna",
        "-c", "classic",
        "-U", "bits",
        "--errorbars", "NO",
        "-S", "2",
        "-i", str(first_index),
        "-P", "",
        "-t", title,
        "-y", "Information content",
        "--fontsize", "8",
        "--title-fontsize", "9",
        "--number-fontsize", "8",
        "--stack-width", "12",
        "--aspect-ratio", "7",
        "--number-interval", "5",
        "--logo-font", "Arial-BoldMT",
    ]
    subprocess.run(cmd, env=env, check=True)
    fix_pdf_fonts(out_pdf)


def main():
    args = sys.argv[1:]
    weblogo_bin = resolve_weblogo()
    if len(args) == 0:
        for name in DEFAULT_LOGOS:
            render_logo(weblogo_bin, f"{name}.tsv", f"{name}.pdf")
    elif len(args) in (1, 2):
        in_tsv = args[0]
        out_pdf = args[1] if len(args) == 2 else os.path.splitext(in_tsv)[0] + ".pdf"
        render_logo(weblogo_bin, in_tsv, out_pdf)
    else:
        sys.exit("Usage: sequence_logo.py [input.tsv] [output.pdf]")


if __name__ == "__main__":
    main()
