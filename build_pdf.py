"""Render the companion note using ReportLab and Matplotlib's STIX math fonts.

Run with Python 3.10+ and the packages in requirements.txt. No network access
or external TeX installation is required to render.
"""
import re
from functools import lru_cache
from pathlib import Path

import matplotlib as mpl
from matplotlib.font_manager import FontProperties
from matplotlib.mathtext import MathTextParser
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parent
WIDTH, HEIGHT = A4
LEFT = 58
MEASURE = WIDTH - 2 * LEFT
INK = HexColor("#182532")
NAVY = HexColor("#0D2C47")
TEAL = HexColor("#00695E")
SOFT = HexColor("#486376")
RULE = HexColor("#B0C6CB")
FONT = Path(mpl.get_data_path()) / "fonts" / "ttf"
mpl.rcParams["mathtext.fontset"] = "stix"
PARSER = MathTextParser("path")
for tag, file in (("R", "STIXGeneral"), ("B", "STIXGeneralBol"),
                  ("I", "STIXGeneralItalic"), ("S", "DejaVuSans"),
                  ("SB", "DejaVuSans-Bold")):
    pdfmetrics.registerFont(TTFont(tag, str(FONT / (file + ".ttf"))))


@lru_cache(maxsize=None)
def formula(source, size):
    source = " ".join(source.split())
    source = source.replace(r"\mathbb Z", r"\mathbb{Z}").replace(
        r"\bmod", r"\,\mathrm{mod}\,")
    parts = PARSER.parse("$" + source + "$", dpi=72, prop=FontProperties(size=size))
    glyphs = []
    for glyph in parts.glyphs:
        face, pts, code = glyph[:3]
        x, y = glyph[-2:]
        name = face.postscript_name
        if name not in pdfmetrics.getRegisteredFontNames():
            pdfmetrics.registerFont(TTFont(name, str(face.fname)))
        if not pdfmetrics.getFont(name).face.charToGlyph.get(code):
            raise ValueError(f"Missing glyph {code} in {name}: {source}")
        glyphs.append((name, pts, chr(code), float(x), float(y)))
    return (float(parts.width), float(parts.height-parts.depth),
            float(parts.depth), glyphs, parts.rects)


def draw_math(c, box, x, y):
    for name, size, char, dx, dy in box[3]:
        c.setFont(name, size)
        c.drawString(x+dx, y+dy, char)
    for dx, dy, w, h in box[4]:
        c.rect(x+dx, y+dy, w, h, stroke=0, fill=1)


SPAN = re.compile(r"\$[^$]+\$|\[[^\]]+\]\([^)]+\)|\*\*.+?\*\*|\*[^*]+\*")


@lru_cache(maxsize=None)
def words(text, size):
    """Turn a paragraph into unbreakable words of styled fragments."""
    out = [[]]

    def put(raw, name="R", link=None):
        for word in re.split(r"(\s+)", raw):
            if word.isspace():
                if out[-1]:
                    out.append([])
            elif word:
                out[-1].append((name, word, link, pdfmetrics.stringWidth(word, name, size)))

    start = 0
    for match in SPAN.finditer(text):
        put(text[start:match.start()])
        raw = match[0]
        if raw.startswith("$"):
            box = formula(raw[1:-1], size)
            out[-1].append(("math", box, None, box[0]))
        elif raw.startswith("["):
            label, link = raw[1:-1].split("](")
            put(label, "R", link)
        elif raw.startswith("**"):
            put(raw[2:-2], "B")
        else:
            put(raw[1:-1], "I")
        start = match.end()
    put(text[start:])
    return [word for word in out if word]


def paragraph(c, text, y, size, leading):
    natural = pdfmetrics.stringWidth(" ", "R", size)
    lines = []
    line, used = [], 0
    for word in words(text, size):
        width = sum(frag[-1] for frag in word)
        if width > MEASURE:
            raise ValueError(f"Unbreakable word in {text}")
        if line and used + natural + width > MEASURE:
            lines.append((line, used))
            line, used = [], 0
        used += width + (natural if line else 0)
        line.append(word)
    lines.append((line, used))
    for i, (line, used) in enumerate(lines):
        x, step = LEFT, natural
        if i + 1 < len(lines) and len(line) > 1:
            step += min((MEASURE-used)/(len(line)-1), natural*0.55)
        boxes = [value for word in line for tag, value, _, _ in word if tag == "math"]
        y -= max([0]+[box[1]-size for box in boxes])
        if c:
            for word in line:
                for name, value, link, width in word:
                    c.setFillColor(TEAL if link else INK)
                    if name == "math":
                        draw_math(c, value, x, y)
                    else:
                        c.setFont(name, size)
                        c.drawString(x, y, value)
                    if link:
                        c.linkURL(link, (x, y-2, x+width, y+size), relative=0)
                    x += width
                x += step
        y -= leading + max([0]+[box[2]-size*0.34 for box in boxes])
    return y - size*0.56


def page(c, blocks, size=11.8, spacing=1.35):
    y = HEIGHT-83
    for block in blocks:
        if block.startswith("#"):
            sharp, name = block.split(" ", 1)
            tag, pts = {"#": ("B", 24), "##": ("B", 18), "###": ("B", 14.5)}[sharp]
            if pdfmetrics.stringWidth(name, tag, pts) > MEASURE:
                raise ValueError(name)
            y -= (9 if sharp == "#" else 5)
            if c:
                c.setFillColor(TEAL if sharp == "###" else NAVY)
                c.setFont(tag, pts)
                c.drawString(LEFT, y, name)
                if sharp == "##":
                    key = "section-" + name.split(".")[0]
                    c.bookmarkPage(key)
                    c.addOutlineEntry(name, key)
            y -= pts + (4 if sharp == "###" else 6)
        elif block.startswith("26 December"):
            if c:
                c.setFont("S", 9)
                c.setFillColor(SOFT)
                c.drawString(LEFT, y, block)
            y -= 22
        elif block.startswith("$$"):
            pts = size + 1.4
            box = formula(block[2:-2], pts)
            while box[0] > MEASURE-6:
                pts -= 0.25
                box = formula(block[2:-2], pts)
            if pts < 10:
                raise ValueError(block)
            y -= box[1] - 4
            if c:
                c.setFillColor(NAVY)
                draw_math(c, box, (WIDTH-box[0])/2, y)
            y -= box[2] + size + 8
        else:
            y = paragraph(c, block, y, size, size*spacing)
    return y


def running(c, i, total):
    c.setFillColor(TEAL)
    c.setFont("SB", 8.3)
    c.drawString(LEFT, HEIGHT-42, "NUMBER THEORY     /     KIMBERLING  23")
    c.setFont("S", 8.6)
    c.setFillColor(SOFT)
    c.drawRightString(WIDTH-LEFT, HEIGHT-42, "Recurrent subsequences of Beatty sequences")
    c.setStrokeColor(RULE)
    c.setLineWidth(0.6)
    for y in (HEIGHT-52, 52):
        c.line(LEFT, y, WIDTH-LEFT, y)
    c.setFont("S", 8.1)
    c.drawString(LEFT, 35, "Proposed solution     /     Independent review pending")
    c.setFont("SB", 8.4)
    c.drawRightString(WIDTH-LEFT, 35, f"{i}   /   {total}")


def render():
    src = (ROOT / "paper.md").read_text(encoding="utf-8")
    # GitHub's code-style math delimiters protect backslashes and underscores.
    src = re.sub(r"\$`([^`\n]+)`\$", r"$\1$", src)
    src = re.sub(r"^```math\n(.*?)\n```$", r"$$\n\1\n$$", src, flags=re.M | re.S)
    pages = src.strip().split("<!-- page -->")
    c = Canvas(str(ROOT / "paper.pdf"), pagesize=A4, invariant=1)
    c.setCreator("build_pdf.py with ReportLab and Matplotlib")
    c.setDateFormatter(lambda *args: "D:20261226000000Z")
    c.setAuthor("OpenAI Codex (AI-generated research note)")
    c.setTitle("Recurrent subsequences of Beatty sequences")
    c.setSubject("A proposed solution to Clark Kimberling's Problem 23")
    for i, raw in enumerate(pages, 1):
        blocks = raw.strip().split("\n\n")
        size, spacing = 12.25, 1.36
        while page(None, blocks, size, spacing) < 53:
            size = round(size - 0.1, 2)
            if size < 10:
                raise ValueError(f"Page {i} is too long")
        while spacing < 1.49 and page(None, blocks, size, spacing+0.01) > 82:
            spacing += 0.01
        running(c, i, len(pages))
        end = page(c, blocks, size, spacing)
        print(f"p{i}: {size} pt, {spacing:.2f} leading, bottom {end:.0f} pt")
        c.showPage()
    c.save()


if __name__ == "__main__":
    render()
