"""The sum sign of the second version of the paper: tex/symsum.pfb, .tfm, .enc.

    uv run python second/sum_sign.py

The sign is that of Latin Modern Math (Computer Modern), made its own mirror
image: the half over the middle is kept, and the half under it is that half
turned over. The sign of Computer Modern is nearly as wide as it is high, but
its upper stroke is thick and its lower one thin, and its lower end is longer
than its upper one. Here the two halves are the same.

There are two sizes, as in every font of large signs: one for the text and
one for an equation on a line of its own. Each is made from the size of
Latin Modern that was drawn for that use.

Latin Modern Math is under the GUST Font License, which asks that a changed
font be given another name. This one is called SymSum. It needs cfftot1 and
pltotf, which come with TeX Live.
"""

import os
import shutil
import subprocess
import tempfile

import numpy as np
from fontTools.fontBuilder import FontBuilder
from fontTools.misc.bezierTools import splitCubicAtT
from fontTools.pens.recordingPen import RecordingPen
from fontTools.pens.t2CharStringPen import T2CharStringPen
from fontTools.ttLib import TTFont

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "tex")
NAME = "symsum"
TEX_BIN = "/Library/TeX/texbin"
# The two sizes: the name here, the name in Latin Modern Math, and the place
# in the font. The names here are ones that a reader of the PDF knows as the
# sum sign, so that the sign can be searched for and copied.
SIZES = (("summation", "summation", 0), ("summation.display", "summation.v1", 1))
NOTICE = (
    "SymSum: the sum sign of Latin Modern Math (copyright 2012-2014 by B. Jackowski, "
    "P. Strzelczyk and P. Pianowski, on behalf of TeX users groups), its upper half "
    "mirrored. Under the GUST Font License, "
    "http://tug.org/fonts/licenses/GUST-FONT-LICENSE.txt"
)


def latin_modern():
    found = subprocess.run(
        ["kpsewhich", "latinmodern-math.otf"], capture_output=True, text=True, env=with_tex()
    ).stdout.strip()
    if not found:
        raise SystemExit("latinmodern-math.otf is not in this TeX")
    return TTFont(found)


def with_tex():
    return dict(os.environ, PATH=TEX_BIN + os.pathsep + os.environ.get("PATH", ""))


def pieces(font, name):
    """The outline of a glyph as its pieces in turn, each a straight line of
    two points or a curve of four. The last one comes back to the first."""
    pen = RecordingPen()
    font.getGlyphSet()[name].draw(pen)
    out, at, first = [], None, None
    for what, points in pen.value:
        if what == "moveTo":
            assert first is None, "more than one outline"
            at = first = points[0]
        elif what == "lineTo":
            out.append((at, points[0]))
            at = points[0]
        elif what == "curveTo":
            assert len(points) == 3
            out.append((at,) + tuple(points))
            at = points[2]
        elif what == "closePath" and at != first:
            out.append((at, first))
    return out


def height_at(piece, t):
    if len(piece) == 2:
        return piece[0][1] + t * (piece[1][1] - piece[0][1])
    a, b, c, d = (p[1] for p in piece)
    return (1 - t) ** 3 * a + 3 * (1 - t) ** 2 * t * b + 3 * (1 - t) * t**2 * c + t**3 * d


def upper(piece, level):
    """What of a piece lies over the level, as pieces in turn."""
    ts = np.linspace(0.0, 1.0, 513)
    ys = np.array([height_at(piece, t) for t in ts])
    if ys.min() >= level - 1e-9:
        return [piece]
    if ys.max() <= level + 1e-9:
        return []
    # It crosses. Where, to the last digit, by halving.
    crossings = []
    for k in range(len(ts) - 1):
        if (ys[k] - level) * (ys[k + 1] - level) < 0:
            lo, hi = ts[k], ts[k + 1]
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if (height_at(piece, lo) - level) * (height_at(piece, mid) - level) <= 0:
                    hi = mid
                else:
                    lo = mid
            crossings.append(0.5 * (lo + hi))
    assert len(crossings) == 1, "a piece crosses the middle %d times" % len(crossings)
    t = crossings[0]
    if len(piece) == 2:
        (x0, y0), (x1, y1) = piece
        cut = (x0 + t * (x1 - x0), level)
        halves = [(piece[0], cut), (cut, piece[1])]
    else:
        halves = [tuple(half) for half in splitCubicAtT(*piece, t)]
    return [h for h in halves if 0.5 * (height_at(h, 0.25) + height_at(h, 0.75)) > level]


def mirrored(outline, level):
    """The pieces over the level, and after them the same pieces turned over
    and taken backwards, so that the whole is one closed outline."""
    kept = [upper(piece, level) for piece in outline]
    # Begin where the outline comes up through the level.
    starts = [k for k in range(len(kept)) if kept[k] and not kept[k - 1]]
    if not starts:
        # It comes up at a point between two pieces, both of which are kept
        # in part or in whole: a piece that begins on the level.
        starts = [
            k
            for k in range(len(kept))
            if kept[k] and abs(kept[k][0][0][1] - level) < 1e-6 and (not kept[k - 1] or kept[k - 1][-1][-1] != kept[k][0][0])
        ]
    assert len(starts) == 1, "the outline comes up through the middle %d times" % len(starts)
    turn = starts[0]
    over = [p for chunk in kept[turn:] + kept[:turn] for p in chunk]
    for a, b in zip(over, over[1:]):
        assert a[-1] == b[0], "the half over the middle is in more than one part"
    assert abs(over[0][0][1] - level) < 1e-6 and abs(over[-1][-1][1] - level) < 1e-6
    under = [tuple((x, 2 * level - y) for x, y in reversed(piece)) for piece in reversed(over)]
    return over + under


def rounded(point):
    return (int(round(point[0])), int(round(point[1])))


def drawn(outline, bars):
    """The outline as the program of a glyph, with the two bars marked as
    stems, so that a screen gives the upper and the lower one the same
    thickness."""
    pen = T2CharStringPen(None, None)
    pen.moveTo(rounded(outline[0][0]))
    for piece in outline[:-1]:
        if len(piece) == 2:
            pen.lineTo(rounded(piece[1]))
        else:
            pen.curveTo(*(rounded(p) for p in piece[1:]))
    last = outline[-1]
    if len(last) == 4:
        pen.curveTo(*(rounded(p) for p in last[1:]))
    pen.closePath()
    glyph = pen.getCharString()
    (low, low_top), (high, high_top) = bars
    return glyph, [low, low_top - low, high - low_top, high_top - high, "hstem"]


def bars_of(outline):
    """The lower and the upper bar: each from the edge of the sign to the
    level line nearest to it. (The ends of the bars have level lines too,
    which lie between.)"""
    levels = sorted({round(p[0][1]) for p in outline if len(p) == 2 and round(p[0][1]) == round(p[1][1])})
    assert len(levels) >= 4, levels
    return (levels[0], levels[1]), (levels[-2], levels[-1])


def make():
    source = latin_modern()
    axis = source["MATH"].table.MathConstants.AxisHeight.Value
    glyphs, widths, boxes = {}, {}, {}
    for name, theirs, _ in SIZES:
        outline = mirrored(pieces(source, theirs), axis)
        xs = [p[0] for piece in outline for p in piece]
        ys = [p[1] for piece in outline for p in piece]
        # The sign must be the same over the middle as under it.
        assert abs((max(ys) - axis) - (axis - min(ys))) < 1e-9
        glyph, stems = drawn(outline, bars_of(outline))
        advance = source["hmtx"][theirs][0]
        glyph.program = [advance] + stems + glyph.program
        glyphs[name], widths[name], boxes[name] = glyph, advance, (min(xs), min(ys), max(xs), max(ys))
        print(
            "%-17s %4d wide, %4d high: %.2f as wide as high"
            % (name, max(xs) - min(xs), max(ys) - min(ys), (max(xs) - min(xs)) / (max(ys) - min(ys)))
        )

    empty = T2CharStringPen(None, None).getCharString()
    empty.program = [500, "endchar"]
    order = [".notdef"] + [name for name, _, _ in SIZES]
    glyphs[".notdef"], widths[".notdef"] = empty, 500
    build = FontBuilder(1000, isTTF=False)
    build.setupGlyphOrder(order)
    build.setupCharacterMap({0x2211: SIZES[0][0]})
    build.setupCFF(
        "SymSum-Regular",
        {"FullName": "SymSum Regular", "FamilyName": "SymSum", "Weight": "Regular", "Notice": NOTICE},
        glyphs,
        {"defaultWidthX": 0, "nominalWidthX": 0},
    )
    build.setupHorizontalMetrics({n: (widths[n], boxes[n][0] if n in boxes else 0) for n in order})
    build.setupHorizontalHeader(ascent=950, descent=-450)
    build.setupNameTable({"familyName": "SymSum", "styleName": "Regular", "copyright": NOTICE})
    build.setupOS2(sTypoAscender=950, sTypoDescender=-450, usWinAscent=950, usWinDescent=450)
    build.setupPost()

    work = tempfile.mkdtemp()
    try:
        build.save(os.path.join(work, NAME + ".otf"))
        subprocess.run(["cfftot1", "-b", NAME + ".otf", NAME + ".pfb"], cwd=work, env=with_tex(), check=True)
        # What TeX is told: the width, and how far the sign goes over and
        # under the line. A large sign is set on the middle by TeX itself.
        with open(os.path.join(work, NAME + ".pl"), "w") as f:
            f.write("(FAMILY SYMSUM)\n(CODINGSCHEME SYMMETRIC SUM SIGN)\n(DESIGNSIZE R 10.0)\n")
            f.write("(FONTDIMEN\n   (SLANT R 0.0)\n   (SPACE R 0.0)\n   (STRETCH R 0.0)\n   (SHRINK R 0.0)\n   (XHEIGHT R 0.431)\n   (QUAD R 1.0)\n   )\n")
            for k, (name, _, place) in enumerate(SIZES):
                _, low, _, high = boxes[name]
                f.write("(CHARACTER O %o\n   (CHARWD R %.4f)\n   (CHARHT R %.4f)\n   (CHARDP R %.4f)\n" % (place, widths[name] / 1000, high / 1000, -low / 1000))
                if k + 1 < len(SIZES):
                    f.write("   (NEXTLARGER O %o)\n" % SIZES[k + 1][2])
                f.write("   )\n")
        subprocess.run(["pltotf", NAME + ".pl", NAME + ".tfm"], cwd=work, env=with_tex(), check=True, capture_output=True)
        with open(os.path.join(work, NAME + ".enc"), "w") as f:
            f.write("% Written by paper/second/sum_sign.py. Do not edit.\n% " + NOTICE + "\n")
            f.write("/SymSumEncoding [\n")
            names = {place: name for name, _, place in SIZES}
            for k in range(256):
                f.write("/%s\n" % names.get(k, ".notdef"))
            f.write("] def\n")
        for end in (".pfb", ".tfm", ".enc"):
            shutil.copy(os.path.join(work, NAME + end), os.path.join(OUT, NAME + end))
            print("tex/%s%s: %d bytes" % (NAME, end, os.path.getsize(os.path.join(OUT, NAME + end))))
    finally:
        shutil.rmtree(work)


if __name__ == "__main__":
    make()
