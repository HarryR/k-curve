"""Regenerate the two envelope plots in note 241 using only the standard library."""
from math import log2, sqrt
from pathlib import Path
from xml.sax.saxutils import escape

if __package__:
    from .frontier import bound, leading_cost, optima
else:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from frontier import bound, leading_cost, optima


def chart() -> str:
    ink, grey, grid = "#132e46", "#465f73", "#dce4eb"
    teal, rust = "#00766d", "#b14b1b"
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="618" '
           'viewBox="0 0 1120 618" font-family="DejaVu Sans, sans-serif">',
           '<title>Interpolation capacity and the leading time bound</title>',
           '<rect width="1120" height="618" fill="#f6f8fb"/>']

    def label(x: float, y: float, value: str, size: int = 14, colour: str = ink,
              weight: int = 400, anchor: str = "start") -> None:
        svg.append(f'<text x="{x:.2f}" y="{y:.2f}" fill="{colour}" font-size="{size}" '
                   f'font-weight="{weight}" text-anchor="{anchor}">{escape(value)}</text>')

    def line(coords: list[tuple[float, float]], color: str, width: float = 1) -> None:
        points = " ".join(f"{x:.2f},{y:.2f}" for x, y in coords)
        svg.append(f'<polyline points="{points}" fill="none" stroke="{color}" '
                   f'stroke-width="{width}" stroke-linejoin="round"/>')

    label(36, 45, "Interpolation capacity and the cost of shorter chains", 26, weight=700)
    label(36, 75, "The left panel counts residue slots. The right panel includes the cost of the affine intervals.", 16, grey)
    for left in (25, 570):
        svg.append(f'<rect x="{left}" y="100" width="525" height="492" rx="12" fill="white"/>')
    label(48, 135, "01    CM extension degree", 19, weight=700)
    label(48, 161, "Sufficient for every group in the size bound", 14, grey)
    label(592, 135, "02    Leading time constant", 19, weight=700)
    label(592, 161, "Conditional on the manuscript’s cost estimates", 14, grey)
    for x, name, color in ((49, "Prescribed d, g", rust), (263, "Minimum over d, g", teal),
                           (593, "Integer chain", rust), (820, "CM chain", teal)):
        line([(x, 192), (x+25, 192)], color, 3)
        label(x+35, 197, name, 14, color, 700)

    def lx(b: int) -> float:
        return 83+432*(log2(b)-log2(11))/(9-log2(11))

    def ly(e: int) -> float:
        return 455-228*log2(e)/log2(24)

    for e in (1, 2, 3, 5, 8, 12, 20):
        line([(83, ly(e)), (515, ly(e))], grid)
        label(70, ly(e)+5, str(e), 13, grey, anchor="end")
    for b in (11, 16, 32, 64, 128, 256, 512):
        label(lx(b), 479, str(b), 13, grey, anchor="middle")
    steps: list[list[tuple[float, float]]] = [[], []]
    for b in range(11, 513):
        for curve, e in zip(steps, (bound(b, 2).degree, optima(b, 2)[0].degree), strict=True):
            if curve and curve[-1][1] != ly(e):
                curve.append((lx(b), curve[-1][1]))
            curve.append((lx(b), ly(e)))
    for curve, color in zip(steps, (rust, teal), strict=True):
        line(curve, color, 2.7)
    label(297, 506, "Field bits b  ·  both axes logarithmic", 14, grey, anchor="middle")
    label(48, 546, "Degree one first suffices at 393 bits after tuning.", 14, weight=700)
    label(48, 570, "The prescribed rule changes at 409, 418 and 425 bits.", 14, grey)

    def rx(z: float) -> float:
        return 627+432*(z-.2)/.7

    def ry(c: float) -> float:
        return 455-228*(c-2.2)/3.5

    for c in (2.5, 3, 3.5, 4, 4.5, 5, 5.5):
        line([(627, ry(c)), (1059, ry(c))], grid)
        label(616, ry(c)+5, f"{c:g}", 13, grey, anchor="end")
    for i in range(2, 10):
        label(rx(i/10), 479, f"{i/10:g}", 13, grey, anchor="middle")
    for axes, color, name in ((1, rust, "√12"), (2, teal, "√6")):
        z = 1/sqrt(3*axes)
        line([(rx(i/1000), ry(leading_cost(i/1000, axes))) for i in range(200, 901)], color, 3)
        x, y = rx(z), ry(leading_cost(z, axes))
        svg.append(f'<circle cx="{x}" cy="{y}" r="6" fill="{color}" stroke="white" stroke-width="2"/>')
        label(x, y-14, name, 16, color, 700, "middle")
    label(842, 506, "Normalized node size z = log₂ N / Xₙ", 14, grey, anchor="middle")
    label(592, 546, "Left of each minimum, interval work dominates.", 14, weight=700)
    label(592, 570, "Farther right, array scans dominate both schedules.", 14, grey)
    svg.append("</svg>")
    return "\n".join(svg)+"\n"


if __name__ == "__main__":
    Path(__file__).with_name("frontier.svg").write_text(chart(), encoding="utf-8")
