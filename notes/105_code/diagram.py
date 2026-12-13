"""Print the marked diagram as SVG. Run python3 -m notes.105_code.diagram."""
from importlib import import_module

orbits = import_module("notes.105_code.orbits")


def diagram():
    E = orbits.Curve.j0(79, 3)
    R = orbits.psi(E, (39, 25))
    X = R
    print('''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 372" role="img" aria-labelledby="title desc">
<title id="title">Two doubling orbits interleaved by H</title>
<desc id="desc">Horizontal arrows double. Following the dark arrows from R reaches P after five steps. The large projection repeats at step 16 with a different orientation.</desc>
<defs>
<marker id="arrow" markerWidth="7" markerHeight="7" refX="6" refY="3" orient="auto"><path d="M0 0L6 3L0 6Z" fill="#35405a"/></marker>
<g id="down" stroke="#35405a" stroke-width="2.2" marker-end="url(#arrow)"><path d="M0 0v56" /></g>
</defs>
<rect width="1120" height="372" fill="#fafaf7"/>
<g font-family="sans-serif" fill="#202d43">
<text x="30" y="36" font-size="23" font-weight="bold">Two doubling orbits, one alternating walk</text>
<text x="30" y="64" font-size="16">Follow the dark arrows for H. Each horizontal arrow doubles the point.</text>
<text x="1090" y="36" text-anchor="end" font-size="15">Large number = c</text>
<text x="1090" y="60" text-anchor="end" font-size="15">Small number = d</text>
<g text-anchor="middle">''')
    for j in range(18):
        col, row = divmod(j, 2)
        c, d = orbits.tangent.encode(E, X)
        color, pale = [("#076956", "#e0f3eb"), ("#984405", "#ffe9d4")][row]
        x, y = 80 + 120*col, 139 + row*134
        label = {0: "0  ·  R", 1: "1  ·  Q", 5: "5  ·  P"}.get(j, str(j))
        dash = ' stroke-dasharray="5 3"' if col == 8 else ""
        print(f'<g transform="translate({x} {y})" fill="{color}">')
        if col < 8:
            print(f'<path d="M37 0h42m-8 -5l8 5 -8 5" stroke="{color}" stroke-width="2" fill="none"/>')
        if not row:
            print('<use href="#down" y="38"/>')
            if col < 8:
                print('<path d="M30 105L90 29" stroke="#35405a" stroke-width="2.2" marker-end="url(#arrow)"/>')
        print(f'<rect x="-35" y="-36" width="70" height="72" rx="13" fill="{pale}" stroke="{color}" stroke-width="2"{dash}/>')
        print(f'<text y="-3" font-size="27" font-weight="bold">{c}</text>')
        print(f'<text y="21" font-size="17">{d}</text>')
        print(f'<text y="{58 if row else -46}" font-size="15" font-weight="bold">{label}</text></g>')
        X = orbits.half_step(E, X)
    print('''</g><text x="560" y="359" text-anchor="middle" font-size="16">After 16 steps the projection repeats. The orientation changes from 6 to 65 at c = 67.</text>
</g></svg>''')


if __name__ == "__main__":
    diagram()
