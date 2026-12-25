"""The figures of the showcase, as TikZ pictures in figures/, from the numbers that its examples compute (examples/NAME.dat, written by Development/run_examples.wl).

    python3 make_figures.py

The spectral function takes hours in Mathematica and is not computed with the document: its numbers and its map are those of the website, in the repository of the common site
(github.com/n4sd4q/n4sd4q.github.io, a folder next to that of this package)."""
import ast
import json
import shutil
from math import log, log10, pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures"
SITE = HERE.parents[1] / "n4sd4q.github.io/design/layouts/content/fermiwick/data"
data = lambda name: ast.literal_eval((HERE / "examples" / (name + ".dat")).read_text(encoding="utf-8"))


class Panel:
    """A frame with its axes: x and y are the ranges, the corner is its lower left one, in centimetres."""
    def __init__(self, corner, size, x, y):
        self.corner, self.size, self.x, self.y = corner, size, x, y
        self.code = [r"\draw[line width=0.4pt, black!55] (%.3f,%.3f) rectangle +(%.3f,%.3f);" % (*corner, *size)]

    def at(self, x, y):
        return tuple(c + s * (v - a) / (b - a) for c, s, v, (a, b) in zip(self.corner, self.size, (x, y), (self.x, self.y)))

    def ticks(self, x=(), y=()):
        """Ticks as (value, label)."""
        for v, label in x:
            a, b = self.at(v, self.y[0]); self.code.append(r"\draw[line width=0.4pt, black!55] (%.3f,%.3f) -- +(0,-0.09); \node[below, inner sep=2.5pt] at (%.3f,%.3f) {%s};" % (a, b, a, b - 0.09, label))
        for v, label in y:
            a, b = self.at(self.x[0], v); self.code.append(r"\draw[line width=0.4pt, black!55] (%.3f,%.3f) -- +(-0.09,0); \node[left, inner sep=2.5pt] at (%.3f,%.3f) {%s};" % (a, b, a - 0.09, b, label))

    def labels(self, x="", y="", left=0.95):
        (a, b), (w, h) = self.corner, self.size
        self.code.append(r"\node[below] at (%.3f,%.3f) {%s}; \node[rotate=90] at (%.3f,%.3f) {%s};" % (a + w / 2, b - 0.42, x, a - left, b + h / 2, y))

    def line(self, x, y, style):
        self.code.append(r"\draw[%s] %s;" % (style, " -- ".join("(%.3f,%.3f)" % self.at(*p) for p in zip(x, y))))

    def points(self, x, y, colour):
        self.code += [r"\fill[%s] (%.3f,%.3f) circle (0.055);" % (colour, *self.at(*p)) for p in zip(x, y)]

    def text(self, x, y, words, options=""):
        self.code.append(r"\node[inner sep=1.5pt, %s] at (%.3f,%.3f) {%s};" % (options, *self.at(x, y), words))


def write(name, *panels, extra=""):
    (OUT / (name + ".tex")).write_text("%% drawn by make_figures.py\n\\begin{tikzpicture}[font=\\small, line cap=round, line join=round]\n%s\n%s\\end{tikzpicture}%%\n"
                                       % ("\n".join("\n".join(p.code) for p in panels), extra), encoding="utf-8")


def spectral():
    """A(k, w) on the path Gamma - X - M - Gamma, and the density of states on the same axis of the energies."""
    shutil.copy(SITE / "bands.png", OUT / "spectral.png")
    levels = {tuple(m["k"]): (np.array(m["poles"]), np.array(m["weights"])) for m in json.loads((SITE / "bands.json").read_text())}
    w = np.linspace(-9, 9, 361); images = lambda x, y: len({(a % 32, b % 32) for s in (1, -1) for t in (1, -1) for a, b in ((s * x, t * y), (t * y, s * x))})
    wedge = [(n, m) for n in range(0, 17, 2) for m in range(0, n + 1, 2)]
    dos = sum(images(*k) * (levels[k][1] * 0.15 / pi / ((w[:, None] - levels[k][0]) ** 2 + 0.15 ** 2)).sum(1) for k in wedge) / 256
    band = Panel((0, 0), (8.2, 6.2), (0, 2 + sqrt(2)), (-9, 9)); side = Panel((8.6, 0), (2.4, 6.2), (-0.012, 1.06 * dos.max()), (-9, 9))
    band.code.insert(0, r"\node[anchor=south west, inner sep=0pt] at (0,0) {\includegraphics[width=8.2cm, height=6.2cm]{figures/spectral.png}};")
    band.ticks([(0, r"$\Gamma$"), (1, "$X$"), (2, "$M$"), (2 + sqrt(2), r"$\Gamma$")], [(v, "$%d$" % v) for v in (-5, 0, 5)])
    for k in (1, 2):
        band.line((k, k), (-9, 9), "white, opacity=0.45, line width=0.4pt")
    band.code.append(r"\node[rotate=90] at (-0.95,3.1) {$\omega/t$}; \node[above] at (4.1,6.2) {$A(\mathbf k,\omega)$}; \node[above] at (9.8,6.2) {$\rho(\omega)$};")
    side.code.insert(0, r"\fill[accent!25] %s -- %s -- %s -- cycle;" % ("(%.3f,%.3f)" % side.at(0, -9), " -- ".join("(%.3f,%.3f)" % side.at(*p) for p in zip(dos, w)), "(%.3f,%.3f)" % side.at(0, 9)))
    side.line(dos, w, "accent, line width=0.7pt"); write("spectral", band, side)


def stripes():
    holes, spins = np.array(data("stripes")).T
    x = np.arange(1, 17); p = Panel((0, 0), (10.5, 5.0), (0.4, 16.6), (-0.42, 0.42))
    p.line((0.4, 16.6), (0, 0), "black!25, line width=0.4pt")
    p.ticks([(v, "$%d$" % v) for v in (1, 4, 8, 12, 16)], [(-0.4, "$-0.4$"), (-0.2, "$-0.2$"), (0, "$0$"), (0.2, "$0.2$"), (0.4, "$0.4$")]); p.labels("$x$", left=0)
    for y, colour in ((spins, "accent"), (holes, "black!75")):
        p.line(x, y, colour + ", line width=0.7pt"); p.points(x, y, colour)
    p.text(3.6, -0.2, r"$(-1)^{x+1}\langle S^z\rangle$", "accent, anchor=west"); p.text(12.5, 0.335, r"holes, $1-\langle n\rangle$", "black!75"); p.code = [c.replace(r"\node[rotate=90] at (-0.000,2.500) {};", "") for c in p.code]
    write("stripes", p)


def heat():
    values = data("heat"); T = 10 ** (np.arange(51) * 0.05 - 1.5); x = np.log10(T)
    left = Panel((0, 0), (6.3, 4.6), (-1.5, 1), (-0.015, 0.72)); right = Panel((8.1, 0), (6.3, 4.6), (-1.5, 1), (-0.035, 1.55))
    styles = {4: "accent!55", 8: "accent", 12: "black"}
    for v, u in zip(values, (4, 8, 12)):
        left.line(x, v[0], styles[u] + ", line width=0.8pt"); right.line(x, v[1], styles[u] + ", line width=0.8pt")
    for y, name in ((log(2), r"$\log2$"), (log(4), r"$\log4$")):
        right.line((-1.5, 1), (y, y), "black!45, line width=0.4pt, dash pattern=on 2pt off 2pt"); right.text(-1.45, y, name, "anchor=south west, black!70")
    key = "".join(r"\draw[%s, line width=0.8pt] (%.2f,5.05) -- +(0.55,0); \node[anchor=west, inner sep=3pt] at (%.2f,5.05) {$U=%dt$};" % (styles[u], x0, x0 + 0.55, u) for x0, u in ((4.3, 4), (6.5, 8), (8.7, 12)))
    ticks = [(log10(v), "$%s$" % n) for v, n in ((0.1, "0.1"), (1, "1"), (10, "10"))]
    left.ticks(ticks, [(v, "$%s$" % v) for v in (0, 0.2, 0.4, 0.6)]); right.ticks(ticks, [(v, "$%s$" % v) for v in (0, 0.5, 1)])
    left.labels("$T/t$", "$C/L$"); right.labels("$T/t$", "$S/L$")
    write("heat", left, right, extra=key + "\n")


def light():
    half, doped = data("light"); w = np.arange(241) * 0.05
    p = Panel((0, 0), (10.5, 5.6), (0, 12), (-0.08, 4.7))
    p.line(w, doped, "accent!60, line width=0.8pt"); p.line(w, half, "black, line width=0.8pt")
    p.ticks([(v, "$%d$" % v) for v in (0, 4, 8, 12)], [(v, "$%s$" % v) for v in (0, 2, 4)]); p.labels(r"$\omega/t$", r"$\mathrm{Re}\,\sigma(\omega)\ \ [e^2a/\hbar]$")
    p.text(5.95, 1.25, "half filled", "black"); p.text(0.45, 4.1, "two holes", "accent!70, anchor=west")
    write("light", p)


OUT.mkdir(exist_ok=True)
for draw in (spectral, stripes, heat, light):
    draw()
