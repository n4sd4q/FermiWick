"""Draws the picture of Wick's theorem of the README and of the website from Documentation/readme/wick.tex (the output of
WickTeX computed for the showcase): Documentation/readme_wick.svg on one line, and Documentation/readme_wick_narrow.svg with
its terms one under the other, which the website shows in a narrow window. pdflatex, then pdftocairo -svg; the ink is in the
colour of GitHub's text and the lines of the contractions in the colour of the package, in its light and dark themes. The
website writes the same files into the page without that style, and gives them its own colours.
    python3 Development/make_readme_picture.py"""
import json
import os
import re
import subprocess
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "Documentation", "readme")
with open(os.path.join(ROOT, "Development", "palette.json"), encoding="utf-8") as fh:
    palette = json.load(fh)
colours = next(c for c in palette["FermiWick"] if c["label"] == palette["chosen"]["FermiWick"])
STYLE = ("<style>svg { color: #1f2328; } .contraction { stroke: %s; stroke-width: 0.6; } @media (prefers-color-scheme: dark) "
         "{ svg { color: #e6edf3; } .contraction { stroke: %s; } }</style>" % (colours["accent"], colours["tint"]))


def draw(tex, name):
    """Typesets a LaTeX document in the folder of wick.tex and writes its page as Documentation/NAME."""
    with tempfile.TemporaryDirectory() as tmp:
        with open(os.path.join(tmp, "picture.tex"), "w", encoding="utf-8") as fh:
            fh.write(tex)
        for _ in range(2):      # simpler-wick places the contractions on the second run (TikZ, remember picture)
            run = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "-output-directory", tmp,
                                  os.path.join(tmp, "picture.tex")], cwd=SRC, capture_output=True, text=True, errors="replace")
            if run.returncode:
                raise SystemExit("pdflatex failed on %s:\n%s" % (name, run.stdout[-1500:]))
        subprocess.run(["pdftocairo", "-svg", os.path.join(tmp, "picture.pdf"), os.path.join(tmp, "picture.svg")], check=True)
        with open(os.path.join(tmp, "picture.svg"), encoding="utf-8") as fh:
            svg = fh.read()
    svg = re.sub(r'(fill|stroke)="rgb\(0%, 0%, 0%\)"', r'\1="currentColor"', svg)
    if re.search(r"rgb\(\d", svg):
        raise SystemExit("a colour other than black is left in the picture")
    # the only lines of the picture are the contractions
    svg = re.sub(r'<path fill="none" stroke-width="[\d.]+"([^>]*) stroke="currentColor"', r'<path class="contraction" fill="none"\1', svg)
    svg = re.sub(r"(<svg[^>]*>)", r"\1\n" + STYLE, svg, count=1)
    with open(os.path.join(ROOT, "Documentation", name), "w", encoding="utf-8") as fh:
        fh.write(svg)
    print("written Documentation/%s, %d contractions" % (name, svg.count('class="contraction"')))


with open(os.path.join(SRC, "wick.tex"), encoding="utf-8") as fh:
    wide = fh.read()
with open(os.path.join(ROOT, "Showcase", "examples", "wicktex_typeset.tex"), encoding="utf-8") as fh:
    left, *terms = re.split(r"(?= = )|(?= \+ \\wick)", fh.read().strip())
draw(wide, "readme_wick.svg")
lines = r" \\[4pt] ".join("&" + t.strip().replace("=", "= {}", 1).replace("+ ", "+ {}", 1) if k else "&" + t for k, t in enumerate([left] + terms))
draw(wide.replace(r"$\displaystyle\wicktheorem$", r"$\displaystyle\begin{aligned}[t]%s\end{aligned}$" % lines), "readme_wick_narrow.svg")
