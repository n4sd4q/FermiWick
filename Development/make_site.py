"""Writes index.html, the website of FermiWick (GitHub Pages serves the main branch: https://n4sd4q.github.io/FermiWick/), from
README.md, FermiWick/PacletInfo.wl, CITATION.cff and the PDFs, which state every fact on it. How the page is made and how it looks
is common to the packages: family_site.py, family.css, fonts.css and palette.json are copies of the files of the hub
(https://github.com/n4sd4q/n4sd4q.github.io, design/). The pictures are those of the README (readme_pictures.py, make_readme_picture.py).

The second page, functions.html, says what each function does: the usage messages of the kernel, in the groups of its comments.

    python3 Development/make_site.py            # writes index.html and functions.html (needs pdflatex and pdftocairo, for the formulas)
    python3 Development/make_site.py --check    # exits with 1 if they are not what the sources give
"""
import os

import family_site

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
KERNELS = ["FermiWick/Kernel/%s.wl" % f for f in ("FermiWick", "Gutzwiller", "Fock")]      # the files of the usage messages

if __name__ == "__main__":
    page = family_site.package_page(ROOT, "FermiWick", info="FermiWick/PacletInfo.wl", axis="75%",
                                    kernels=KERNELS)
    family_site.write(page, os.path.join(ROOT, "index.html"))
    family_site.write(family_site.functions_page(ROOT, "FermiWick", KERNELS), os.path.join(ROOT, "functions.html"))
