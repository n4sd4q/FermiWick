"""Writes index.html, the website of FermiWick (GitHub Pages serves the main branch: https://n4sd4q.github.io/FermiWick/), from
the sources of every fact on it: README.md (the opening with its example, what it does, the first example, installation, the
documents, checks, related software), FermiWick/PacletInfo.wl (version, requirement, license), CITATION.cff (date, how to
cite), the PDFs (pages). What the sites of the packages have in common is in family_site.py, family.css, fonts.css and
palette.json, copies of the files of the hub (https://github.com/n4sd4q/n4sd4q.github.io, design/).

    python3 Development/make_site.py            # writes index.html (needs pdflatex and pdftocairo, for the formulas)
    python3 Development/make_site.py --check    # exits with 1 if index.html is not what the sources give
"""
import os
import re

import family_site as family
from family_site import blocks, esc, inline, need, one_line, typographic

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NAME = "FermiWick"
REPO = "%s/%s" % (family.OWNER, NAME)
SITE = family.HUB + NAME + "/"
SHOWCASE, MANUAL = "Showcase/FermiWick_Showcase.pdf", "Documentation/FermiWick_Manual.pdf"


def read(*path):
    with open(os.path.join(ROOT, *path), encoding="utf-8") as fh:
        return fh.read()


def picture(chunk):
    """A picture of the README written into the page (they are drawn by make_readme_picture.py): the contractions take the
    colour of the package. In a narrow window its lines are set one under the other (the file ..._narrow.svg)."""
    src, alt, _ = family.image_of(chunk)
    narrow = src.replace(".svg", "_narrow.svg")
    return ('<div class="wide">%s</div><div class="narrow" aria-hidden="true">%s</div>'
            % (family.drawing(read(*src.split("/")), src, alt), family.drawing(read(*narrow.split("/")), narrow, alt)))


def session(items, notebook, link, formulas):
    """Paragraphs, and code blocks each with the formula or the picture that the README shows after it, as cells of a notebook."""
    out, k = [], 0
    while k < len(items):
        kind = items[k][0]
        if kind == "code":
            after = items[k + 1] if k + 1 < len(items) else ("",)
            result = (formulas.add(after[1], True) if after[0] == "math" else
                      picture(after[1]) if after[0] == "html" and "<img" in after[1] else None)
            out.append(notebook.cell(items[k][2], result))
            k += 1 if result is None else 2
            continue
        if kind == "p":
            out.append("<p>%s</p>" % inline(items[k][1], link, formulas))
        k += 1
    return "\n".join(out)


def build():
    readme = family.Readme(os.path.join(ROOT, "README.md"))
    paclet, cff = read(NAME, "PacletInfo.wl"), read("CITATION.cff")
    link = family.Links(REPO, SITE, {"installation": "install"})
    names = family.usage_names(*(read(NAME, "Kernel", f) for f in ("FermiWick.wl", "Fock.wl", "Gutzwiller.wl")))
    formulas, copyable = family.Formulas(), family.Copyable(names)
    css, colours = family.stylesheet(NAME)

    # the facts
    version = need(r'"Version" -> "([^"]+)"', paclet, "the version").group(1)
    requirement = need(r'"WolframVersion" -> "([\d.]+)\+"', paclet, "the Wolfram version").group(1)
    license_ = need(r'"License" -> "([^"]+)"', paclet, "the license").group(1)
    date = need(r"date-released: (\S+)", cff, "the release date").group(1)
    tests = need(r"RunTests\.wls`, (\d+) tests\)", readme.section("Checks"), "the number of tests").group(1)
    pages = {pdf: family.pdf_pages(os.path.join(ROOT, pdf)) for pdf in (SHOWCASE, MANUAL)}

    # the opening of the README: the sentence that says what the package is, an example with its result, the demo
    head = blocks(readme.head)
    tagline, about = need(r"^(.+?): (.+?)\.?$", next(b[1] for b in head if b[0] == "p"), "the first sentence").groups()
    example = next(k for k, b in enumerate(head) if b[0] == "code")
    opening = family.Notebook(names)
    load = opening.cell('Needs["%s`"]' % NAME)
    first = opening.cell(head[example][2], picture(head[example + 1][1]), axis="75%")      # the line of the formula in the picture
    note, lead = [b[1] for b in head if b[0] == "p"][1:3]
    demo = need(r'alt="Preview of the\s+demo video: ([^"]+)"', readme.head, "the preview of the demo").group(1)
    install_line = need(r"```mathematica\n(PacletInstall\[.*?\])\n```", readme.section("Installation"), "the install line").group(1)

    # what it does: "- Name: what it is"
    what = blocks(readme.section("What it does"))
    items = [need(r"^(.+?): (.*)$", i, "a name in What it does").groups() for i in next(b[1] for b in what if b[0] == "list")]
    capital = lambda text: text[:1].upper() + text[1:]
    does = family.rows([(inline(name, link), inline(capital(text), link, formulas)) for name, text in items])
    after = "".join("<p>%s</p>" % inline(b[1], link, formulas) for b in what if b[0] == "p")

    example = session(blocks(readme.section("A first example")), family.Notebook(names), link, formulas)
    install = "\n".join(copyable(b[2], "this line") if b[0] == "code" else "<p>%s</p>" % inline(b[1], link, formulas)
                        for b in blocks(readme.section("Installation")) if b[0] in ("code", "p"))

    # the documents: the table of the README, without the row of the website itself
    documents = []
    for name, url, text in re.findall(r"^\| \[(.+?)\]\((.+?)\)(?: \(PDF\))? \| (.+?) \|$", readme.section("Documentation"), re.M):
        target = link(url)
        if url != SITE:
            kind = ("PDF, %d pages" % pages[target] if target in pages else "Notebook" if url.endswith(".wl") else
                    "On GitHub" if "/wiki" in url or url.endswith(".md") else "")
            documents.append(('<a href="%s">%s</a>' % (esc(target), esc(name)), inline(capital(text), link, formulas), kind))

    prose = lambda title: "\n".join("<p>%s</p>" % inline(b[1], link, formulas) for b in blocks(readme.section(title)) if b[0] == "p")
    bibtex = ("@software{africani_fermiwick,\n  author  = {Africani, Nazzareno},\n  title   = {{FermiWick}: %s},\n  version = {%s},\n"
              "  year    = {%s},\n  url     = {%s}\n}" % (need(r'title: "FermiWick: (.*?)"', cff, "the title").group(1), version, date[:4], REPO))

    body = f"""{family.top([("What it does", "#what"), ("Example", "#example"), ("Install", "#install"), ("Documentation", "#docs"), ("Cite", "#cite")],
                           [("All packages", family.HUB), ("GitHub", REPO)])}
<main id="main">
<div class="opening">
{family.title(NAME, read("Logo", "FermiWick_logo_white.svg"))}
<p class="tagline">{esc(tagline)}</p>
<p class="about">{esc(typographic(about))}</p>
<div class="cells">{load}{first}</div>
<p class="note">{inline(note, link, formulas)}</p>
<div class="get">{copyable(install_line, "the line that installs the package")}</div>
<ul class="links"><li><a href="{SHOWCASE}">Showcase</a> (PDF, {pages[SHOWCASE]} pages)</li><li><a href="{MANUAL}">Manual</a> (PDF, {pages[MANUAL]} pages)</li><li><a href="{REPO}">Source on GitHub</a></li></ul>
<p class="facts">Version {version}, {family.long_date(date)}. Mathematica {requirement} or later. <a href="{REPO}/tree/main/Tests">{tests} tests</a> pass. License {license_}.</p>
</div>
{family.film("Media/demo_poster.png", "One session: " + esc(typographic(one_line(demo))) + ".")}
<section id="what"><h2>What it does</h2>
<div class="text"><p>{inline(lead, link, formulas)}</p></div>
{does}
<div class="text after">{after}</div></section>
<section id="example"><h2>A first example</h2>
<div class="flow">{example}</div></section>
<section id="install"><h2>Installation</h2>
<div class="flow">{install}</div></section>
<section id="docs"><h2>Documentation</h2>
{family.rows(documents, "documents")}</section>
<section id="checks"><h2>Checks</h2>
<div class="text">{prose("Checks")}</div></section>
<section id="related"><h2>Related software</h2>
<div class="text">{prose("Related software")}</div></section>
<section id="cite"><h2>How to cite</h2>
<div class="text"><p>If you use {NAME} in published work, please cite it (<a href="{REPO}/blob/main/CITATION.cff">CITATION.cff</a>):</p></div>
{copyable(bibtex, "the BibTeX entry")}</section>
</main>
<footer class="foot"><p>{NAME} is written by Nazzareno Africani, SISSA, Trieste. <a href="{REPO}/blob/main/CHANGELOG.md">Changelog</a>, <a href="{REPO}/issues">issues</a>, <a href="{family.HUB}">all the packages</a>.</p>
<p>{inline(re.sub(r" Author: .*$", "", one_line(readme.section("License"))), link, formulas)}</p></footer>"""

    title = "%s: %s" % (NAME, tagline)
    comment = ("The website of FermiWick, written by Development/make_site.py from README.md, FermiWick/PacletInfo.wl, CITATION.cff and the\n"
               "     PDFs, with the common look of the packages: edit those, then run python3 Development/make_site.py.")
    return family.page(title, "%s. %s." % (title, about), SITE, family.icon_link(ROOT, "Logo", "FermiWick_logo_small.svg"), css, colours,
                       formulas.fill(body), comment)


if __name__ == "__main__":
    family.write(build(), os.path.join(ROOT, "index.html"))
