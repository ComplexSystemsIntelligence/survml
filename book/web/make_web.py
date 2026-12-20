# ruff: noqa: E501
"""Build the web edition of the book from the LaTeX source (pandoc + MathJax).

Every chapter is converted with pandoc from the same LaTeX files as the PDF.
Before the conversion the book's own macros are resolved: figures of the
example scripts become SVG images (converted from book/figures/*.pdf), code
listings are cut from the example scripts, TikZ figures and algorithm boxes are
compiled with XeLaTeX into SVG pictures, and every cross-reference and
citation receives the number it has in the PDF (read from main.aux), so the
web edition and the PDF agree. The pages are laid out as a reading site in the
look of the survml documentation: one page per chapter, the table of contents
on the left, the sections on the right, previous/next links, the bibliography
on its own page, and next to every figure of an example script links that open
the script in the gallery and as a notebook in Google Colab.

Requirements: book/main.aux and main.bbl of a PDF build, book/figures
(python book/build_figures.py), cover/cover.pdf, pandoc, xelatex with the
fonts of the book, poppler-utils (pdftocairo), beautifulsoup4.

Usage: python book/web/make_web.py  ->  book/_build_web/site/ (served as /book/)
"""

from __future__ import annotations

import html
import os
import pathlib
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

from bs4 import BeautifulSoup

HERE = pathlib.Path(__file__).resolve().parent
BOOK = HERE.parent
ROOT = BOOK.parent
STAGE = BOOK / "_build_web"
SITE = STAGE / "site"
REPO = "ComplexSystemsIntelligence/survml"
COLAB = f"https://colab.research.google.com/github/{REPO}/blob/gh-pages/notebooks/auto_examples"
TITLE = "Integrated Survival Analysis and Machine Learning in Python"
SUBTITLE = "The survml toolbox"
AUTHORS = "Róbert Csalódi, János Abonyi"
VERSION, DATE = "1.0", "December 2026"

CHAPTERS = [  # file, number shown, numbering offset (None = unnumbered)
    ("00_preface", "", None),
    ("01_introduction", "1", 0), ("02_foundations", "2", 1), ("03_mixtures", "3", 2), ("04_itemsets", "4", 3),
    ("05_sequences", "5", 4), ("06_competing", "6", 5), ("07_beyond", "7", 6), ("08_durations", "8", 7),
    ("A_api", "A", None), ("B_software", "B", None), ("C_examples", "C", None),
]

# --------------------------------------------------------------------------- numbers from the PDF build
def read_aux():
    labels, cites = {}, {}
    for line in (BOOK / "main.aux").read_text(encoding="utf-8", errors="replace").splitlines():
        m = re.match(r"\\newlabel\{([^}@]+)\}\{\{([^}]*)\}", line)
        if m:
            labels[m.group(1)] = m.group(2)
        m = re.match(r"\\bibcite\{([^}]+)\}\{\{(\d+)\}", line)
        if m:
            cites[m.group(1)] = m.group(2)
    return labels, cites


LABELS, CITES = {}, {}
LABEL_PAGE: dict[str, str] = {}
NAMES = {"fig": ("figure", "figures"), "sec": ("section", "sections"), "ch": ("chapter", "chapters"),
         "alg": ("algorithm", "algorithms"), "tab": ("table", "tables"), "app": ("appendix", "appendices"),
         "eq": ("eq.", "eqs.")}


def ref_text(keys: list[str], capital: bool, with_name: bool = True) -> str:
    parts = []
    kind = keys[0].split(":")[0]
    for k in keys:
        num = LABELS.get(k, "??")
        if k.startswith("eq:"):
            parts.append(f"({num})")
        else:
            parts.append(f"\\hyperref[{k}]{{{num}}}")
    joined = parts[0] if len(parts) == 1 else ", ".join(parts[:-1]) + " and " + parts[-1]
    if not with_name or kind not in NAMES:
        return joined
    name = NAMES[kind][0 if len(keys) == 1 else 1]
    if capital:
        name = name[0].upper() + name[1:]
    return f"{name}~{joined}"


# --------------------------------------------------------------------------- standalone pictures
STANDALONE = r"""\documentclass[border=4pt,varwidth=13.5cm]{standalone}
\usepackage{fontspec}
\setmainfont{IBMPlexSerif-Regular.otf}[BoldFont=IBMPlexSerif-SemiBold.otf, ItalicFont=IBMPlexSerif-Italic.otf, Scale=0.92]
\setmonofont{IBMPlexMono-Regular.otf}[Scale=0.86]
\usepackage{amsmath}
\usepackage{unicode-math}
\setmathfont{IBMPlexMath-Regular.otf}[Scale=0.92]
\def\fcfontspec{1}
\usepackage{xcolor,graphicx,tikz,adjustbox}
\usetikzlibrary{arrows.meta,positioning,shapes.geometric,calc,fit,backgrounds,decorations.pathreplacing,matrix,fadings,bending}
\usepackage[plain,vlined,linesnumbered]{algorithm2e}
\DontPrintSemicolon
\input{brand}
\newcommand{\code}[1]{\texttt{#1}}
\providecommand{\cref}[1]{#1}
\providecommand{\Cref}[1]{#1}
%MACROS%
%TIKZSTYLES%
\begin{document}
%BODY%
\end{document}
"""


def preamble_parts():
    pre = (BOOK / "preamble.tex").read_text(encoding="utf-8")
    a = pre.index("% --- notation macros")
    b = pre.index("\\newcommand{\\norm}")
    macros = pre[a:b] + "\\newcommand{\\norm}[1]{\\left\\lVert #1 \\right\\rVert}\n\\newcommand{\\abs}[1]{\\left\\lvert #1 \\right\\rvert}\n"
    macros = macros.replace(r"\bm{", r"\symbfit{")
    styles = "".join(m.group(0) for m in re.finditer(r"\\tikzset\{.*?\n\}\n", pre, re.S))
    return macros, styles


def compile_picture(job):
    name, body, macros, styles = job
    out = STAGE / "pics" / f"{name}.svg"
    work = STAGE / "pics" / name
    work.mkdir(parents=True, exist_ok=True)
    shutil.copy(BOOK / "cover" / "brand.tex", work)
    tex = STANDALONE.replace("%MACROS%", macros).replace("%TIKZSTYLES%", styles).replace("%BODY%", body)
    (work / "p.tex").write_text(tex, encoding="utf-8")
    env = dict(os.environ, OSFONTDIR=str(pathlib.Path.home() / ".fonts"))
    subprocess.run(["xelatex", "-interaction=nonstopmode", "p.tex"], cwd=work, env=env,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if not (work / "p.pdf").exists():
        print(f"warning: picture {name} failed")
        return
    subprocess.run(["pdftocairo", "-svg", str(work / "p.pdf"), str(out)], check=True)


# --------------------------------------------------------------------------- LaTeX preprocessing
def find_env(text, env):
    """Yield (start, end, inner) of \\begin{env}...\\end{env} (non-nested)."""
    pat = re.compile(r"\\begin\{" + re.escape(env) + r"\}(.*?)\\end\{" + re.escape(env) + r"\}", re.S)
    return list(pat.finditer(text))


def brace_arg(text, i):
    """Content of the {...} group starting at text[i] == '{' and the index after it."""
    assert text[i] == "{", text[i:i + 30]
    depth = 0
    for j in range(i, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[i + 1:j], j + 1
    raise ValueError("unbalanced braces")


def snippet(path, name):
    lines = (ROOT / path).read_text(encoding="utf-8").splitlines()
    out, on = [], False
    for ln in lines:
        if re.match(rf"\s*# \[snippet:{re.escape(name)}\]", ln):
            on = True
            continue
        if re.match(rf"\s*# \[/snippet:{re.escape(name)}\]", ln):
            break
        if on:
            out.append(ln)
    return "\n".join(out)


def preprocess(stem, text, pictures, macros, styles):
    # algorithm boxes -> pictures
    def alg(m):
        title, k = brace_arg(m.group(0), len("\\begin{algobox}"))
        label, k2 = brace_arg(m.group(0), k)
        body = m.group(0)[k2:-len("\\end{algobox}")]
        body = re.sub(r"\\eqref\{([^}]+)\}", lambda q: f"({LABELS.get(q.group(1), '??')})", body)
        body = re.sub(r"\\(C|c)ref\{([^}]+)\}", lambda q: ref_text([x.strip() for x in q.group(2).split(",")], q.group(1) == "C").replace("\\hyperref", "").replace("~", " "), body)
        body = re.sub(r"\[([a-z]+:[^]]+)\]\{", "{", body)
        body = re.sub(r"\\ref\{([^}]+)\}", lambda q: LABELS.get(q.group(1), "??"), body)
        name = f"{stem}-alg-{label.replace(':', '-')}"
        num = LABELS.get(f"alg:{label}", "")
        pic = (f"{{\\fontsize{{10}}{{12.5}}\\selectfont"
               f"\\begin{{algorithm}}[H]{body}\\end{{algorithm}}}}")
        pictures.append((name, pic, macros, styles))
        return (f"\n\n@@ALGO {label}@@\n\n\\begin{{figure}}\n\\includegraphics{{pics/{name}.svg}}\n"
                f"\\caption{{Algorithm {num}. {title}}}\n\\end{{figure}}\n\n")
    text = re.sub(r"\\begin\{algobox\}.*?\\end\{algobox\}", alg, text, flags=re.S)
    # TikZ pictures -> pictures
    count = [0]

    def tikz(m):
        count[0] += 1
        name = f"{stem}-tikz-{count[0]}"
        pictures.append((name, m.group(0), macros, styles))
        return f"\\includegraphics{{pics/{name}.svg}}"
    text = re.sub(r"\\begin\{adjustbox\}\{[^}]*\}\s*", "", text)
    text = text.replace("\\end{adjustbox}", "")
    text = re.sub(r"\\begin\{tikzpicture\}.*?\\end\{tikzpicture\}", tikz, text, flags=re.S)
    # figures of the example scripts
    def exfig(m):
        s = m.group(0)
        k = len("\\exfig")
        if s[k] == "[":
            k = s.index("]", k) + 1
        path, k = brace_arg(s, k)
        if k < len(s) and s[k] == "[":
            depth, j = 0, k
            while True:
                depth += s[j] == "["
                depth -= s[j] == "]"
                j += 1
                if depth == 0:
                    break
            k = j
        cap, k = brace_arg(s, k)
        label, k = brace_arg(s, k)
        return (f"\\begin{{figure}}\n\\includegraphics{{figures/{path}.svg}}\n\\caption{{{cap}}}\\label{{fig:{label}}}\n"
                f"\\end{{figure}}")
    out, i = [], 0
    for m in re.finditer(r"\\exfig", text):
        if m.start() < i:
            continue
        # find the extent: \exfig[opt]{p}[short]{cap}{label}
        s = text[m.start():]
        k = len("\\exfig")
        if s[k] == "[":
            k = s.index("]", k) + 1
        _, k = brace_arg(s, k)
        if s[k] == "[":
            depth, j = 0, k
            while True:
                depth += s[j] == "["
                depth -= s[j] == "]"
                j += 1
                if depth == 0:
                    break
            k = j
        _, k = brace_arg(s, k)
        _, k = brace_arg(s, k)
        out.append(text[i:m.start()])
        out.append(exfig(type("M", (), {"group": lambda self, _=0, s=s[:k]: s})()))
        i = m.start() + k
    out.append(text[i:])
    text = "".join(out)
    # code listings from the example scripts
    text = re.sub(r"\\pysnippet\{([^}]*)\}\{([^}]*)\}",
                  lambda m: "\n\\begin{lstlisting}[language=Python]\n" + snippet(m.group(1), m.group(2)) + "\n\\end{lstlisting}\n",
                  text)
    # boxes -> markers turned into <div> after pandoc
    def box(kind, default):
        def f(m):
            title = ""
            rest = m.group(0)
            k = len(f"\\begin{{{kind}}}")
            if kind != "roadmap" and k < len(rest) and rest[k] == "{":
                title, k = brace_arg(rest, k)
            body = rest[k:-len(f"\\end{{{kind}}}")]
            head = default + (f" — {title}" if title else "")
            return f"\n\nBOXSTART{kind}BOXSEP{head}BOXEND\n\n{body}\n\nBOXCLOSE\n\n"
        return f
    for kind, default in (("roadmap", ""), ("summarybox", "In a nutshell"), ("hintbox", "")):
        text = re.sub(r"\\begin\{" + kind + r"\}.*?\\end\{" + kind + r"\}", box(kind, default), text, flags=re.S)
    # numbered captions of figures and tables
    def number_float(m):
        s = m.group(0)
        lab = re.search(r"\\label\{((?:fig|tab):[^}]+)\}", s)
        if not lab or "Algorithm" in s[:200]:
            return s
        num = LABELS.get(lab.group(1), "")
        word = "Figure" if lab.group(1).startswith("fig") else "Table"
        s = re.sub(r"\\caption\[[^\]]*\]\{", r"\\caption{", s, count=1)
        return s.replace("\\caption{", f"\\caption{{{word} {num}. ", 1)
    text = re.sub(r"\\begin\{(figure|table)\}.*?\\end\{\1\}", number_float, text, flags=re.S)
    # longtables and tabularx -> plain tabular
    def longtable(m):
        s = m.group(0)
        cap = re.search(r"\\caption\{(.*?)\}\\label\{([^}]+)\}\\\\", s, re.S)
        caption = ""
        if cap:
            caption = f"\\begin{{table}}\\caption{{Table {LABELS.get(cap.group(2), '')}. {cap.group(1)}}}\\end{{table}}\n"
            s = s.replace(cap.group(0), "")
        s = re.sub(r"\\endfirsthead.*?\\endfoot", "", s, flags=re.S)
        s = s.replace("\\endfirsthead", "").replace("\\endhead", "").replace("\\endfoot", "")
        spec, k = brace_arg(s, len("\\begin{longtable}"))
        ncol = len(re.findall(r"p\{|X|(?<![a-z\\])[lcr](?![a-z])", spec))
        body = s[k:-len("\\end{longtable}")]
        body = body.replace("\\[2pt]", "")
        return caption + f"\\begin{{tabular}}{{{'l' * max(ncol, 1)}}}" + body + "\\end{tabular}"
    text = re.sub(r"\\begin\{longtable\}.*?\\end\{longtable\}", longtable, text, flags=re.S)

    def tabularx(m):
        s = m.group(0)
        _, k = brace_arg(s, len("\\begin{tabularx}"))
        spec, k = brace_arg(s, k)
        ncol = len(re.findall(r"p\{|X|(?<![a-z\\])[lcr](?![a-z])", spec))
        return f"\\begin{{tabular}}{{{'l' * ncol}}}" + s[k:-len("\\end{tabularx}")] + "\\end{tabular}"
    text = re.sub(r"\\begin\{tabularx\}.*?\\end\{tabularx\}", tabularx, text, flags=re.S)
    # equation numbers from the PDF
    text = re.sub(r"\\label\{(eq:[^}]+)\}", lambda m: f"\\tag{{{LABELS.get(m.group(1), '')}}}", text)
    # cross-references and citations
    text = re.sub(r"\\(C|c)ref\{([^}]+)\}", lambda m: ref_text([k.strip() for k in m.group(2).split(",")], m.group(1) == "C"), text)
    text = re.sub(r"\\eqref\{([^}]+)\}", lambda m: f"({LABELS.get(m.group(1), '??')})", text)
    text = re.sub(r"\\ref\{([^}]+)\}", lambda m: f"\\hyperref[{m.group(1)}]{{{LABELS.get(m.group(1), '??')}}}", text)
    text = re.sub(r"\\cite\{([^}]+)\}", lambda m: "[" + ", ".join(
        f"\\href{{references.html#bib-{k.strip()}}}{{{CITES.get(k.strip(), '?')}}}" for k in m.group(1).split(",")) + "]", text)
    # small macros
    text = re.sub(r"\\code\{", r"\\texttt{", text)
    text = re.sub(r"\\Needspace\{[^}]*\}", "", text)
    text = text.replace("\\textdegree", "°").replace("\\enspace", " ").replace("\\hfill", " ")
    text = text.replace("\\noindent", "")
    return text


def run_pandoc(stem, text, offset, macros):
    src = STAGE / "tex" / f"{stem}.tex"
    src.parent.mkdir(exist_ok=True)
    pandoc_macros = macros.replace(r"\symbfit{", r"\boldsymbol{")
    src.write_text(pandoc_macros + "\n" + text, encoding="utf-8")
    args = ["pandoc", str(src), "-f", "latex", "-t", "html5", "--mathjax", "--top-level-division=chapter",
            "--wrap=none"]
    if offset is not None:
        args += ["--number-sections", f"--number-offset={offset}"]
    res = subprocess.run(args, capture_output=True, text=True)
    if res.returncode:
        raise SystemExit(f"pandoc failed on {stem}: {res.stderr}")
    return res.stdout


# --------------------------------------------------------------------------- bibliography
def bibliography_html():
    bbl = (BOOK / "main.bbl").read_text(encoding="utf-8")
    items = re.split(r"\\bibitem", bbl)[1:]
    out = []
    for it in items:
        it = it.split("\\end{thebibliography}")[0]
        key = re.search(r"\{([^{}]+)\}\s*\n", it)
        if not key:
            continue
        k = key.group(1)
        body = it[key.end():]
        body = re.sub(r"\\doi\{([^}]+)\}", lambda m: f"<a href='https://doi.org/{m.group(1)}'>doi:{m.group(1)}</a>", body)
        body = re.sub(r"\\url\{([^}]+)\}", lambda m: f"<a href='{m.group(1)}'>{m.group(1)}</a>", body)
        body = re.sub(r"\\emph\{((?:[^{}]|\{[^{}]*\})*)\}", r"<em>\1</em>", body)
        body = re.sub(r"\\natexlab\{([^}]*)\}", r"\1", body)
        body = body.replace("\\newblock", " ").replace("\\penalty0", "").replace("~", "&nbsp;").replace("--", "–")
        body = body.replace("\\&", "&amp;").replace("{", "").replace("}", "")
        body = re.sub(r"\\[a-zA-Z]+\s*", "", body)
        body = " ".join(body.split())
        out.append(f"<li id='bib-{k}' value='{CITES.get(k, '')}'>{body}</li>")
    return "<h1>Bibliography</h1><ol class='bib'>" + "".join(out) + "</ol>"


# --------------------------------------------------------------------------- layout
def slug(text):
    text = re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-")
    return "-".join(text.split("-")[:5])


def nav_html(pages, current):
    items = []
    for p in pages:
        num = f"<span class='num'>{p['number']}</span>"
        cls = " class='current'" if p["new"] == current else ""
        items.append(f"<li{cls}><a href='{p['new']}'>{num}{html.escape(p['title'])}</a></li>")
    return "<nav class='toc' aria-label='Contents'><p class='toc-title'>Contents</p><ol>" + "".join(items) + "</ol></nav>"


def header_html():
    return (
        "<header class='topbar'><a class='brand' href='index.html'><img src='logo.svg' alt='' width='34' "
        f"height='34' /><span><b>{TITLE}</b><small>{SUBTITLE}</small></span></a>"
        "<nav class='toplinks'><a href='../'>Documentation</a><a href='../auto_examples/index.html'>Examples</a>"
        "<a href='../survml-book.pdf'>PDF</a>"
        f"<a href='https://github.com/{REPO}'>GitHub</a>"
        "<a class='hub' href='https://complexsystemsintelligence.github.io/#textbooks'>All textbooks</a></nav></header>")


FOOTER = (f"<footer class='foot'>© 2026 {AUTHORS} · licensed under "
          "<a href='https://creativecommons.org/licenses/by/4.0/'>CC BY 4.0</a> · "
          "web edition of the book, generated from the same LaTeX source as the "
          "<a href='../survml-book.pdf'>PDF</a> · software: "
          f"<a href='https://github.com/{REPO}'>survml</a> (MIT) · <code>pip install survml</code></footer>")

BASE = "https://complexsystemsintelligence.github.io/survml/book/"
DESCRIPTION = ("Open-access book on integrated survival analysis and machine learning with the survml Python "
               "package: mixtures of local Weibull models read as fuzzy rules, frequent itemsets and competing "
               "risks, time-dependent confidences of sequential patterns, Fine-Gray regression, pseudo-observations, "
               "RMST, mixture cure models, survival stacking and conformal prediction bounds, on public data.")
SCHOLAR_META = f"""<meta name="citation_title" content="{TITLE}: {SUBTITLE}" />
<meta name="citation_author" content="Csalódi, Róbert" />
<meta name="citation_author_institution" content="University of Pannonia, Veszprém, Hungary" />
<meta name="citation_author" content="Abonyi, János" />
<meta name="citation_author_institution" content="University of Pannonia, Veszprém, Hungary" />
<meta name="citation_author_orcid" content="0000-0001-8593-1493" />
<meta name="citation_publication_date" content="2026/12/04" />
<meta name="citation_publisher" content="University of Pannonia, Complex Systems Intelligence" />
<meta name="citation_language" content="en" />
<meta name="citation_pdf_url" content="https://complexsystemsintelligence.github.io/survml/survml-book.pdf" />
<meta name="citation_doi" content="10.5281/zenodo.24851665" />
<meta name="citation_abstract_html_url" content="{BASE}" />
<meta name="citation_keywords" content="survival analysis; competing risks; Weibull mixture; fuzzy rules; frequent itemsets; sequential pattern mining; Fine-Gray; pseudo-observations; cure model; conformal prediction; Python" />
<meta name="DC.rights" content="CC BY 4.0" />
"""
MATHJAX = """<script>window.MathJax = {tex: {inlineMath: [['\\\\(', '\\\\)']], displayMath: [['\\\\[', '\\\\]']]}, svg: {fontCache: 'global'}};</script>
<script defer src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js"></script>
"""


def wrap(title, body, left, right, extra_class="", page="index.html", head_extra=""):
    canonical = BASE if page == "index.html" else BASE + page
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>{html.escape(title)} · {TITLE}</title>
<meta name="description" content="{html.escape(DESCRIPTION)}" />
<meta name="author" content="{AUTHORS}" />
<link rel="canonical" href="{canonical}" />
<meta property="og:title" content="{html.escape(title)} · {TITLE}" />
<meta property="og:type" content="book" />
<meta property="og:url" content="{canonical}" />
<meta property="og:image" content="{BASE}cover.png" />
<meta property="og:description" content="{html.escape(DESCRIPTION)}" />
{head_extra}<link rel="icon" href="../_static/favicon.png" />
<link rel="stylesheet" href="web.css" />
{MATHJAX}<script data-goatcounter="https://complexsystemsintelligence.goatcounter.com/count" async src="//gc.zgo.at/count.js"></script>
</head>
<body class="{extra_class}">
{header_html()}
<div class="layout">
<aside class="left">{left}</aside>
<main class="content">
{body}
</main>
<aside class="right">{right}</aside>
</div>
{FOOTER}
</body>
</html>
"""


def postprocess(fragment, page_of_label):
    # boxes
    def boxrep(m):
        kind, head = m.group(1), m.group(2).strip()
        h = f"<p class='boxtitle'>{head}</p>" if head else ""
        return f"<div class='{kind}'>{h}"
    fragment = re.sub(r"<p>BOXSTART(\w+)BOXSEP(.*?)BOXEND</p>", boxrep, fragment, flags=re.S)
    fragment = fragment.replace("<p>BOXCLOSE</p>", "</div>")
    fragment = re.sub(r"<p>@@ALGO ([^@]+)@@</p>", lambda m: f"<span id='alg:{m.group(1)}'></span>", fragment)
    soup = BeautifulSoup(fragment, "html.parser")
    for a in soup.find_all("a", href=True):
        h = a["href"]
        if h.startswith("#"):
            lab = h[1:]
            if lab in page_of_label:
                a["href"] = f"{page_of_label[lab]}#{lab}"
    for img in soup.find_all("img"):
        src = img.get("src", "")
        img.attrs.pop("style", None)
        if src.startswith("figures/"):
            img["class"] = "exfig"
        elif src.startswith("pics/") and "-alg-" in src:
            img["class"] = "algobox"
        fig = img.find_parent("figure")
        cap = fig.find("figcaption") if fig else None
        img["alt"] = cap.get_text(" ", strip=True)[:160] if cap else "Diagram"
    # Colab and gallery links under the figures of the example scripts
    seen = set()
    for fig in soup.find_all("figure"):
        img = fig.find("img", src=re.compile(r"^figures/"))
        if not img:
            continue
        m = re.match(r"figures/([^/]+)/(.+)_\d+\.svg$", img["src"])
        if not m or m.group(2) in seen:
            continue
        seen.add(m.group(2))
        folder, script = m.groups()
        fig.append(BeautifulSoup(
            f"<p class='runbox'><a class='colab' href='{COLAB}/{folder}/{script}.ipynb'>Open in Colab</a>"
            f"<a href='../auto_examples/{folder}/{script}.html'>Example <code>{script}.py</code> in the gallery</a></p>",
            "html.parser"))
    for pre in soup.find_all("pre"):
        pre["class"] = pre.get("class", []) + ["code"]
    return soup


def main():
    global LABELS, CITES
    LABELS, CITES = read_aux()
    if STAGE.exists():
        shutil.rmtree(STAGE)
    (STAGE / "pics").mkdir(parents=True)
    SITE.mkdir()
    macros, styles = preamble_parts()
    pictures, texts = [], {}
    for stem, _, _ in CHAPTERS:
        raw = (BOOK / "chapters" / f"{stem}.tex").read_text(encoding="utf-8")
        texts[stem] = preprocess(stem, raw, pictures, macros, styles)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(compile_picture, pictures))
    # figures of the example scripts as SVG
    figs = sorted((BOOK / "figures").rglob("*.pdf"))

    def to_svg(f):
        out = SITE / "figures" / f.relative_to(BOOK / "figures").with_suffix(".svg")
        out.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["pdftocairo", "-svg", str(f), str(out)], check=True)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(to_svg, figs))
    shutil.copytree(STAGE / "pics", SITE / "pics", ignore=shutil.ignore_patterns("*-*-*"),
                    dirs_exist_ok=True)
    for p in (STAGE / "pics").glob("*.svg"):
        shutil.copy(p, SITE / "pics")
    for d in (SITE / "pics").iterdir():
        if d.is_dir():
            shutil.rmtree(d)
    # pages
    pages = []
    for stem, number, offset in CHAPTERS:
        frag = run_pandoc(stem, texts[stem], offset, macros)
        soup = BeautifulSoup(frag, "html.parser")
        h1 = soup.find("h1")
        title = h1.get_text(" ", strip=True) if h1 else stem
        title = re.sub(r"^[0-9]+\s+", "", title)
        name = (f"{number.lower()}-" if number and not number.isdigit() else f"{int(number):02d}-" if number else "") + slug(title) + ".html"
        pages.append({"stem": stem, "new": name, "number": number, "title": title, "frag": frag})
    pages.append({"stem": "bib", "new": "references.html", "number": "", "title": "Bibliography",
                  "frag": bibliography_html()})
    page_of_label = {}
    for p in pages:
        for m in re.finditer(r'id="([^"]+)"', p["frag"]):
            page_of_label.setdefault(m.group(1), p["new"])
        for m in re.finditer(r"@@ALGO ([^@]+)@@", p["frag"]):
            page_of_label.setdefault("alg:" + m.group(1), p["new"])
    for i, p in enumerate(pages):
        soup = postprocess(p["frag"], page_of_label)
        h1 = soup.find("h1")
        if h1 is not None and p["number"] and not p["number"].isdigit():
            h1.insert(0, BeautifulSoup(f"<span class='header-section-number'>{p['number']}</span> ", "html.parser"))
        sections = []
        for h in soup.find_all("h2"):
            if h.get("id"):
                sections.append(f"<li><a href='#{h['id']}'>{html.escape(h.get_text(' ', strip=True))}</a></li>")
        right = ("<nav class='onpage' aria-label='On this page'><p class='toc-title'>On this page</p><ul>"
                 + "".join(sections) + "</ul></nav>") if sections else ""
        prev_p = pages[i - 1] if i > 0 else None
        next_p = pages[i + 1] if i + 1 < len(pages) else None
        pager = "<nav class='pager'>"
        pager += (f"<a class='prev' href='{prev_p['new']}'><small>Previous</small>{html.escape(prev_p['title'])}</a>"
                  if prev_p else "<a class='prev' href='index.html'><small>Previous</small>Title page</a>")
        pager += (f"<a class='next' href='{next_p['new']}'><small>Next</small>{html.escape(next_p['title'])}</a>"
                  if next_p else "<span></span>")
        pager += "</nav>"
        title = f"{p['number']} {p['title']}".strip()
        (SITE / p["new"]).write_text(wrap(title, str(soup) + pager, nav_html(pages, p["new"]), right, page=p["new"]),
                                     encoding="utf-8")
    # title page
    toc = "".join(f"<li><a href='{p['new']}'><span class='num'>{p['number']}</span>{html.escape(p['title'])}</a></li>"
                  for p in pages)
    index = f"""<section class="hero">
<img class="cover" src="cover.png" alt="Cover of {TITLE}" width="260" />
<div>
<p class="kicker">Open book · version {VERSION} · {DATE}</p>
<h1>{TITLE}</h1>
<p class="sub">{SUBTITLE}</p>
<p class="author">Róbert Csalódi · János Abonyi<br />University of Pannonia, Veszprém · HUN-REN–PE Complex Systems Research Group</p>
<p class="lead">Survival analysis says how long it takes until an event; integrated with machine learning it also says
which groups behave differently, which combinations of earlier events trigger an outcome, which pathway leads where
and how fast, and what makes a process step long. This book develops the integrated algorithms of the doctoral thesis
of Róbert Csalódi &mdash; mixtures of local Weibull models read as fuzzy rules, frequent itemsets and competing risks,
time-dependent confidences of sequential patterns, root causes of long durations &mdash; and recent methods without a
Python implementation: Fine&ndash;Gray regression, pseudo-observations, restricted mean survival time, mixture cure
models, survival stacking and conformal prediction bounds. Every method is implemented in the <code>survml</code>
Python package and demonstrated on public data; every figure of a computed result comes from an example script that
runs as a Jupyter notebook.</p>
<p class="buttons"><a class="main" href="{pages[1]['new']}">Start reading</a><a href="../survml-book.pdf">PDF</a>
<a href="../">Software documentation</a></p>
</div>
</section>
<h2 class="toc-head">Contents</h2>
<ol class="fulltoc">{toc}</ol>
<div class="imprint"><p>© 2026 {AUTHORS}. Licensed under CC BY 4.0. Software archived at Zenodo: <a href="https://doi.org/10.5281/zenodo.24851665">doi:10.5281/zenodo.24851665</a>. The research was supported by the National Research,
Development and Innovation Office of Hungary (NKFIH) through the OTKA 143482 project.</p></div>"""
    (SITE / "index.html").write_text(wrap("Title page", index, nav_html(pages, None), "", "home",
                                          head_extra=SCHOLAR_META), encoding="utf-8")
    urls = [BASE] + [BASE + p["new"] for p in pages]
    (SITE / "sitemap.xml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
        + "".join(f"<url><loc>{u}</loc></url>\n" for u in urls) + "</urlset>\n", encoding="utf-8")
    subprocess.run(["pdftocairo", "-png", "-f", "1", "-l", "1", "-scale-to-x", "520", "-scale-to-y", "-1",
                    "-singlefile", str(BOOK / "cover" / "cover.pdf"), str(SITE / "cover")], check=True)
    css = (HERE / "web.css").read_text(encoding="utf-8") + EXTRA_CSS
    (SITE / "web.css").write_text(css, encoding="utf-8")
    shutil.copy(ROOT / "docs" / "_static" / "logo.svg", SITE / "logo.svg")
    sys.path.insert(0, str(HERE))
    import new_tab  # noqa: E402  program links open in a new browser tab
    new_tab.process(SITE)
    print(f"{SITE}: {len(pages) + 1} pages, {len(pictures)} pictures, {len(figs)} figures")


EXTRA_CSS = """
/* pandoc output */
div.roadmap, div.summarybox, div.hintbox { border-left: 3px solid; padding: 0.7em 1em; margin: 1.2em 0; }
p.boxtitle { font-weight: 700; margin-bottom: 0.4em; }
figure img.algobox { width: 100%; max-width: 760px; height: auto; }
figure img { max-width: 100%; height: auto; }
figcaption { font-size: 0.93em; color: #3a4654; margin-top: 0.4em; text-align: left; }
span.header-section-number { color: var(--brand, #285780); margin-right: 0.35em; }
pre.code, pre.sourceCode { background: #F4F6F8; border-left: 3px solid #285780aa; padding: 0.6em 0.9em; overflow-x: auto; font-size: 0.86em; }
table { border-collapse: collapse; margin: 1em 0; font-size: 0.92em; }
table td, table th { border-top: 1px solid #D9DEE4; padding: 0.25em 0.6em; vertical-align: top; text-align: left; }
ol.bib li { margin-bottom: 0.45em; font-size: 0.94em; }
mjx-container[display="true"] { overflow-x: auto; overflow-y: hidden; }
"""

if __name__ == "__main__":
    main()
