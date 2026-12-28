#!/usr/bin/env python3
"""Checks on a built copy of the site.

Build the site into a directory, build a baseline the same way before a change, then run

    python3 scripts/check_site_layout.py --site DIR --baseline DIR

It compares the visible words of every main page with the baseline, so a layout change
cannot quietly alter settled copy, and checks the page shell each page shares. It prints
"OK (<n> checks)" and exits 0, or prints one line per failure and exits 1.
"""

import argparse
import collections
import html as htmlmod
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

ROUTES = {
    "home": "index.html",
    "research": "research-projects/index.html",
    "education": "education/index.html",
    "awards": "awards-services/index.html",
    "teaching": "teaching/index.html",
    "cv": "cv/index.html",
    "notes": "notes/index.html",
    "404": "404.html",
}

# Words a route may lose relative to the baseline (headings removed on purpose).
ALLOWED_REMOVALS = {
    "research": collections.Counter("Research Interests Research Projects".split()),
}

NAME_LINK = '<a class="site-header__name" href="/">Yunzhou (Bobby) Zhong</a>'

CHECKS = []


def check(name):
    def register(fn):
        CHECKS.append((name, fn))
        return fn
    return register


def page(site, key):
    return (site / ROUTES[key]).read_text(encoding="utf-8")


def nav_labels():
    text = (REPO / "_data" / "navigation.yml").read_text(encoding="utf-8")
    return re.findall(r'title:\s*"([^"]+)"', text)


def main_region(html):
    """The markup of <div id="main" ...> up to its matching </div>."""
    start = html.find('<div id="main"')
    if start < 0:
        return ""
    depth = 0
    for tag in re.finditer(r"<(/?)div\b[^>]*>", html[start:]):
        depth += -1 if tag.group(1) else 1
        if depth == 0:
            return html[start:start + tag.end()]
    return html[start:]


def visible_text(fragment):
    fragment = re.sub(r"<!--.*?-->", " ", fragment, flags=re.S)
    fragment = re.sub(r"<(script|style)\b.*?</\1>", " ", fragment, flags=re.S | re.I)
    fragment = re.sub(r"<[^>]+>", " ", fragment)
    return htmlmod.unescape(fragment)


def main_words(html):
    return collections.Counter(visible_text(main_region(html)).split())


@check("check_text_preserved")
def text_preserved(site, baseline):
    errors = []
    for key in ROUTES:
        new, old = main_words(page(site, key)), main_words(page(baseline, key))
        missing = (old - new) - ALLOWED_REMOVALS.get(key, collections.Counter())
        extra = new - old
        if missing or extra:
            errors.append(f"{key}: missing {dict(missing)} extra {dict(extra)}")
    return errors


@check("check_shell")
def shell(site, baseline):
    errors = []
    labels = nav_labels()
    for key in ROUTES:
        h = page(site, key)
        head = h.split("</head>", 1)[0]
        if "family=Libre+Franklin" not in head:
            errors.append(f"{key}: no Libre Franklin font link in <head>")
        headers = re.findall(r'<header class="site-header[ "]', h)
        if len(headers) != 1:
            errors.append(f"{key}: {len(headers)} site-header elements, expected 1")
        if NAME_LINK not in h:
            errors.append(f"{key}: missing the name link in the header")
        links = re.search(r'<ul class="site-header__links">(.*?)</ul>', h, re.S)
        found = re.findall(r"<a [^>]*>([^<]+)</a>", links.group(1)) if links else []
        if [t.strip() for t in found] != labels:
            errors.append(f"{key}: nav labels {found} != {labels}")
        for needle in ('id="theme-toggle"', 'id="main"'):
            if needle not in h:
                errors.append(f"{key}: missing {needle}")
        for banned in ('class="masthead', "greedy-nav"):
            if banned in h:
                errors.append(f"{key}: still contains {banned}")
    return errors


@check("check_band_only_home")
def band_only_home(site, baseline):
    errors = []
    for key in ROUTES:
        has_band = "site-header--band" in page(site, key)
        if has_band != (key == "home"):
            errors.append(f"{key}: site-header--band {'present' if has_band else 'missing'}")
    return errors


APPLY_HEADING = "PhD Applicant for Fall 2027 Entry · U.S. Business Schools"
HOME_ICONS = ["Email", "LinkedIn", "Google Scholar", "ORCID", "GitHub", "Curriculum Vitae"]


@check("check_home")
def home(site, baseline):
    errors = []
    h = page(site, "home")
    hero = re.findall(r'<section class="home-hero"', h)
    if len(hero) != 1:
        errors.append(f"home: {len(hero)} home-hero sections, expected 1")
    photo = re.search(r'<img class="home-hero__photo"[^>]*>', h)
    if not photo or 'width="240"' not in photo.group(0) or 'height="240"' not in photo.group(0):
        errors.append("home: no 240x240 home-hero__photo")
    links = re.search(r'<ul class="home-hero__links".*?</ul>', h, re.S)
    labels = re.findall(r'aria-label="([^"]+)"', links.group(0))[1:] if links else []
    if labels != HOME_ICONS:
        errors.append(f"home: icon labels {labels} != {HOME_ICONS}")
    about, apply = h.find('class="home-about"'), h.find('class="home-apply"')
    if about < 0 or apply < 0 or about > apply:
        errors.append("home: home-about must come before home-apply")
    heading = re.search(r'<section class="home-apply".*?<h2[^>]*>(.*?)</h2>', h, re.S)
    if not heading or htmlmod.unescape(heading.group(1)).strip() != APPLY_HEADING:
        errors.append(f"home: home-apply heading is {heading.group(1) if heading else None!r}")
    for banned in ("home-intro-card", "phd-callout"):
        if banned in h:
            errors.append(f"home: still contains {banned}")
    return errors


RESEARCH_SECTIONS = [
    "Working Papers",
    "Work in Progress",
    "Presentations",
    "Peer-Reviewed Conference Proceedings",
    "Thesis",
]


PRESENTATION_VENUES = [
    "Production and Operations Management Society Annual Conference (POMS)",
    "Conference on Artificial Intelligence, Machine Learning, and Business Analytics (AIML)",
    "OSU Fisher AI in Business Conference (AIB)",
    "Institute for Operations Research and the Management Sciences Annual Meeting (INFORMS)",
    "Americas Conference on Information Systems (AMCIS)",
    "Academy of Management Annual Meeting (AOM)",
    "Pacific Asia Conference on Information Systems (PACIS)",
]


@check("check_research")
def research(site, baseline):
    errors = []
    h = page(site, "research")
    body = main_region(h)
    h2s = [visible_text(t).strip() for t in re.findall(r"<h2\b[^>]*>(.*?)</h2>", body, re.S)]
    if h2s != RESEARCH_SECTIONS:
        errors.append(f"research: h2s {h2s} != {RESEARCH_SECTIONS}")
    interests = re.search(r'<dl class="research-interests">(.*?)</dl>', body, re.S)
    if not interests or "Topics:" not in interests.group(1) or "Methods:" not in interests.group(1):
        errors.append("research: no research-interests list with Topics: and Methods:")
    # The † legend sits on the Working Papers heading row, as in the CV.
    head = re.search(r'<div class="research-section__head">(.*?)</div>', body, re.S)
    if not head or ">Working Papers</h2>" not in head.group(1) or "publication-note-legend" not in head.group(1):
        errors.append("research: the † legend must sit in the Working Papers heading row")
    if body.count("publication-note-legend\"") + body.count("publication-note-legend ") != 1:
        errors.append("research: expected exactly one † legend")
    if "XJTLU Best Student Final Year Project (Thesis) Award (ranked 1st of 893)" not in body:
        errors.append("research: the thesis award is not worded as in the CV")
    bold = body.count("<strong>Yunzhou Zhong</strong>")
    if bold != 7:
        errors.append(f"research: {bold} bold author names, expected 7")
    for tail in re.findall(r">HTML(.*?)</a>", body, re.S):
        if "↗" not in tail:
            errors.append("research: an HTML link lost its ↗")
    if "content-card" in body:
        errors.append("research: still contains content-card")
    # Presentations give each conference's full name, abbreviation in brackets (_data/talks.yml).
    talks = re.search(r'<ul class="research-entry-list research-entry-list--presentations">(.*?)</ul>', body, re.S)
    venues = [squash(m).split(" · ")[0] for m in re.findall(r'<div class="research-entry__meta">(.*?)</div>', talks.group(1))] if talks else []
    if venues != PRESENTATION_VENUES:
        errors.append(f"research: presentation venues {venues} != {PRESENTATION_VENUES}")
    return errors


@check("check_no_js_fallback")
def no_js_fallback(site, baseline):
    css = re.sub(r"\s+", "", (site / "assets" / "css" / "main.css").read_text(encoding="utf-8"))
    errors = []
    if not re.search(r"\.no-js\.research-entry__button\[data-abstract-toggle\]\{[^}]*display:none", css):
        errors.append("main.css: the no-JS rule hiding the Abstract toggles is gone")
    if ".js.research-entry__abstract:not(.is-open)" not in css:
        errors.append("main.css: the rule that collapses abstracts when JS runs is gone")
    return errors


# Education and awards follow the CV (Application Materials/PhD/resume/version2027.tex).
EDUCATION = [
    ("University of Pennsylvania", "Philadelphia, PA",
     "Master of Behavioral and Decision Sciences", "Aug. 2025 – Dec. 2026"),
    ("University of Liverpool", "Liverpool, United Kingdom",
     "BSc (Hons) in Information Management and Information Systems", "Sep. 2021 – Jul. 2025"),
    ("Xi’an Jiaotong-Liverpool University (XJTLU)", "Suzhou, China",
     "Bachelor of Management in Information Management and Information Systems", "Sep. 2021 – Jul. 2025"),
]

AWARDS = [
    ("Awards", [("XJTLU Best Student Final Year Project (Thesis) Award (ranked 1st of 893)", "2025")]),
    ("Grants", [("GAPSA Professional Student Travel Grant, University of Pennsylvania", "2026"),
                ("GAPSA Professional Student Travel Grant, University of Pennsylvania", "2025")]),
    ("Scholarships", [("Best Practice Scholarship, National First-Class Undergraduate Program", "2024"),
                      ("Best Practice Scholarship, National First-Class Undergraduate Program", "2022")]),
]


def squash(fragment):
    return " ".join(visible_text(fragment).split())


@check("check_education")
def education(site, baseline):
    errors = []
    body = main_region(page(site, "education"))
    schools = re.findall(r'<div class="academic-entry academic-entry--school">(.*?)</div>\s*</div>', body, re.S)
    got = [squash(s) for s in schools]
    want = [" ".join(row) for row in EDUCATION]
    if len(got) != 3 or any(not g.startswith(w) for g, w in zip(got, want)):
        errors.append(f"education: schools {got} != {want}")
    # Bobby, 2026-12-08: no link on the Penn or XJTLU degree lines or on Prof. Lynn Wu;
    # all three stay in the source as HTML comments.
    shown = re.sub(r"<!--.*?-->", "", body, flags=re.S)
    for href in ("degree-programs/mbds", "information-management-and-information-systems", "profile/wulynn"):
        if href in shown:
            errors.append(f"education: the {href} link is still shown")
        if href not in body:
            errors.append(f"education: the {href} link is no longer kept as a comment")
    if "Research Advisor" in body:
        errors.append("education: the advisor line is back (Bobby, 2026-12-08: not on the site)")
    for school, row in zip(got, want):
        if school != row:
            errors.append(f"education: {school!r} != {row!r}")
    return errors


@check("check_awards")
def awards(site, baseline):
    errors = []
    body = main_region(page(site, "awards"))
    for group, items in AWARDS:
        block = re.search(r'<div class="award-group__heading">' + re.escape(group) + r'</div>(.*?)(?=<div class="award-group__heading">|</section>)', body, re.S)
        if not block:
            errors.append(f"awards: no {group} group")
            continue
        got = [squash(e) for e in re.findall(r'<div class="award-entry">(.*?)</div>\s*</div>', block.group(1), re.S)]
        want = [f"{name} {year}" for name, year in items]
        if got != want:
            errors.append(f"awards: {group} {got} != {want}")
    return errors


TEACHING = ("Xi’an Jiaotong-Liverpool University (XJTLU)", [
    ("Business Analytics Summer School: Financial Analysis with Python and AI Tools", "2023, 2024"),
    ("Business Analytics Summer School: Business Analytics Basics", "2023, 2024"),
])


@check("check_teaching")
def teaching(site, baseline):
    body = main_region(page(site, "teaching"))
    school, items = TEACHING
    heading = re.search(r'<div class="teaching-group__heading">(.*?)</div>', body, re.S)
    got = [squash(e) for e in re.findall(r'<div class="teaching-entry">(.*?)</div>\s*</div>', body, re.S)]
    want = [f"{name} {years}" for name, years in items]
    errors = []
    if not heading or squash(heading.group(1)) != school:
        errors.append(f"teaching: group heading {heading.group(1) if heading else None!r} != {school!r}")
    if got != want:
        errors.append(f"teaching: entries {got} != {want}")
    return errors



@check("check_typewriter")
def typewriter(site, baseline):
    # The home name types itself on load; the PhD heading types itself when scrolled to.
    # The text stays in the HTML, so search engines, screen readers and no-JS visitors get it whole.
    h = page(site, "home")
    errors = []
    if not re.search(r'<h1 class="home-hero__name" data-typewriter="load">Yunzhou \(Bobby\) Zhong</h1>', h):
        errors.append("home: the name lacks data-typewriter=\"load\" or its text changed")
    if not re.search(r'<h2 id="home-apply-heading" data-typewriter="view">PhD Applicant for Fall 2027 Entry · U.S. Business Schools</h2>', h):
        errors.append("home: the PhD heading lacks data-typewriter=\"view\" or its text changed")
    return errors


def visitor_counter_errors(layout):
    """The home page's hits.sh counter sits above the copyright line. It renders only in
    production (GitHub Pages), so a local build never shows it; check the layout source."""
    block = re.search(r'\{% if current_url == "/" and jekyll\.environment == "production" %\}(.*?)\{% endif %\}', layout, re.S)
    if not block or "hits.sh/bobbyzhong10.github.io.svg" not in block.group(1):
        return ["_layouts/default.html: the production-only visitor counter is missing"]
    if layout.find("hits.sh/") > layout.find('<footer class="site-footer"'):
        return ["_layouts/default.html: the visitor counter must come before the footer"]
    return []


@check("check_visitor_counter")
def visitor_counter(site, baseline):
    return visitor_counter_errors((REPO / "_layouts" / "default.html").read_text(encoding="utf-8"))


@check("check_inner_wrappers")
def inner_wrappers(site, baseline):
    errors = []
    for key in ROUTES:
        if "content-card" in main_region(page(site, key)):
            errors.append(f"{key}: still contains content-card")
    for key in ("education", "awards", "teaching"):
        if 'class="page-section"' not in page(site, key):
            errors.append(f"{key}: no page-section wrapper")
    cv = main_region(page(site, "cv"))
    if not re.search(r"Open CV \(PDF\)[^<]*<span[^>]*>↗</span>", cv):
        errors.append("cv: 'Open CV (PDF)' lost its ↗")
    if not re.search(r'class="cv-preview">\s*<iframe', cv):
        errors.append("cv: no iframe inside cv-preview")
    return errors


@check("check_notes")
def notes(site, baseline):
    errors = []
    h = page(site, "notes")
    if re.search(r"notes-collection(?!s)", h):
        errors.append("notes: still contains notes-collection")
    links = re.findall(r'<a class="notes-link".*?</a>', h, re.S)
    if len(links) != 2 or not all("Open the notes" in link for link in links):
        errors.append(f"notes: {len(links)} notes-link entries with 'Open the notes', expected 2")
    for needle in ('id="talks-map"', 'id="talks-map-data"'):
        if needle not in h:
            errors.append(f"notes: missing {needle}")
    return errors


@check("check_heading_font")
def heading_font(site, baseline):
    # Minimal Mistakes gives h1-h6 their own system font stack; the site layer must
    # hand them back the body face, or every heading misses Libre Franklin.
    css = re.sub(r"\s+", "", (site / "assets" / "css" / "main.css").read_text(encoding="utf-8"))
    if not re.search(r"h1,h2,h3,h4,h5,h6\{font-family:inherit", css):
        return ["main.css: headings do not inherit the body font (Libre Franklin)"]
    return []


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--site", type=Path, required=True, help="the build to check")
    parser.add_argument("--baseline", type=Path, required=True, help="a build from before the change")
    args = parser.parse_args()
    failures = []
    for name, fn in CHECKS:
        failures += [f"{name}: {e}" for e in fn(args.site, args.baseline)]
    if failures:
        print("\n".join(failures))
        return 1
    print(f"OK ({len(CHECKS)} checks)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
