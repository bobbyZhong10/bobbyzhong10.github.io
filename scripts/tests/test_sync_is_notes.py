#!/usr/bin/env python3
"""Tests for scripts/sync_is_notes.py.

Run from the repository root:  python3 -m unittest discover -s scripts/tests

The golden tests rebuild the frozen v2 English notes (notes_en) with the site layer and compare the
result with the pre-release site, read from commit 6964e91 with `git show` / `git ls-tree`, never
from the working tree. The v3 tests build notes_v3_en. Both sources live in iCloud; IS_NOTES_EN and
IS_NOTES_V3_EN override their paths. A test whose source or commit is missing is skipped.
"""

from __future__ import annotations

import csv
import hashlib
import os
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "scripts"
sys.path.insert(0, str(SCRIPTS))
sys.dont_write_bytecode = True  # keep scripts/__pycache__ out of the repository
import sync_is_notes as sync  # noqa: E402
import make_is_notes_redirects as gen  # noqa: E402


NOTES_ROOT = (Path.home() / "Library/Mobile Documents/com~apple~CloudDocs/Research/Method"
              / "Micro Theory_Microeconometrics")
NOTES_EN = Path(os.environ.get("IS_NOTES_EN", NOTES_ROOT / "notes_en"))
NOTES_V3_EN = Path(os.environ.get("IS_NOTES_V3_EN", NOTES_ROOT / "notes_v3_en"))
MIGRATION = Path(os.environ.get("IS_NOTES_MIGRATION",
                                NOTES_ROOT / "dev markdown/upgrade_2026-12-14/chapter_migration_37.tsv"))
GOLDEN_COMMIT = "6964e91"
V35_COMMIT = "e246c89"  # the last commit that publishes the 35-chapter edition
GOLDEN_SIDEBARSUB = "Theory · Methods · Applications"  # the site layer's sidebar subtitle at GOLDEN_COMMIT
COLLECTION = "notes/is-economics-methods"
OLD_VERSION = "notes-ui-20260822"
NEW_VERSION = "notes-ui-20261022b"  # a letter suffix marks a second release on one day
SITE_URL = "https://bobbyzhong10.github.io"
CANONICAL_BASE = f"{SITE_URL}/{COLLECTION}/"
REDIRECTS = SCRIPTS / "is_notes_redirects.tsv"

# Appendix C of the Phase 4 plan: v2 (27-chapter) page -> (kind, targets, first target is canonical),
# with the targets carried to the 37-chapter edition, where chapters 05-35 of the 35-chapter edition
# became 07-37. Each old name leads to its page in one step, never through a 35-chapter name.
APPENDIX_C = {
    "05_estimation_mle_gmm.html": ("split", ["07_m_estimation_nonlinear_regression.html",
                                             "08_maximum_likelihood.html",
                                             "09_gmm_minimum_distance.html",
                                             "14_binary_multinomial_response.html"]),
    "06_inference.html": ("one", ["10_inference.html"]),
    "07_panel_dynamic_panel.html": ("split", ["12_linear_panel_fe_re.html", "13_dynamic_panel.html"]),
    "08_nonparametrics.html": ("one", ["16_nonparametrics.html"]),
    "09_potential_outcomes.html": ("one", ["17_potential_outcomes.html"]),
    "10_research_design_architecture.html": ("one", ["18_research_design_architecture.html"]),
    "11_measurement_digital_traces.html": ("one", ["19_measurement_digital_traces.html"]),
    "12_iv_late_mte.html": ("one", ["20_iv_late_mte.html"]),
    "13_did_event_studies.html": ("one", ["21_did_event_studies.html"]),
    "14_rdd_synthetic_control.html": ("split", ["23_regression_discontinuity.html",
                                                "24_synthetic_control_factor_models.html"]),
    "15_sensitivity_partial_identification.html": ("one", ["25_sensitivity_partial_identification.html"]),
    "16_causal_ml_dml.html": ("one", ["26_causal_ml_dml.html"]),
    "17_digital_experimentation.html": ("one", ["27_digital_experimentation.html"]),
    "18_interference_marketplace_experiments.html": ("one", ["28_interference_marketplace_experiments.html"]),
    "19_discrete_choice.html": ("one", ["29_discrete_choice.html"]),
    "20_demand_blp.html": ("one", ["30_demand_blp.html"]),
    "21_supply_markups_mergers.html": ("one", ["31_supply_markups_mergers.html"]),
    "22_entry_partial_id.html": ("one", ["32_entry_partial_id.html"]),
    "23_dynamic_structural.html": ("one", ["33_dynamic_structural.html"]),
    "24_platforms_networks.html": ("one", ["34_platforms_networks.html"]),
    "25_search_advertising.html": ("one", ["35_search_advertising.html"]),
    "26_ai_algorithms_data.html": ("one", ["36_ai_algorithms_data.html"]),
    "27_quick_reference.html": ("one", ["37_quick_reference.html"]),
}

# Chapters 05-35 of the 35-chapter edition, in order; each moved two places when chapters 05 and 06
# were inserted, so the old page NN_slug redirects to (NN+2)_slug.
V35_MOVED = ["m_estimation_nonlinear_regression", "maximum_likelihood", "gmm_minimum_distance", "inference",
             "iv_system_estimation", "linear_panel_fe_re", "dynamic_panel", "binary_multinomial_response",
             "quantile_regression", "nonparametrics", "potential_outcomes", "research_design_architecture",
             "measurement_digital_traces", "iv_late_mte", "did_event_studies", "did_beyond_binary",
             "regression_discontinuity", "synthetic_control_factor_models",
             "sensitivity_partial_identification", "causal_ml_dml", "digital_experimentation",
             "interference_marketplace_experiments", "discrete_choice", "demand_blp", "supply_markups_mergers",
             "entry_partial_id", "dynamic_structural", "platforms_networks", "search_advertising",
             "ai_algorithms_data", "quick_reference"]
EDITION_35 = {f"{n:02d}_{slug}.html": ("one", [f"{n + 2:02d}_{slug}.html"])
              for n, slug in enumerate(V35_MOVED, start=5)}

# Golden normalizations, applied in this order before an html page is compared. Each entry is
# (id, what it absorbs, one concrete example, pattern, replacement). Rules in ONLINE_ONLY rewrite only
# the pre-release page; the others apply to both sides. Nothing else differs.
NORMALIZATIONS = [
    ("W1", "whitespace that contains a line break, between two tags, is dropped",
     'online topbar is one line `</a><div class="notes-topbar__right">`; the template writes '
     '`</a>\\n  <div class="notes-topbar__right">`',
     r">[ \t]*\n\s*<", "><"),
    ("W2", "every other whitespace run folds to one space",
     'pandoc 3.12.1 wraps the longer site sidebar title at 72 columns: '
     '`Foundations of Information Systems\\nEconomics</div>`',
     r"\s+", " "),
    ("P1", "pandoc 3.12.1 trims the line breaks that open and close a multi-line $$ block",
     '09_potential_outcomes: online `<span class="math display">\\n\\underbrace{...}_{\\text{selection bias}}.\\n'
     '</span>` vs `<span class="math display">\\underbrace{...}_{\\text{selection bias}}.</span>`',
     r'(<span class="math display">) ?([^<]*?) ?</span>', r"\1\2</span>"),
    ("P2", "skylighting re-tokenized R numbers and signs (dv/fl/sc spans; the code text is unchanged)",
     '01_consumer_producer_welfare: online `,.<span class="dv">4</span>` vs `,<span class="fl">.4</span>`; '
     '20_demand_blp: online `<span class="fl">1e-12</span>` vs '
     '`<span class="dv">1</span>e<span class="sc">-</span><span class="dv">12</span>`',
     r'<span class="(?:dv|fl|sc)">([^<]*)</span>', r"\1"),
    ("P3", "pandoc 3.12.1 rounds the total relative width of a multiline table to 99%",
     '05_estimation_mle_gmm: online `<table style="width:100%;">` vs `<table style="width:99%;">`',
     r'<table style="width:(?:99|100)%;">', '<table style="width:100%;">'),
    ("S1", "stale online <title>: 16 pages were rendered with the old sidebartitle and only the visible "
     "sidebar was hand-edited; the replay takes the title from the site's own src YAML",
     '03_information_mechanism_design: online `| IS Economics · Empirical Methods</title>` vs '
     '`| Foundations of Information Systems Economics</title>`',
     r"\| IS Economics · Empirical Methods</title>", "| Foundations of Information Systems Economics</title>"),
    ("S2", "the sidebar subtitle was renamed after the pre-release site (2026-11-03); the replay writes the "
     "site layer's current SIDEBARSUB",
     f'every chapter: online `<div class="sidebar-subtitle">{GOLDEN_SIDEBARSUB}</div>` vs '
     f'`<div class="sidebar-subtitle">{sync.SIDEBARSUB}</div>`',
     re.escape(GOLDEN_SIDEBARSUB), sync.SIDEBARSUB),
    ("S3", "the cover's line pointing to the structural notes was added after the pre-release site "
     "(2026-12-18); the replay writes the site layer's current COMPANION after the cover paragraph",
     'index: online `<div class="cover-intro"><p>When you study ...</p></div>` vs '
     '`<div class="cover-intro"><p>When you study ...</p><p>For structural estimation ...</p></div>`',
     r'(<div class="cover-intro"><p>(?:(?!</p>).)*</p>)(</div>)',
     r"\1" + sync.COMPANION.strip().replace("\\", "\\\\") + r"\2"),
]

# The frozen notes_en still ships KaTeX 0.16.22; commit 6964e91 upgraded the site copy to 0.19.0
# (notes_v3_en ships 0.19.0 as well). These three files are the only non-overlay bytes that differ.
KATEX_UPGRADED = {"assets/katex/katex.min.js", "assets/katex/katex.min.css", "assets/katex/auto-render.min.js"}

# Files that the site layer rewrites; everything else in the publish set is copied byte for byte.
OVERLAY_SUFFIXES = (".html", ".md")
OVERLAY_FILES = {"assets/notes.js", "assets/template.html", "assets/style.css"}


ONLINE_ONLY = {"S1", "S2", "S3"}


def norm(text: str, skip: str | None = None, online: bool = False) -> str:
    for rule, _what, _example, pattern, replacement in NORMALIZATIONS:
        if rule != skip and (online or rule not in ONLINE_ONLY):
            text = re.sub(pattern, replacement, text)
    return text.strip()


def git(*args: str, binary: bool = False):
    result = subprocess.run(["git", "-C", str(REPO), *args], check=True, capture_output=True)
    return result.stdout if binary else result.stdout.decode("utf-8")


def have_golden_commit() -> bool:
    return subprocess.run(["git", "-C", str(REPO), "cat-file", "-e", f"{GOLDEN_COMMIT}^{{commit}}"],
                          capture_output=True).returncode == 0


def online(path: str, binary: bool = False):
    return git("show", f"{GOLDEN_COMMIT}:{COLLECTION}/{path}", binary=binary)


def online_tree() -> dict:
    """Published path -> git blob id, for the collection at the golden commit."""
    tree = {}
    for line in git("ls-tree", "-r", GOLDEN_COMMIT, COLLECTION).splitlines():
        meta, path = line.split("\t", 1)
        tree[path[len(COLLECTION) + 1:]] = meta.split()[2]
    return tree


def blob_id(path: Path) -> str:
    data = path.read_bytes()
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def files_under(root: Path) -> set:
    return {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}


def make_online_site(root: Path) -> Path:
    """The two site-owned files `build --site` reads, taken from the golden commit."""
    for name in ("assets/style.css", "assets/notes.js"):
        target = root / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(online(name, binary=True))
    return root


def make_online_repo(root: Path) -> Path:
    """A repository-shaped copy of the golden site: _config.yml plus the collection's site files."""
    root.mkdir(parents=True, exist_ok=True)
    (root / "_config.yml").write_bytes(git("show", f"{GOLDEN_COMMIT}:_config.yml", binary=True))
    return make_online_site(root / COLLECTION)


def run_cli(*args: str, env: dict | None = None) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPTS / "sync_is_notes.py"), *map(str, args)],
                          capture_output=True, text=True, env=env)


def read_v3_toc() -> list:
    with open(NOTES_V3_EN / "toc_v3.tsv", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def chapter_order(js: str) -> list:
    block = re.search(r"var CHAPTER_ORDER = \[(.*?)\];", js, re.S).group(1)
    return re.findall(r"\{ file: '([^']+)', label: '((?:[^'\\]|\\.)*)' \}", block)


class TestGoldenV2Overlay(unittest.TestCase):
    """build --src notes_en reproduces the pre-release site at 6964e91."""

    @classmethod
    def setUpClass(cls):
        if not NOTES_EN.is_dir():
            raise unittest.SkipTest(f"frozen v2 source not on this machine: {NOTES_EN}")
        if not have_golden_commit():
            raise unittest.SkipTest(f"commit {GOLDEN_COMMIT} not in this repository")
        cls.tmp = tempfile.TemporaryDirectory()
        tmp = Path(cls.tmp.name)
        site = make_online_site(tmp / "site")
        empty = tmp / "no_redirects.tsv"
        empty.write_text("old_file\tkind\ttargets\tedition\tnote\n", encoding="utf-8")
        cls.out = tmp / "build"
        result = run_cli("build", "--src", NOTES_EN, "--site", site, "--redirects", empty,
                         "--version", OLD_VERSION, "--out", cls.out)
        if result.returncode != 0:
            cls.tmp.cleanup()
            raise AssertionError(f"build failed:\n{result.stdout}\n{result.stderr}")
        cls.tree = online_tree()

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_src_markdown_byte_identical(self):
        # Byte for byte once the golden sidebarsub line carries the renamed subtitle (rule S2).
        online_md = sorted(p for p in self.tree if p.startswith("src/"))
        self.assertEqual(online_md, sorted(f"src/{p.name}" for p in (self.out / "src").glob("*.md")))
        old, new = (f'sidebarsub: "{sub}"'.encode() for sub in (GOLDEN_SIDEBARSUB, sync.SIDEBARSUB))
        for path in online_md:
            with self.subTest(path=path):
                self.assertEqual(online(path, binary=True).replace(old, new), (self.out / path).read_bytes())

    def test_notes_js_byte_identical(self):
        self.assertEqual(online("assets/notes.js", binary=True), (self.out / "assets/notes.js").read_bytes())

    def test_style_css_byte_identical(self):
        self.assertEqual(online("assets/style.css", binary=True), (self.out / "assets/style.css").read_bytes())

    def test_pages_equal_online_after_norm(self):
        pages = sorted(p for p in self.tree if "/" not in p and p.endswith(".html") and p != "index.html")
        self.assertEqual(len(pages), 28)
        for page in pages:
            with self.subTest(page=page):
                self.assertEqual(norm(online(page), online=True),
                                 norm((self.out / page).read_text(encoding="utf-8")))

    def test_every_normalization_is_needed(self):
        pages = sorted(p for p in self.tree if "/" not in p and p.endswith(".html"))
        texts = [(online(page), (self.out / page).read_text(encoding="utf-8")) for page in pages]
        # P1 describes what pandoc 3.12.1 did to the line breaks of a multi-line $$ block. A later
        # pandoc (3.15) leaves them as the golden pages have them, so under it P1 has nothing to absorb.
        installed = subprocess.run(["pandoc", "--version"], capture_output=True, text=True).stdout.split("\n")[0]
        recorded = installed == f"pandoc {sync.PANDOC_VERSION}"
        for rule, *_ in NORMALIZATIONS:
            if rule == "P1" and not recorded:
                continue
            with self.subTest(rule=rule):
                self.assertTrue(any(norm(a, skip=rule, online=True) != norm(b, skip=rule) for a, b in texts),
                                f"{rule} absorbs no difference; drop it from NORMALIZATIONS")

    def test_index_equal_online_after_norm(self):
        self.assertEqual(norm(online("index.html"), online=True),
                         norm((self.out / "index.html").read_text(encoding="utf-8")))

    def test_template_differs_only_by_theme_init_line(self):
        built = (self.out / "assets/template.html").read_text(encoding="utf-8").splitlines(keepends=True)
        self.assertEqual(sum(1 for line in built if line == sync.THEME_INIT + "\n"), 1)
        without = "".join(line for line in built if line != sync.THEME_INIT + "\n")
        self.assertEqual(online("assets/template.html"), without)

    def test_install_reproduces_online_file_set(self):
        with tempfile.TemporaryDirectory() as dest:
            result = run_cli("install", "--build", self.out, "--dest", dest)
            self.assertEqual(result.returncode, 0, result.stderr)
            published = files_under(Path(dest))
            # Decision 7: the v2 validator is no longer published.
            self.assertEqual(set(self.tree) - {"validate_book.py"}, published)
            differing = sorted(p for p in published
                               if not p.endswith(OVERLAY_SUFFIXES) and p not in OVERLAY_FILES
                               and blob_id(Path(dest) / p) != self.tree[p])
            self.assertEqual(sorted(KATEX_UPGRADED), differing)


class TestV3Build(unittest.TestCase):
    """build --src notes_v3_en with the real redirect table and a new version."""

    @classmethod
    def setUpClass(cls):
        if not (NOTES_V3_EN / "toc_v3.tsv").is_file():
            raise unittest.SkipTest(f"v3 English workspace not on this machine: {NOTES_V3_EN}")
        if not have_golden_commit():
            raise unittest.SkipTest(f"commit {GOLDEN_COMMIT} not in this repository")
        cls.tmp = tempfile.TemporaryDirectory()
        tmp = Path(cls.tmp.name)
        site = make_online_repo(tmp / "repo")
        cls.out = tmp / "build"
        result = run_cli("build", "--src", NOTES_V3_EN, "--site", site, "--redirects", REDIRECTS,
                         "--version", NEW_VERSION, "--out", cls.out)
        if result.returncode != 0:
            cls.tmp.cleanup()
            raise AssertionError(f"build failed:\n{result.stdout}\n{result.stderr}")
        cls.toc = read_v3_toc()
        cls.pages = [f"{row['number']}_{row['slug']}.html" for row in cls.toc]

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def page(self, name: str) -> str:
        return (self.out / name).read_text(encoding="utf-8")

    def test_notes_js_has_39_entries_in_toc_order(self):
        entries = chapter_order(self.page("assets/notes.js"))
        self.assertEqual(len(entries), 39)
        self.assertEqual(entries[0], ("index.html", "Cover"))
        self.assertEqual(entries[1], ("introduction.html", "Introduction · How to Use"))
        expected = [(f"{row['number']}_{row['slug']}.html",
                     f"{row['number']} {row['en_short']}".replace("'", "\\'")) for row in self.toc]
        self.assertEqual(expected, entries[2:])
        template = self.page("assets/template.html")
        self.assertEqual(re.findall(r"\?v=([\w-]+)", template), [NEW_VERSION, NEW_VERSION])
        self.assertIn(f'assets/style.css?v={NEW_VERSION}"', template)
        self.assertIn(f'assets/notes.js?v={NEW_VERSION}"', template)

    def test_every_page_carries_new_version(self):
        stubs = [row["old_file"] for row in sync.load_redirects(REDIRECTS)]
        for name in ["index.html", "introduction.html", *self.pages, *stubs]:
            with self.subTest(page=name):
                html = self.page(name)
                self.assertIn(f'href="assets/style.css?v={NEW_VERSION}"', html)
                self.assertIn(f'src="assets/notes.js?v={NEW_VERSION}"', html)
                self.assertEqual(set(re.findall(r"\?v=(notes-ui-\d{8}[a-z]?)", html)), {NEW_VERSION})
        stale = sorted(p.relative_to(self.out).as_posix() for p in self.out.rglob("*")
                       if p.is_file() and OLD_VERSION.encode() in p.read_bytes())
        self.assertEqual([], stale)

    def test_redirect_targets_are_v3_pages(self):
        for row in sync.load_redirects(REDIRECTS):
            with self.subTest(old=row["old_file"]):
                self.assertTrue(set(row["targets"]) <= set(self.pages), row["targets"])

    def test_split_stub_lists_all_targets(self):
        descs = {f"{row['number']}_{row['slug']}.html": row["en_desc"] for row in self.toc}
        for old, (kind, targets) in APPENDIX_C.items():
            if kind != "split":
                continue
            with self.subTest(old=old):
                html = self.page(old)
                hrefs = re.findall(r'<a class="chapter-card" href="([^"]+)"', html)
                self.assertEqual(targets, hrefs)
                for target in targets:
                    self.assertIn(sync.html_escape(descs[target]), html)
                self.assertIn('<meta name="robots" content="noindex" />', html)
                self.assertIn(f'<link rel="canonical" href="{CANONICAL_BASE}{targets[0]}" />', html)
                self.assertNotIn("http-equiv", html)
                self.assertNotIn("location.replace", html)
        landing = self.page("05_estimation_mle_gmm.html")
        self.assertGreater(landing.index("Helix"), landing.rindex('<a class="chapter-card"'))

    def test_one_to_one_stub_keeps_hash(self):
        html = self.page("06_inference.html")
        self.assertIn('<script>location.replace("10_inference.html" + location.hash)</script>', html)
        self.assertIn('<meta http-equiv="refresh" content="0; url=10_inference.html" />', html)
        self.assertIn(f'<link rel="canonical" href="{CANONICAL_BASE}10_inference.html" />', html)
        self.assertIn('<div class="cover-sub">This page was Chapter 6 of the 27-chapter edition.</div>', html)
        self.assertRegex(html, r'This chapter is now <a href="10_inference.html">Chapter 10 · Inference: '
                               r'[^<]+</a> in the 37-chapter edition\.')
        html = self.page("05_m_estimation_nonlinear_regression.html")
        self.assertIn('<div class="cover-sub">This page was Chapter 5 of the 35-chapter edition.</div>', html)
        self.assertRegex(html, r'This chapter is now <a href="07_m_estimation_nonlinear_regression.html">'
                               r'Chapter 7 · M-Estimation[^<]+</a> in the 37-chapter edition\.')
        for old, (kind, targets) in {**APPENDIX_C, **EDITION_35}.items():
            if kind == "one":
                with self.subTest(old=old):
                    self.assertIn(f'location.replace("{targets[0]}" + location.hash)', self.page(old))
                    self.assertIn(f'<link rel="canonical" href="{CANONICAL_BASE}{targets[0]}" />', self.page(old))
                    self.assertNotIn('name="robots"', self.page(old))
        self.assertIn('<a href="22_did_beyond_binary.html">Chapter 22</a>', self.page("13_did_event_studies.html"))
        self.assertIn('<a href="14_binary_multinomial_response.html">Chapter 14</a>',
                      self.page("05_estimation_mle_gmm.html"))
        self.assertIn("In the 37-chapter edition its material is spread over Chapters 7, 8, 9 and 14.",
                      self.page("05_estimation_mle_gmm.html"))

    def test_file_nav_markers_kept(self):
        template = self.page("assets/template.html")
        block = re.search(r"<!-- TOC:FILE-NAV -->\n(.*?)<!-- /TOC:FILE-NAV -->", template, re.S)
        self.assertIsNotNone(block)
        self.assertEqual(re.findall(r'<a href="([^"]+)">', block.group(1)), self.pages)

    def test_rendered_pages_carry_site_layer(self):
        for name in ["introduction.html", *self.pages]:
            with self.subTest(page=name):
                html = self.page(name)
                self.assertIn(sync.THEME_INIT, html)
                self.assertIn('<div class="notes-topbar">', html)
                self.assertIn(f"<div class=\"sidebar-title\">{sync.SIDEBARTITLE}", norm(html))
        self.assertIn(f'<body class="{sync.INTRO_BODYCLASS}">', self.page("introduction.html"))

    def test_index_carries_site_layer(self):
        html = self.page("index.html")
        self.assertNotIn("<style>", html)
        self.assertNotIn("cover-sub-en", html)
        self.assertIn(sync.THEME_INIT, html)
        self.assertIn(sync.BACKLINK, html)
        self.assertIn(f'<footer class="cover-footer">{sync.SERIES}</footer>', html)
        self.assertEqual(re.findall(r'<a class="chapter-card" href="(\d\d_[^"]+)"', html), self.pages)
        self.assertEqual(html.count(sync.COMPANION), 1)
        self.assertLess(html.index('<div class="cover-intro">'), html.index(sync.COMPANION))
        self.assertLess(html.index(sync.COMPANION), html.index('<div class="chapter-grid">'))

    def test_page_count_follows_the_toc(self):
        self.assertEqual(sync.PAGE_COUNT, 2 + len(self.toc))
        self.assertEqual(len(self.toc), 37)
        self.assertFalse((self.out / "RENUMBERED_V37").exists())

    def test_install_publishes_only_the_publish_set(self):
        stubs = [row["old_file"] for row in sync.load_redirects(REDIRECTS)]
        with tempfile.TemporaryDirectory() as dest:
            result = run_cli("install", "--build", self.out, "--dest", dest)
            self.assertEqual(result.returncode, 0, result.stderr)
            published = files_under(Path(dest))
        top_html = sorted(p for p in published if "/" not in p and p.endswith(".html"))
        self.assertEqual(sorted(["index.html", "introduction.html", *self.pages, *stubs]), top_html)
        self.assertEqual(len(top_html), 2 + 37 + 23 + 31)
        for path in published:
            with self.subTest(path=path):
                self.assertFalse(path.startswith(("tools/", "demo")), path)
                self.assertNotIn(path, {"toc_v3.tsv", "validate_book.py", "RENUMBERED_V3", "RENUMBERED_V37"})
                self.assertTrue(path in top_html or path == "inline_figures.py"
                                or path.startswith(("src/", "code/", "assets/fig/", "assets/katex/"))
                                or path in {"assets/style.css", "assets/notes.js", "assets/template.html",
                                            "assets/wrap-tables.lua"}, path)


class TestRedirectTable(unittest.TestCase):

    def rows(self, edition: int) -> dict:
        return {row["old_file"]: (row["kind"], row["targets"]) for row in sync.load_redirects(REDIRECTS)
                if row["edition"] == edition}

    def test_redirects_cover_all_v2_names(self):
        rows = self.rows(27)
        self.assertEqual(len(rows), 23)
        self.assertEqual(rows, APPENDIX_C)
        if have_golden_commit():
            names = git("ls-tree", "--name-only", GOLDEN_COMMIT, f"{COLLECTION}/").split()
            v2_pages = {Path(n).name for n in names if re.fullmatch(r"\d\d_.+\.html", Path(n).name)
                        and int(Path(n).name[:2]) >= 5}
            self.assertEqual(v2_pages, set(rows))

    def test_redirects_cover_all_35_chapter_names(self):
        rows = self.rows(35)
        self.assertEqual(len(rows), 31)
        self.assertEqual(rows, EDITION_35)
        self.assertEqual(len(sync.load_redirects(REDIRECTS)), 23 + 31)
        if subprocess.run(["git", "-C", str(REPO), "cat-file", "-e", f"{V35_COMMIT}^{{commit}}"],
                          capture_output=True).returncode == 0:
            # Every chapter page of the published 35-chapter edition, read from its notes.js.
            js = git("show", f"{V35_COMMIT}:{COLLECTION}/assets/notes.js")
            v35_pages = [name for name, _label in chapter_order(js)[2:]]
            self.assertEqual(len(v35_pages), 35)
            self.assertEqual({name for name in v35_pages if int(name[:2]) >= 5}, set(rows))

    def test_no_redirect_hops_or_shadows_a_page(self):
        rows = sync.load_redirects(REDIRECTS)
        olds = {row["old_file"] for row in rows}
        new_pages = {target for kind, targets in [*APPENDIX_C.values(), *EDITION_35.values()] for target in targets}
        new_pages |= {"index.html", "introduction.html", "01_consumer_producer_welfare.html", "02_game_theory.html",
                      "03_information_mechanism_design.html", "04_pricing_imperfect_competition.html",
                      "05_production_technology_firm.html", "06_networks_social_learning.html"}
        for row in rows:
            with self.subTest(old=row["old_file"]):
                self.assertNotIn(row["old_file"], new_pages)
                self.assertFalse(set(row["targets"]) & olds)
        # No old name lands on the chapter that now carries its number: 05_... of the 35-chapter edition
        # goes to Chapter 7, not to the new Chapter 5.
        self.assertEqual(self.rows(35)["05_m_estimation_nonlinear_regression.html"][1],
                         ["07_m_estimation_nonlinear_regression.html"])

    def test_notes_name_the_moved_material(self):
        notes = {row["old_file"]: row["note"] for row in sync.load_redirects(REDIRECTS)}
        self.assertIn("Chapter 22", notes["13_did_event_studies.html"])
        self.assertIn("DID_M", notes["13_did_event_studies.html"])
        self.assertIn("Chapter 14", notes["05_estimation_mle_gmm.html"])
        self.assertIn("Helix", notes["05_estimation_mle_gmm.html"])

    def test_edition_column(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "r.tsv"
            path.write_text("old_file\tkind\ttargets\tedition\tnote\n"
                            "06_inference.html\tone\t10_inference.html\t27\n"
                            "08_inference.html\tone\t10_inference.html\t35\tMoved.\n", encoding="utf-8")
            rows = sync.load_redirects(path)
        self.assertEqual([(row["old_file"], row["edition"], row["note"]) for row in rows],
                         [("06_inference.html", 27, ""), ("08_inference.html", 35, "Moved.")])

    def test_load_rejects_bad_rows(self):
        bad = {
            "unknown kind": "06_inference.html\tmove\t08_inference.html\t27\t\n",
            "one with two targets": "06_inference.html\tone\t08_inference.html,09_x.html\t27\t\n",
            "split with one target": "07_panel.html\tsplit\t10_linear_panel_fe_re.html\t27\t\n",
            "duplicate old file": "06_inference.html\tone\t08_inference.html\t27\t\n" * 2,
            "no edition": "06_inference.html\tone\t08_inference.html\n",
            "edition not a number": "06_inference.html\tone\t08_inference.html\tv2\t\n",
            "edition zero": "06_inference.html\tone\t08_inference.html\t0\t\n",
            "too many fields": "06_inference.html\tone\t08_inference.html\t27\tnote\textra\n",
            "a target that is a redirect": ("06_inference.html\tone\t08_inference.html\t27\t\n"
                                            "08_inference.html\tone\t10_inference.html\t35\t\n"),
        }
        for name, body in bad.items():
            with self.subTest(case=name), tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "r.tsv"
                path.write_text("old_file\tkind\ttargets\tedition\tnote\n" + body, encoding="utf-8")
                with self.assertRaises(ValueError):
                    sync.load_redirects(path)
        with tempfile.TemporaryDirectory() as tmp:  # the table before the edition column
            path = Path(tmp) / "r.tsv"
            path.write_text("old_file\tkind\ttargets\tnote\n06_inference.html\tone\t08_inference.html\t\n",
                            encoding="utf-8")
            with self.assertRaises(ValueError):
                sync.load_redirects(path)

    def test_config_keeps_every_redirect_out_of_the_sitemap(self):
        config = (REPO / "_config.yml").read_text(encoding="utf-8")
        scoped = re.findall(r'^  - scope:\n      path: "([^"]+)"\n    values:\n      sitemap: false$', config, re.M)
        rows = sync.load_redirects(REDIRECTS)
        self.assertTrue({f"{COLLECTION}/{row['old_file']}" for row in rows} <= set(scoped))
        self.assertIn(gen.yaml_defaults(rows), config)


MINI_MIGRATION = """old_number\told_slug\tnew_number\tnew_slug\tartifact_action\tnote
intro\tintroduction\tintro\tintroduction\tkeep\t
01\ta\t01\ta\tkeep\t
09\tnew\t02\tnew\tstaged\t
02\tb\t03\tb\tshift+1\t
03\tc\t04\tc\tshift+1\t
"""
MINI_TABLE = """old_file\tkind\ttargets\tnote
02_old.html\tsplit\t02_b.html,03_c.html\tPart of it is now in Chapter 3.
"""


class TestMakeRedirects(unittest.TestCase):
    """make_is_notes_redirects.py on a three-chapter edition that becomes four chapters."""

    def make(self, tmp: str, migration: str = MINI_MIGRATION, table: str = MINI_TABLE) -> list:
        mig, tab = Path(tmp) / "m.tsv", Path(tmp) / "t.tsv"
        mig.write_text(migration, encoding="utf-8")
        tab.write_text(table, encoding="utf-8")
        names, numbers, new_pages = gen.load_migration(mig)
        return gen.renumber(gen.load_table(tab, 2), names, numbers, new_pages, 3)

    def test_retargets_older_rows_in_one_hop_and_adds_the_replaced_edition(self):
        with tempfile.TemporaryDirectory() as tmp:
            rows = self.make(tmp)
            self.assertEqual(gen.table_text(rows),
                             "old_file\tkind\ttargets\tedition\tnote\n"
                             "02_old.html\tsplit\t03_b.html,04_c.html\t2\tPart of it is now in Chapter 4.\n"
                             "02_b.html\tone\t03_b.html\t3\n"
                             "03_c.html\tone\t04_c.html\t3\n")
            # The staged chapter 09 was never published under that number, so it gets no redirect.
            again = self.make(tmp, table=gen.table_text(rows))
            self.assertEqual(gen.table_text(again), gen.table_text(rows))
            # The rows load in the sync script as they are written.
            path = Path(tmp) / "out.tsv"
            path.write_text(gen.table_text(rows), encoding="utf-8")
            self.assertEqual([row["edition"] for row in sync.load_redirects(path)], [2, 3, 3])

    def test_refuses_collisions(self):
        cases = {
            "an older name is a new page": MINI_TABLE + "03_b.html\tone\t02_b.html\t\n",
            "an older name is a replaced-edition name": MINI_TABLE + "02_b.html\tone\t03_c.html\t\n",
            "an older name is the cover": MINI_TABLE.replace("02_old.html", "index.html"),
        }
        for case, table in cases.items():
            with self.subTest(case=case), tempfile.TemporaryDirectory() as tmp:
                with self.assertRaises(gen.TableError):
                    self.make(tmp, table=table)
        with tempfile.TemporaryDirectory() as tmp:  # a replaced-edition name that is also a new page name
            migration = MINI_MIGRATION.replace("03\tc\t04\tc", "03\tc\t04\tb_twin").replace(
                "02\tb\t03\tb", "02\tb\t03\tc")
            with self.assertRaises(gen.TableError):
                self.make(tmp, migration=migration, table="old_file\tkind\ttargets\tnote\n")

    def test_real_table_is_the_generator_output(self):
        if not MIGRATION.is_file():
            self.skipTest(f"migration table not on this machine: {MIGRATION}")
        names, numbers, new_pages = gen.load_migration(MIGRATION)
        rows = gen.renumber(gen.load_table(REDIRECTS, 27), names, numbers, new_pages, 35)
        self.assertEqual(gen.table_text(rows), REDIRECTS.read_text(encoding="utf-8"))


CHAPTER_YAML = """---
title: "Inference: Delta Method, Bootstrap, Clustering & Testing"
subtitle: "Honest Standard Errors"
seriesline: "Foundations of Information Systems Economics · Chapter 8"
series: "Foundations of Information Systems Economics"
sidebartitle: "Foundations of IS Economics"
sidebarsub: "Graduate Empirical Methods"
chapterlabel: "Chapter 8 · Inference: Delta Method, Bootstrap, Clustering & Testing"
---

## Introduction

series: "body text is not front matter"
"""


class TestSiteYaml(unittest.TestCase):

    def test_site_yaml_fields(self):
        out = sync.site_yaml(CHAPTER_YAML)
        self.assertEqual(out, CHAPTER_YAML
                         .replace('series: "Foundations of Information Systems Economics"\n',
                                  f'series: "{sync.SERIES}"\n', 1)
                         .replace('sidebartitle: "Foundations of IS Economics"',
                                  f'sidebartitle: "{sync.SIDEBARTITLE}"')
                         .replace('sidebarsub: "Graduate Empirical Methods"',
                                  f'sidebarsub: "{sync.SIDEBARSUB}"'))
        self.assertNotIn("bodyclass", out)
        self.assertIn('series: "body text is not front matter"', out)

    def test_site_yaml_intro_gets_bodyclass(self):
        out = sync.site_yaml(CHAPTER_YAML, intro=True)
        self.assertIn(f'chapterlabel: "Chapter 8 · Inference: Delta Method, Bootstrap, Clustering & Testing"\n'
                      f'bodyclass: "{sync.INTRO_BODYCLASS}"\n---\n', out)
        self.assertEqual(out, sync.site_yaml(out, intro=True))

    def test_site_yaml_requires_each_field(self):
        for key in ("series", "sidebartitle", "sidebarsub"):
            with self.subTest(key=key):
                text = re.sub(rf"^{key}: .*\n", "", CHAPTER_YAML, count=1, flags=re.M)
                with self.assertRaises(ValueError):
                    sync.site_yaml(text)


MINI_TEMPLATE = """<html>
<head>
  <title>$title$</title>
  <link rel="stylesheet" href="assets/style.css" />
</head>
<body>
<div class="file-nav">
      <!-- TOC:FILE-NAV -->
      <a href="01_a.html">01 A</a>
      <!-- /TOC:FILE-NAV -->
</div>
$body$
</body>
</html>
"""


class TestSiteTemplate(unittest.TestCase):

    def test_site_template_adds_the_five_pieces(self):
        out = sync.site_template(MINI_TEMPLATE, NEW_VERSION)
        self.assertEqual(out, MINI_TEMPLATE
                         .replace('  <link rel="stylesheet" href="assets/style.css" />\n',
                                  f'{sync.THEME_INIT}\n'
                                  f'  <link rel="stylesheet" href="assets/style.css?v={NEW_VERSION}" />\n')
                         .replace("<body>\n", '<body$if(bodyclass)$ class="$bodyclass$"$endif$>\n'
                                  + sync.TOPBAR + "\n")
                         .replace("</body>\n", f'<script defer src="assets/notes.js?v={NEW_VERSION}"></script>\n'
                                  "</body>\n"))

    def test_site_template_rejects_a_missing_anchor(self):
        for anchor in ('  <link rel="stylesheet" href="assets/style.css" />\n', "<body>\n", "</body>\n"):
            with self.subTest(anchor=anchor):
                with self.assertRaises(ValueError):
                    sync.site_template(MINI_TEMPLATE.replace(anchor, ""), NEW_VERSION)
        with self.assertRaises(ValueError):
            sync.site_template(sync.site_template(MINI_TEMPLATE, NEW_VERSION), NEW_VERSION)


OLD_JS = """(function () {
  var CHAPTER_ORDER = [
    { file: 'index.html', label: 'Cover' },
    { file: '01_old.html', label: '01 Old' }
  ];
  var other = 'assets/x.css?v=notes-ui-20260822';
}());
"""


class TestNotesJs(unittest.TestCase):

    def test_notes_js_replaces_only_chapter_order(self):
        rows = [{"number": "01", "slug": "a", "en_short": "Consumer, Producer & Welfare"},
                {"number": "02", "slug": "b", "en_short": "Sant'Anna"}]
        out = sync.notes_js(OLD_JS, rows, NEW_VERSION)
        self.assertEqual(out, """(function () {
  var CHAPTER_ORDER = [
    { file: 'index.html', label: 'Cover' },
    { file: 'introduction.html', label: 'Introduction · How to Use' },
    { file: '01_a.html', label: '01 Consumer, Producer & Welfare' },
    { file: '02_b.html', label: '02 Sant\\'Anna' }
  ];
  var other = 'assets/x.css?v=notes-ui-20261022b';
}());
""")

    def test_notes_js_needs_the_array(self):
        with self.assertRaises(ValueError):
            sync.notes_js("(function () {}());\n", [], NEW_VERSION)


TITLES = {"08_inference.html": "Inference: Delta Method, Bootstrap, Clustering & Testing",
          "20_did_beyond_binary.html": "DiD II: Fuzzy, Continuous & Switching Treatments",
          "21_regression_discontinuity.html": "Regression Discontinuity Designs",
          "22_synthetic_control_factor_models.html": "Synthetic Control and Panel Factor Models"}
DESCS = {"21_regression_discontinuity.html": "Continuity-based identification & more",
         "22_synthetic_control_factor_models.html": "Synthetic control <inference>"}


class TestStubHtml(unittest.TestCase):

    def test_one_to_one_stub(self):
        row = {"old_file": "06_inference.html", "kind": "one", "targets": ["08_inference.html"], "edition": 27,
               "note": "Tests & notes."}
        html = sync.stub_html(row, TITLES, NEW_VERSION, canonical_base=CANONICAL_BASE, edition=37)
        self.assertNotIn('name="robots"', html)
        self.assertIn(f'<link rel="canonical" href="{CANONICAL_BASE}08_inference.html" />', html)
        self.assertIn('<meta http-equiv="refresh" content="0; url=08_inference.html" />', html)
        self.assertIn('<script>location.replace("08_inference.html" + location.hash)</script>', html)
        self.assertIn('This chapter is now <a href="08_inference.html">Chapter 8 · Inference: Delta Method, '
                      'Bootstrap, Clustering &amp; Testing</a> in the 37-chapter edition.', html)
        self.assertIn('<div class="cover-sub">This page was Chapter 6 of the 27-chapter edition.</div>', html)
        self.assertIn("Tests &amp; notes.", html)
        self.assertIn(f'href="assets/style.css?v={NEW_VERSION}"', html)
        self.assertIn(sync.THEME_INIT, html)
        self.assertLess(html.index("location.replace"), html.index("http-equiv"))

    def test_split_landing_page(self):
        row = {"old_file": "14_rdd_synthetic_control.html", "kind": "split",
               "targets": ["21_regression_discontinuity.html", "22_synthetic_control_factor_models.html"],
               "edition": 27, "note": "The old case study is in Chapter 22."}
        html = sync.stub_html(row, TITLES, NEW_VERSION, canonical_base=CANONICAL_BASE, edition=37, descs=DESCS)
        self.assertIn('<div class="cover-sub">This page was Chapter 14 of the 27-chapter edition.</div>', html)
        self.assertIn("In the 37-chapter edition its material is spread over Chapters 21 and 22.", html)
        self.assertEqual(re.findall(r'<a class="chapter-card" href="([^"]+)"', html), row["targets"])
        self.assertIn(f'<link rel="canonical" href="{CANONICAL_BASE}21_regression_discontinuity.html" />', html)
        # The note follows the cards, so the prompt leads straight into them.
        self.assertGreater(html.index("The old case study"), html.rindex('<a class="chapter-card"'))
        self.assertLess(html.index("Pick the one you were looking for"), html.index('<div class="chapter-grid">'))
        self.assertIn('<meta name="robots" content="noindex" />', html)
        self.assertIn("Continuity-based identification &amp; more", html)
        self.assertIn("Synthetic control &lt;inference&gt;", html)
        self.assertNotIn("http-equiv", html)
        self.assertNotIn("location", html)
        self.assertIn(f'src="assets/notes.js?v={NEW_VERSION}"', html)

    def test_note_links_the_chapters_it_names(self):
        row = {"old_file": "13_did_event_studies.html", "kind": "one", "targets": ["08_inference.html"],
               "edition": 27, "note": "DID_M is now in Chapter 20; Chapter 99 does not exist."}
        html = sync.stub_html(row, TITLES, NEW_VERSION, canonical_base=CANONICAL_BASE, edition=37)
        self.assertIn('<p>DID_M is now in <a href="20_did_beyond_binary.html">Chapter 20</a>; '
                      "Chapter 99 does not exist.</p>", html)

    def test_split_landing_page_needs_descriptions(self):
        row = {"old_file": "14_rdd_synthetic_control.html", "kind": "split",
               "targets": ["21_regression_discontinuity.html", "22_synthetic_control_factor_models.html"],
               "edition": 27, "note": ""}
        with self.assertRaises(ValueError):
            sync.stub_html(row, TITLES, NEW_VERSION, canonical_base=CANONICAL_BASE, edition=37)

    def test_stub_names_the_edition_of_its_row(self):
        row = {"old_file": "06_maximum_likelihood.html", "kind": "one", "targets": ["08_inference.html"],
               "edition": 35, "note": ""}
        html = sync.stub_html(row, TITLES, NEW_VERSION, canonical_base=CANONICAL_BASE, edition=37)
        self.assertIn('<div class="cover-sub">This page was Chapter 6 of the 35-chapter edition.</div>', html)
        self.assertIn("in the 37-chapter edition.</p>", html)


class TestCanonicalBase(unittest.TestCase):

    def site(self, tmp: str, config: str | None) -> Path:
        root = Path(tmp)
        if config is not None:
            (root / "_config.yml").write_text(config, encoding="utf-8")
        site = root / COLLECTION
        site.mkdir(parents=True)
        return site

    def test_reads_url_and_baseurl_from_the_site_config(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = self.site(tmp, 'title: x\nurl                      : "https://example.org/"\nbaseurl: "/blog"\n'
                                  'author:\n  url: "https://wrong.example"\n')
            self.assertEqual(sync.canonical_base(site), f"https://example.org/blog/{COLLECTION}/")

    def test_baseurl_is_optional(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = self.site(tmp, "url: https://example.org\n")
            self.assertEqual(sync.canonical_base(site), f"https://example.org/{COLLECTION}/")

    def test_needs_a_config_with_a_url(self):
        for config in (None, "author:\n  url: https://wrong.example\n"):
            with self.subTest(config=config), tempfile.TemporaryDirectory() as tmp:
                with self.assertRaises(sync.BuildError):
                    sync.canonical_base(self.site(tmp, config))

    def test_the_real_site(self):
        self.assertEqual(sync.canonical_base(REPO / COLLECTION), CANONICAL_BASE)

    def test_version_may_carry_a_letter(self):
        self.assertTrue(sync.VERSION.fullmatch("notes-ui-20261022b"))
        self.assertFalse(sync.VERSION.fullmatch("notes-ui-20261022bb"))
        self.assertIn("?v=notes-ui-20261023'", sync.notes_js(OLD_JS.replace("20260822", "20260822b"), [], "notes-ui-20261023"))


def make_build(root: Path) -> Path:
    """A minimal build tree, with tooling the publish set must leave out."""
    files = {
        "index.html": "<html></html>", "introduction.html": "i", "01_a.html": "a", "06_inference.html": "stub",
        "assets/style.css": "css", "assets/notes.js": "js", "assets/template.html": "t",
        "assets/wrap-tables.lua": "lua", "assets/fig/f.svg": "<svg/>", "assets/katex/katex.min.js": "k",
        "src/01_a.md": "md", "src/introduction.md": "md", "code/01_a/run.R": "R", "inline_figures.py": "py",
        "tools/toc.py": "py", "toc_v3.tsv": "tsv", "validate_book.py": "py", "assets/fig/.DS_Store": "",
        "code/01_a/__pycache__/x.pyc": "", "demo.html": "demo", "src/demo.md": "demo", "RENUMBERED_V3": "",
        "RENUMBERED_V37": "",
    }
    for name, body in files.items():
        (root / name).parent.mkdir(parents=True, exist_ok=True)
        (root / name).write_text(body, encoding="utf-8")
    (root / sync.BUILD_MARKER).write_text(sync.BUILD_COMPLETE + "\n", encoding="utf-8")
    return root


class TestBuildErrors(unittest.TestCase):

    @unittest.skipUnless(Path("/usr/bin/python3").is_file(), "no system python3")
    def test_runs_on_the_system_python(self):
        # macOS ships Python 3.9 as /usr/bin/python3; a shell without Homebrew first on PATH uses it.
        result = subprocess.run(["/usr/bin/python3", "-B", str(SCRIPTS / "sync_is_notes.py"), "--help"],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_missing_pandoc_is_reported_without_traceback(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            for name in ("ws/index.html", "ws/assets/template.html", "ws/src/introduction.md", "ws/inline_figures.py",
                         "site/assets/style.css", "site/assets/notes.js"):
                (tmp / name).parent.mkdir(parents=True, exist_ok=True)
                (tmp / name).write_text("x", encoding="utf-8")
            (tmp / "_config.yml").write_text("url: https://example.org\n", encoding="utf-8")
            result = run_cli("build", "--src", tmp / "ws", "--site", tmp / "site",
                             "--redirects", write_redirects(tmp / "r.tsv"), "--version", NEW_VERSION,
                             "--out", tmp / "out", env={**os.environ, "PATH": str(tmp / "empty")})
            self.assertEqual(result.returncode, 2, result.stderr)
            self.assertIn("pandoc", result.stderr)
            self.assertNotIn("Traceback", result.stderr)
            self.assertFalse((tmp / "out").exists())


class TestInstall(unittest.TestCase):

    def test_publish_set_excludes_tooling(self):
        with tempfile.TemporaryDirectory() as tmp:
            build = make_build(Path(tmp) / "build")
            dest = Path(tmp) / "dest"
            for name, body in {"index.html": f"<h1>{sync.SIDEBARTITLE}</h1>", "validate_book.py": "v2", "27_quick_reference.html": "v2",
                               "src/27_quick_reference.md": "v2", "assets/fig/old.svg": "v2"}.items():
                (dest / name).parent.mkdir(parents=True, exist_ok=True)
                (dest / name).write_text(body, encoding="utf-8")
            result = run_cli("install", "--build", build, "--dest", dest)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(files_under(dest), {
                "index.html", "introduction.html", "01_a.html", "06_inference.html", "assets/style.css",
                "assets/notes.js", "assets/template.html", "assets/wrap-tables.lua", "assets/fig/f.svg",
                "assets/katex/katex.min.js", "src/01_a.md", "src/introduction.md", "code/01_a/run.R",
                "inline_figures.py"})
            self.assertEqual((dest / "index.html").read_text(encoding="utf-8"), "<html></html>")

    def test_install_refuses_a_foreign_dest(self):
        with tempfile.TemporaryDirectory() as tmp:
            build = make_build(Path(tmp) / "build")
            dest = Path(tmp) / "elsewhere"
            dest.mkdir()
            (dest / "precious.txt").write_text("keep", encoding="utf-8")
            result = run_cli("install", "--build", build, "--dest", dest)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(files_under(dest), {"precious.txt"})
            # A sibling collection has an index.html too, but not this book's cover.
            (dest / "index.html").write_text("<h1>From Choices to Counterfactuals</h1>", encoding="utf-8")
            result = run_cli("install", "--build", build, "--dest", dest)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(files_under(dest), {"precious.txt", "index.html"})

    def test_install_refuses_a_tree_that_is_not_a_build(self):
        with tempfile.TemporaryDirectory() as tmp:
            build = make_build(Path(tmp) / "build")
            (build / sync.BUILD_MARKER).unlink()
            result = run_cli("install", "--build", build, "--dest", Path(tmp) / "dest")
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse((Path(tmp) / "dest").exists())

    def test_install_refuses_overlapping_build_and_dest(self):
        with tempfile.TemporaryDirectory() as tmp:
            nest = Path(tmp) / "nest"
            build = make_build(nest / "b")
            (nest / "index.html").write_text(f"<h1>{sync.SIDEBARTITLE}</h1>", encoding="utf-8")
            before = files_under(nest)
            for dest in (nest, build / "site"):
                with self.subTest(dest=dest):
                    result = run_cli("install", "--build", build, "--dest", dest)
                    self.assertEqual(result.returncode, 2, result.stderr)
                    self.assertNotIn("Traceback", result.stderr)
                    self.assertEqual(files_under(nest), before)

    def test_install_refuses_an_unfinished_build(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            for name in ("ws/index.html", "ws/assets/template.html", "ws/src/introduction.md", "ws/inline_figures.py",
                         "site/assets/style.css", "site/assets/notes.js"):
                (tmp / name).parent.mkdir(parents=True, exist_ok=True)
                (tmp / name).write_text("no front matter, no file-nav", encoding="utf-8")
            (tmp / "_config.yml").write_text("url: https://example.org\n", encoding="utf-8")
            redirects = write_redirects(tmp / "r.tsv")
            result = run_cli("build", "--src", tmp / "ws", "--site", tmp / "site", "--redirects", redirects,
                             "--version", NEW_VERSION, "--out", tmp / "out")
            self.assertEqual(result.returncode, 2, result.stderr)
            self.assertTrue((tmp / "out" / sync.BUILD_MARKER).is_file())
            result = run_cli("install", "--build", tmp / "out", "--dest", tmp / "dest")
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("did not finish", result.stderr)
            self.assertFalse((tmp / "dest").exists())


def make_site(root: Path, stub_target: str = "08_c.html") -> Path:
    """A minimal _site that passes check: 39 pages, one one-to-one stub, a sitemap without it."""
    coll = root / COLLECTION
    (coll / "assets").mkdir(parents=True)
    (coll / "assets/style.css").write_text("css", encoding="utf-8")
    (root / "notes").mkdir(exist_ok=True)
    (root / "notes/index.html").write_text("<html></html>", encoding="utf-8")
    chapters = [f"{n:02d}_c.html" for n in range(1, 38)]
    pages = ["index.html", "introduction.html", *chapters]
    for i, page in enumerate(pages):
        nxt = pages[(i + 1) % len(pages)]
        (coll / page).write_text(
            f'<html><head><link rel="stylesheet" href="assets/style.css?v={NEW_VERSION}" /></head><body>'
            f'<a href="/notes/">back</a><a href="https://example.org/x">ext</a><a href="#top">top</a>'
            f'<h2 id="top">T</h2><a href="{nxt}#top">next</a><img src="data:image/png;base64,AAAA" />'
            f'</body></html>', encoding="utf-8")
    (coll / "06_old.html").write_text(
        f'<html><head><link rel="canonical" href="{CANONICAL_BASE}{stub_target}" />'
        f'<script>location.replace("{stub_target}" + location.hash)</script>'
        f'<meta http-equiv="refresh" content="0; url={stub_target}" />'
        f'</head><body><a href="{stub_target}">moved</a></body></html>', encoding="utf-8")
    urls = [f"{SITE_URL}/{COLLECTION}/"] + [f"{SITE_URL}/{COLLECTION}/{p}" for p in pages[1:]]
    urls.append(f"{SITE_URL}/about/")
    (root / "sitemap.xml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?><urlset>'
        + "".join(f"<url><loc>{u}</loc></url>" for u in urls) + "</urlset>", encoding="utf-8")
    return root


def write_redirects(path: Path, target: str = "08_c.html") -> Path:
    path.write_text(f"old_file\tkind\ttargets\tedition\tnote\n06_old.html\tone\t{target}\t35\t\n",
                    encoding="utf-8")
    return path


class TestCheck(unittest.TestCase):

    def check(self, site: Path, redirects: Path) -> subprocess.CompletedProcess:
        return run_cli("check", "--site-root", site, "--collection", COLLECTION, "--redirects", redirects)

    def test_check_passes_a_clean_site(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = make_site(Path(tmp) / "_site")
            result = self.check(site, write_redirects(Path(tmp) / "r.tsv"))
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertEqual(sync.check_site(site, COLLECTION, Path(tmp) / "r.tsv"), [])

    def test_check_flags_broken_link(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = make_site(Path(tmp) / "_site")
            page = site / COLLECTION / "03_c.html"
            page.write_text(page.read_text(encoding="utf-8").replace("</body>", '<a href="missing.html">x</a></body>'),
                            encoding="utf-8")
            result = self.check(site, write_redirects(Path(tmp) / "r.tsv"))
            self.assertEqual(result.returncode, 1)
            self.assertIn("missing.html", result.stdout)
            self.assertIn("03_c.html", result.stdout)

    def test_check_flags_missing_anchor(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = make_site(Path(tmp) / "_site")
            page = site / COLLECTION / "04_c.html"
            page.write_text(page.read_text(encoding="utf-8").replace("</body>", '<a href="#nowhere">x</a>'
                                                                     '<a href="05_c.html#gone">y</a></body>'),
                            encoding="utf-8")
            errors = sync.check_site(site, COLLECTION, write_redirects(Path(tmp) / "r.tsv"))
            self.assertEqual(len(errors), 2, errors)
            self.assertTrue(any("#nowhere" in e for e in errors), errors)
            self.assertTrue(any("05_c.html#gone" in e for e in errors), errors)

    def test_check_flags_published_tooling(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = make_site(Path(tmp) / "_site")
            coll = site / COLLECTION
            for name in ("src/01_c.md", "code/run.R", "tools/toc.py", "toc_v3.tsv", "inline_figures.py",
                         "assets/template.html", "assets/wrap-tables.lua"):
                (coll / name).parent.mkdir(parents=True, exist_ok=True)
                (coll / name).write_text('<link rel="stylesheet" href="$css$" />', encoding="utf-8")
            (coll / "tools/report.html").write_text('<a href="missing.html">x</a>', encoding="utf-8")
            errors = sync.check_site(site, COLLECTION, write_redirects(Path(tmp) / "r.tsv"))
            for name in ("src", "code", "tools", "toc_v3.tsv", "inline_figures.py", "assets/template.html",
                         "assets/wrap-tables.lua"):
                self.assertTrue(any(name in e for e in errors), (name, errors))
            self.assertTrue(all(e.endswith("must not be published") for e in errors), errors)

    def test_check_flags_redirect_without_target(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = make_site(Path(tmp) / "_site", stub_target="99_gone.html")
            errors = sync.check_site(site, COLLECTION, write_redirects(Path(tmp) / "r.tsv", "99_gone.html"))
            self.assertTrue(any("99_gone.html" in e and "06_old.html" in e for e in errors), errors)

    def test_check_flags_redirect_that_is_not_a_stub(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = make_site(Path(tmp) / "_site")
            (site / COLLECTION / "06_old.html").write_text('<html><a href="08_c.html">old page</a></html>',
                                                         encoding="utf-8")
            errors = sync.check_site(site, COLLECTION, write_redirects(Path(tmp) / "r.tsv"))
            self.assertTrue(any("06_old.html" in e for e in errors), errors)

    def test_check_flags_redirect_behaviour(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = make_site(Path(tmp) / "_site")
            stub = site / COLLECTION / "06_old.html"
            stub.write_text(stub.read_text(encoding="utf-8").replace(" + location.hash", ""), encoding="utf-8")
            errors = sync.check_site(site, COLLECTION, write_redirects(Path(tmp) / "r.tsv"))
            self.assertTrue(any("06_old.html" in e and "location.hash" in e for e in errors), errors)
            # A split row is a landing page and must not redirect.
            split = Path(tmp) / "split.tsv"
            split.write_text("old_file\tkind\ttargets\tedition\tnote\n06_old.html\tsplit\t08_c.html,09_c.html\t35\t\n",
                             encoding="utf-8")
            errors = sync.check_site(site, COLLECTION, split)
            self.assertTrue(any("06_old.html" in e and "landing page" in e for e in errors), errors)

    def test_check_one_to_one_rules(self):
        cases = {"noindex": ("<head>", '<head><meta name="robots" content="noindex" />'),
                 "canonical": (f'href="{CANONICAL_BASE}08_c.html"', 'href="08_c.html"')}
        for word, (old, new) in cases.items():
            with self.subTest(word=word), tempfile.TemporaryDirectory() as tmp:
                site = make_site(Path(tmp) / "_site")
                stub = site / COLLECTION / "06_old.html"
                stub.write_text(stub.read_text(encoding="utf-8").replace(old, new), encoding="utf-8")
                errors = sync.check_site(site, COLLECTION, write_redirects(Path(tmp) / "r.tsv"))
                self.assertTrue(any("06_old.html" in e and word in e for e in errors), errors)

    def test_check_landing_page_rules(self):
        landing = (f'<html><head><meta name="robots" content="noindex" />'
                   f'<link rel="canonical" href="{CANONICAL_BASE}08_c.html" /></head><body>'
                   f'<a class="chapter-card" href="08_c.html">8</a><a class="chapter-card" href="09_c.html">9</a>'
                   f'</body></html>')
        with tempfile.TemporaryDirectory() as tmp:
            site = make_site(Path(tmp) / "_site")
            split = Path(tmp) / "split.tsv"
            split.write_text("old_file\tkind\ttargets\tedition\tnote\n06_old.html\tsplit\t08_c.html,09_c.html\t35\t\n",
                             encoding="utf-8")
            stub = site / COLLECTION / "06_old.html"
            stub.write_text(landing, encoding="utf-8")
            self.assertEqual(sync.check_site(site, COLLECTION, split), [])
            stub.write_text(landing.replace('<meta name="robots" content="noindex" />', ""), encoding="utf-8")
            errors = sync.check_site(site, COLLECTION, split)
            self.assertTrue(any("06_old.html" in e and "noindex" in e for e in errors), errors)

    def test_check_flags_sitemap(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = make_site(Path(tmp) / "_site")
            sitemap = site / "sitemap.xml"
            sitemap.write_text(sitemap.read_text(encoding="utf-8").replace(
                "</urlset>", f"<url><loc>{SITE_URL}/{COLLECTION}/06_old.html</loc></url></urlset>"),
                encoding="utf-8")
            errors = sync.check_site(site, COLLECTION, write_redirects(Path(tmp) / "r.tsv"))
            self.assertTrue(any("sitemap" in e and "06_old.html" in e for e in errors), errors)
            self.assertTrue(any("sitemap" in e and "40" in e for e in errors), errors)


if __name__ == "__main__":
    unittest.main()
