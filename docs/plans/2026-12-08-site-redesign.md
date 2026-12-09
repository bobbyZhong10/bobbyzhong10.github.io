# Site Redesign Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Restyle every main-site page to the approved design. The home page gets a Penn-navy title band with the photo on the left, then the about text, then a navy PhD block. Inner pages become a card-free single column set in Libre Franklin.

**Architecture:**
- **Markup:** The page shell in `_layouts/default.html`, `_includes/masthead.html` and `_includes/home-hero.html` gets new, plainly named markup, so that Minimal Mistakes' masthead and page styles no longer apply.
- **Styles:** `_sass/_site.scss` keeps its single-file layout and its token names. The talks map reads `--navy`, `--panel`, `--ink`, `--muted`, `--hairline`, `--rule` and `--panel-border`. Each task replaces the old rules it supersedes.
- **Content:** Page markdown loses its card wrappers. No visible wording changes.

**Tech Stack:** Jekyll (github-pages 232, Ruby 3.3.4 via mise), Sass, Liquid, Google Fonts (Libre Franklin), Python 3 standard library for the check script.

**Spec:** `docs/plans/2026-12-08-site-redesign-design.md` (mockups in `docs/plans/2026-12-08-site-redesign-mockups/`). Where the spec and a mockup differ, the spec wins.

## Global Constraints

- **Copy:** No visible wording changes on any page. The only removals allowed are the two Research headings "Research Interests" and "Research Projects". Keep every "·" and every arrow ("→", "↗"), and keep "Topics:" and "Methods:" with their colons.
- **Bold name:** Keep `<strong>Yunzhou Zhong</strong>` in author lines (7 occurrences in `_pages/research-projects.md`).
- **Typeface:** Libre Franklin 400/500/600/700 from Google Fonts on every page. Fallback stack: `-apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif`.
- **Light tokens:**

  | Token | Value |
  | --- | --- |
  | `--bg` | `#ffffff` |
  | `--panel` | `#ffffff` |
  | `--ink` | `#1f2633` |
  | `--ink-2` | `#3a4252` |
  | `--muted` | `#5f6776` |
  | `--navy` | `#011f5b` |
  | `--band` | `#011f5b` |
  | `--crimson` | `#990000` |
  | `--hairline` | `#eceff3` |
  | `--rule` | `#d8dce2` |
  | `--panel-border` | `#e2e6ec` |
  | `--link-rule` | `rgba(1, 31, 91, 0.4)` |

- **Dark tokens:**

  | Token | Value |
  | --- | --- |
  | `--bg` | `#12161d` |
  | `--panel` | `#1b2029` |
  | `--ink` | `#e6e9ee` |
  | `--ink-2` | `#c3c9d1` |
  | `--muted` | `#9aa3ad` |
  | `--navy` | `#9cb9ea` |
  | `--band` | `#16295a` |
  | `--crimson` | `#e08f8f` |
  | `--hairline` | `#262b34` |
  | `--rule` | `#333944` |
  | `--panel-border` | `#2f353f` |
  | `--link-rule` | `rgba(156, 185, 234, 0.4)` |

- **Layout:**
  - Container `.site-wrap`: max-width 880px, side padding 32px (22px at ≤720px).
  - Reading column: max-width 720px, left-aligned inside the container.
- **Gone everywhere:** cards, box-shadows, decorative borders and rules, the dash before research entries, the avatar frame.
  - Exception: a 1px border around the CV iframe and around the talks map.
- **Links:** Inherit the text colour, with a 1px underline in `--link-rule` at offset 0.22em. On hover the text turns `--navy` and the underline goes solid. Keyboard focus is a 2px `--navy` outline, white on the navy band.
- **Header:** Never sticky.
- **Content breakpoint:** 720px. At or below it, justified text goes back to left alignment and right-hand dates drop below their entry.
- **Keep working:**
  - The production-only visitor counter and GA (`jekyll.environment == "production"`).
  - `#theme-toggle` and `#theme-toggle-icon` (used by `_includes/scripts.html`).
  - The abstract toggles and their no-JS fallback.
  - The talks map.
- **Out of scope:** `notes/**` (note sub-sites), `_data/navigation.yml`, every URL.
- **No commits:** Bobby commits and pushes himself. Leave every change in the working tree of `main`. The four uncommitted edits made earlier on 2026-12-08 (masthead name, research title weight, teaching wrapper, phone card padding) are absorbed or replaced by this plan.
- **Build:** `LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 mise exec -- bundle exec jekyll build -d "$BUILD_DIR"`. Without the UTF-8 locale, Sass fails on US-ASCII.

## Review Focus

1. **Header at middle widths (721–880px), and with the web font missing.** The name, links and toggle must all stay visible, with no horizontal scrolling of the page or the link row. Owner: Task 1, step "width sweep".
2. **Switching theme on every page.** In dark mode the band and PhD block use `--band` with white text (contrast ≥ 4.5:1). Map tiles switch to Dark Matter. No element keeps a light background. Owner: Task 6, step "dark sweep".
3. **Settled copy changing during markup edits.** Every page's visible words must match the baseline except the allowed removals. Owner: `check_text_preserved` (Task 1), run at the end of every task.
4. **The talks map once its card chrome is gone.** Tiles load, pins and cluster counts render, popups and zoom controls are styled, and the console shows no errors. Owner: Task 5.
5. **Visitors without JavaScript.** Abstracts show expanded and the Abstract toggles are hidden. Owner: `check_no_js_fallback` (Task 3), which reads the compiled `assets/css/main.css`.

---

### Task 1: Check script, baseline, and the shared shell (fonts, tokens, header, page wrapper, footer)

**Files:**
- Create: `scripts/check_site_layout.py`
- Modify: `_includes/head.html` (font link), `_includes/head/custom.html` (theme-color to `#ffffff` / `#12161d`), `_includes/masthead.html` (rewrite), `_layouts/default.html` (shell), `_sass/_site.scss` (Tokens, Base, Masthead, Footer and Responsive sections)

**Interfaces:**
- Produces, script:
  - `scripts/check_site_layout.py --site DIR --baseline DIR`. It prints `OK (<n> checks)` and exits 0, or prints one line per failure and exits 1.
  - Helpers that later tasks use when adding checks:
    - `ROUTES: dict[str, str]`: `home`→`index.html`, `research`→`research-projects/index.html`, `education`→`education/index.html`, `awards`→`awards-services/index.html`, `teaching`→`teaching/index.html`, `cv`→`cv/index.html`, `notes`→`notes/index.html`, `404`→`404.html`.
    - `page(site: Path, key: str) -> str`
    - `main_words(html: str) -> collections.Counter[str]`: the words inside `<div id="main"` up to its closing tag, with tags, `<script>` and `<!-- -->` removed and whitespace split.
    - Decorator `@check(name)`, which registers `fn(site: Path, baseline: Path) -> list[str]`.
- Produces, markup that later tasks rely on:
  - `<header class="site-header">`, with the extra class `site-header--band` on the home page.
  - Inside it: `<div class="site-wrap site-header__inner">`, containing `<a class="site-header__name" href="/">Yunzhou (Bobby) Zhong</a>`, `<nav class="site-header__nav" aria-label="Primary navigation"><ul class="site-header__links">…</ul></nav>`, and the existing `<button id="theme-toggle" class="theme-toggle" …><span id="theme-toggle-icon"></span></button>`.
  - `<div id="main" role="main" class="site-main">`, containing the home hero (home only), then `<div class="site-wrap"><article class="page-body" itemscope itemtype="http://schema.org/CreativeWork">{{ content }}</article></div>`.
  - The visitor counter stays between `#main` and `<footer class="site-footer">`.
- Produces, styles:
  - SCSS variable `$nav-stack-max`: the width at or below which the header stacks.
  - Tokens exactly as listed in Global Constraints.

- [ ] **Step 1: Build the baseline from the current working tree before changing any site file.**

  Run: `BASELINE_DIR=$(mktemp -d)/baseline && LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 mise exec -- bundle exec jekyll build -d "$BASELINE_DIR"`

  Expected: `done in … seconds`.

- [ ] **Step 2: Write `scripts/check_site_layout.py` with these checks.**

  - `check_text_preserved`: for each route, `main_words(new) == main_words(baseline)`, except that on `research` the words of "Research Interests" and "Research Projects" may be missing once each. Report the per-route Counter difference.
  - `check_shell`, on every route:
    - exactly one `class="site-header` that contains `<a class="site-header__name" href="/">Yunzhou (Bobby) Zhong</a>`;
    - the seven nav labels in the `_data/navigation.yml` order;
    - `id="theme-toggle"` and `id="main"`;
    - no `class="masthead` and no `greedy-nav`;
    - the `<head>` contains `family=Libre+Franklin`.
  - `check_band_only_home`: `site-header--band` appears on `home` and on no other route.

- [ ] **Step 3: Run the checks to confirm they fail.**

  Run: `BUILD_DIR=$(mktemp -d)/site && LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 mise exec -- bundle exec jekyll build -d "$BUILD_DIR" && python3 scripts/check_site_layout.py --site "$BUILD_DIR" --baseline "$BASELINE_DIR"`

  Expected: `check_text_preserved` passes. `check_shell` and `check_band_only_home` fail.

- [ ] **Step 4: Implement the shell.**

  - **Font:** a preconnect to `fonts.googleapis.com` / `fonts.gstatic.com` and `https://fonts.googleapis.com/css2?family=Libre+Franklin:wght@400;500;600;700&display=swap` on every page. Keep the commented-out Newsreader block for the hidden quote card.
  - **Masthead and layout:** rewrite `masthead.html` and `default.html` to the Interfaces markup. The skip link stays and targets `#main`.
  - **Tokens:** rewrite the Tokens section to the Global Constraints values.
  - **Base styles:**
    - body is Libre Franklin 16.5px / 1.66 on `--bg`;
    - the link style from Global Constraints applies to `.page-body a` (not to `.research-entry__button`, `.cv-button` or `.notes-link`);
    - focus outlines.
  - **Header:**
    - one row: name at weight 600, 16px; links at 14.5px in `--muted`; the current page in `--ink` with an underline;
    - the toggle has no box;
    - on `.site-header--band` the background is `--band`, the name and current link are white, and the other links are `rgba(255,255,255,.74)`;
    - at ≤ `$nav-stack-max` it becomes a grid: name and toggle on row 1, links wrapping on row 2.
  - **Footer:** small type in `--muted`.
  - **Clean-up:** delete the old Masthead rules, the old masthead parts of the Responsive section, and the nav-name rules added earlier on 2026-12-08.

- [ ] **Step 5: Run the checks to confirm they pass.**

  Run: the Step 3 command.

  Expected: `OK (3 checks)`.

- [ ] **Step 6: Width sweep in the browser (preview `jekyll-preview`, port 4001).**

  - On `/research-projects/` and `/`, at widths 320, 375, 414, 700, 721, 768, 800, 860, 881, 1024, 1280 and 1440, assert:
    - `ul.site-header__links` has `scrollWidth <= clientWidth`;
    - `document.documentElement.scrollWidth <= innerWidth`;
    - every link is inside the viewport.
  - Set `$nav-stack-max` to the smallest value that passes at 1px past the breakpoint.
  - Repeat with the font link removed from the DOM, so the fallback fonts apply.
  - Check that the header's computed `position` is `static`.

- [ ] **Step 7: Leave uncommitted.**

  Run `git status --short`. Expected: only this task's files changed, plus the earlier uncommitted files.

### Task 2: Home page (band hero, about, PhD block)

**Files:**
- Modify: `_includes/home-hero.html` (rewrite), `_pages/about.md` (wrappers only), `_sass/_site.scss` (Home hero and Panels sections → Home section)

**Interfaces:**
- Consumes: `.site-wrap`, `.site-header--band`, `--band`, and `@check` / `page()` from Task 1.
- Produces:
  - `<section class="home-hero" aria-label="About">`: full-width, background `--band`. Inside it, `<div class="site-wrap home-hero__inner">` holds:
    - `<img class="home-hero__photo" src="{{ site.author.avatar }}" width="240" height="240" fetchpriority="high">`;
    - `<div class="home-hero__text">`, which contains `h1.home-hero__name`, `p.home-hero__affiliation` ("University of Pennsylvania", after the name) and the existing `ul.home-hero__links` with its six icon links and `data-tooltip` labels.
  - In `about.md`: `<section class="home-about" markdown="1">` (the two paragraphs, unchanged), then `<section class="home-apply" aria-labelledby="home-apply-heading"><h2 id="home-apply-heading">PhD Applicant for Fall 2027 Entry · U.S. Business Schools</h2><p>…unchanged paragraph…</p></section>`.

- [ ] **Step 1: Add `check_home` to the script.**

  Assert on `home`:
  - `home-hero` appears once and contains `home-hero__photo`, with `width="240"` and `height="240"`.
  - The six `aria-label`s are in this order: Email, LinkedIn, Google Scholar, ORCID, GitHub, Curriculum Vitae.
  - `class="home-about"` comes before `class="home-apply"`.
  - The `home-apply` h2 text is exactly `PhD Applicant for Fall 2027 Entry · U.S. Business Schools`.
  - Neither `home-intro-card` nor `phd-callout` appears.

- [ ] **Step 2: Run the checks to confirm they fail.**

  Run: the Task 1 build and check command. Expected: `check_home` fails. All other checks pass.

- [ ] **Step 3: Implement the home page.**

  - **Hero:**
    - Padding of roughly 60px top and 68px bottom; flex, align-items center, gap 48px.
    - Photo: 240px square, `border-radius: 12px`, no border, `object-fit: cover`.
    - Name: 50px, weight 600, letter-spacing −0.03em, white.
    - Affiliation: 18px, `rgba(255,255,255,.84)`.
    - Icons: 40px circles with a 1.5px `rgba(255,255,255,.55)` border and a white 17px glyph. On hover or focus the circle fills white and the glyph turns `--band`. The tooltip shows below.
  - **About:** `.home-about` at 17px / 1.7 with 56px top padding.
    - Its paragraphs use `text-align: justify; hyphens: auto; hyphenate-limit-chars: 7 3 3`.
    - At ≤720px they go back to left alignment.
  - **PhD block:** `.home-apply` starts 44px below.
    - Background `--band`, white text, radius 12px, padding 28px 32px 14px, max-width 720px.
    - The h2 is 19px, weight 600, white.
    - The paragraph is 16px, justified, and left-aligned at ≤720px.
    - Links inside it are white, with a `rgba(255,255,255,.5)` underline.
  - **Phones (≤720px):** the hero stacks with the photo on top, left-aligned, at 148px; the name drops to 38px.
  - **Clean-up:** delete the old `.home-hero__*` and avatar-frame rules, and the `.home-intro-card` and `.phd-callout` rules.

- [ ] **Step 4: Run the checks to confirm they pass.**

  Run: the build and check command. Expected: `OK (4 checks)`.

- [ ] **Step 5: Check the home page in the browser.**

  - At 1280px:
    - The band background (header plus hero) is `rgb(1, 31, 91)`, with no visible seam between header and hero.
    - The photo is 240×240, `border-radius` 12px, border width 0.
    - `.home-about p` has `text-align: justify`.
    - The `.home-apply` background is `rgb(1, 31, 91)` and its h2 colour is `rgb(255, 255, 255)`.
  - At 375px: `.home-about p` has `text-align: left`.
  - Tabbing to an icon shows a white focus outline.
  - Take a screenshot.

### Task 3: Inner-page typography and the Research page

**Files:**
- Modify: `_pages/research-projects.md`, `_sass/_site.scss` (Panels, Headings and Research sections)

**Interfaces:**
- Consumes: the Task 1 shell and `@check`.
- Produces the classes Task 4 reuses:
  - `.page-body h1`: 38px, weight 600, letter-spacing −0.025em, no border.
  - `.page-body h2`: 20px, weight 600, top margin 60px, no `::after` rule.
  - `.page-section`: plain wrapper, no chrome.
  - In `research-projects.md`:
    - `# Research`;
    - `<dl class="research-interests"><dt>Topics:</dt><dd>…</dd><dt>Methods:</dt><dd>…</dd></dl>`;
    - then `## Working Papers`, `## Work in Progress`, `## Peer-Reviewed Conference Proceedings`, `## Presentations`, `## Thesis`, each in a `<section class="research-section" markdown="1">`;
    - the `<p class="publication-note-legend">…</p>` sits directly after the Working Papers `</ul>`;
    - the commented-out quote card stays as it is.

- [ ] **Step 1: Add `check_research` and `check_no_js_fallback` to the script.**

  `check_research`:
  - The h2 texts in order are exactly the five above.
  - `research-interests` contains `Topics:` and `Methods:`.
  - `publication-note-legend` appears after the Working Papers list and before the "Work in Progress" h2.
  - `<strong>Yunzhou Zhong</strong>` appears 7 times.
  - Every `HTML` link is followed by `↗`.
  - `content-card` does not appear.

  `check_no_js_fallback`: the compiled `assets/css/main.css` contains:
  - a rule for `.no-js .research-entry__button[data-abstract-toggle]` with `display:none` (whitespace-insensitive);
  - a rule for `.js .research-entry__abstract:not(.is-open)`.

- [ ] **Step 2: Run the checks to confirm they fail.**

  Expected: `check_research` fails. `check_no_js_fallback` passes; it guards against later deletions.

- [ ] **Step 3: Implement.**

  - **Markdown:** restructure `research-projects.md` to the Interfaces layout.
  - **Card chrome:** strip it everywhere; `.content-card` and its variants get no border, background, shadow or padding, until Task 4 removes the remaining wrappers.
  - **Interests list:** `.research-interests` is a two-column grid of 88px and 1fr; the dt is `--muted` at 14.5px.
  - **Entries:**
    - Spacing only, with no top border and no `::before` dash.
    - Title 16.5px at weight 600; authors 15px; meta 14px in `--muted`.
  - **Entry buttons:** `.research-entry__button` (Abstract button and HTML link) becomes a text link: no box, `--navy`, 14px, weight 500, underlined in `--link-rule`. The Abstract chevron stays.
  - **Abstract:** no left border or padding. Keep the justify and hyphenation rules, and keep left alignment at ≤720px.
  - **Legend:** `.publication-note-legend` is 13.5px in `--muted`.

- [ ] **Step 4: Run the checks to confirm they pass.**

  Expected: `OK (6 checks)`.

- [ ] **Step 5: Check the Research page in the browser.**

  - Open an abstract and close it again.
  - Check that no element inside `#main` has a computed `box-shadow` other than `none`.
  - Check that the `::before` content of `.research-entry` is `none`.
  - Take a screenshot at 1280px and at 375px.

### Task 4: Education, Awards and Service, Teaching, CV, 404

**Files:**
- Modify: `_pages/education.md`, `_pages/awards-services.md`, `_pages/teaching.md`, `_pages/cv.md`, `404.md`, `_sass/_site.scss` (Education/awards/teaching and CV sections)

**Interfaces:**
- Consumes: `.page-section` and the heading styles from Task 3.
- Produces:
  - Every `<section class="content-card" markdown="1">` becomes `<section class="page-section" markdown="1">`.
  - `cv.md`'s wrapper becomes `<div class="cv">`.
  - The `.content-card*` rules are deleted.

- [ ] **Step 1: Add `check_inner_wrappers` to the script.**

  - No route contains `content-card`.
  - `education`, `awards` and `teaching` each contain ≥1 `page-section`.
  - `cv` contains `Open CV (PDF)` followed by `↗`, and an `<iframe` inside `class="cv-preview"`.

- [ ] **Step 2: Run the checks to confirm they fail.**

  Expected: `check_inner_wrappers` fails.

- [ ] **Step 3: Implement.**

  - **Markdown:** swap the wrappers in all five files.
  - **Entries with dates** (`.academic-entry`, `.award-entry`, `.teaching-entry`):
    - A grid of `minmax(0,1fr) auto` with a 32px column gap.
    - `__meta` goes to column 2, rows 1–2: 14px, `--muted`, weight 400, tabular numbers, `white-space: nowrap`.
    - Spacing only, with no top borders.
    - At ≤720px they become one column with the meta last.
    - The reviewer rows on Awards have no meta, so they stay a single column.
  - **Awards subheadings:** `.service-review-list__heading` is 15px at weight 600.
  - **Awards lists:** rows have no borders.
  - **CV:**
    - `.cv-actions` keeps the link on the left and "Last updated" on the right.
    - `.cv-button` becomes a text link at 15px, weight 500, `--navy`, underlined.
    - `.cv-preview` keeps a 1px `--panel-border` border with radius 8px and no shadow.

- [ ] **Step 4: Run the checks to confirm they pass.**

  Expected: `OK (7 checks)`.

- [ ] **Step 5: Check these pages in the browser.**

  - On `/education/` at 1280px, every `.academic-entry__meta` has `getBoundingClientRect().left` greater than that of its title's right edge.
  - At 375px the meta sits below the context line.
  - Teaching's first entry has no top border.
  - Take screenshots.

### Task 5: Notes page and the talks map

**Files:**
- Modify: `_includes/talks-map.html` (class names only), `_pages/notes.md` (class names only), `_sass/_site.scss` (Notes and Talks map sections)

**Interfaces:**
- Consumes: the heading styles (Task 3) and the tokens (Task 1).
- Produces:
  - `notes-collection` → `notes-section`, `notes-collection__header` → `notes-section__header`, `notes-collection__body` → `notes-section__body`, in both files.
  - `.notes-link` stays an `<a>` with `__title`, `__subtitle` and `__action` ("Open the notes →", unchanged).
  - The map element `#talks-map.talks-map` and everything `assets/js/talks-map.js` uses stay unchanged.

- [ ] **Step 1: Add `check_notes` to the script.**

  - `notes` contains no `notes-collection`.
  - It contains two `class="notes-link"` anchors, each with `Open the notes`.
  - It contains `id="talks-map"` and `id="talks-map-data"`.

- [ ] **Step 2: Run the checks to confirm they fail.**

  Expected: `check_notes` fails.

- [ ] **Step 3: Implement.**

  - **Class names:** rename in both files.
  - **Sections:** `.notes-section` has no border, top rule, background or shadow, and its h2 uses the page h2 style.
  - **Map:** `.talks-map` keeps a 1px `--panel-border` border and radius 8px, and drops the card's top border.
  - **Note entries:** `.notes-grid` keeps two columns (one at ≤600px). `.notes-link` has no border or background:
    - title 18px, weight 600;
    - subtitle 14.5px, `--muted`;
    - action 14px, `--navy`;
    - on hover the title turns `--navy`.
  - **Leave alone:** every pin, popup, tooltip and control rule, apart from colours that already come from tokens.

- [ ] **Step 4: Run the checks to confirm they pass.**

  Expected: `OK (8 checks)`.

- [ ] **Step 5: Check the map in the browser** (Review Focus 4).

  On `/notes/` in light mode and then in dark mode:
  - `.leaflet-tile-loaded` count > 0;
  - `.talks-map-marker` count > 0;
  - click a pin; the popup opens with its venue text and the pager works;
  - `read_console_messages` with `onlyErrors` shows nothing new;
  - the tile URL contains `light_all`, then `dark_all` after the toggle.

### Task 6: Dark mode, whole-site sweep, dead CSS, docs

**Files:**
- Modify: `_sass/_site.scss` (dark tuning, Reduced-motion list, removal of rules no page uses), `docs/SITE_ARCHITECTURE.md` (its "cards" wording, and the masthead and home-hero descriptions)

**Interfaces:**
- Consumes: everything from Tasks 1–5.

- [ ] **Step 1: Delete unused rules.**

  For each class selector in `_site.scss`, `grep -r` `_layouts _includes _pages 404.md assets/js` for the class name. Delete rule blocks whose classes appear nowhere. The `research-quote-card` rules stay, because Bobby may restore the hidden quote card.

- [ ] **Step 2: Run the build and checks.**

  Expected: `OK (8 checks)`.

- [ ] **Step 3: Dark sweep** (Review Focus 2).

  - On every route, toggle to dark.
  - Body background is `rgb(18, 22, 29)`.
  - The home band and `.home-apply` are `rgb(22, 41, 90)`, with white text.
  - No element inside `#main` has a computed background of `rgb(255, 255, 255)`.
  - Body text against `--bg` has a contrast ratio ≥ 4.5; compute it in the page from the computed colours.
  - Reload; the chosen theme persists.

- [ ] **Step 4: Repeat the Task 1 width sweep on all eight routes.**

  Expected: no horizontal overflow at any listed width.

- [ ] **Step 5: Update the docs.**

  In `docs/SITE_ARCHITECTURE.md`:
  - "Edit page text and cards" becomes "Edit page text";
  - mention `scripts/check_site_layout.py` under "Local Build and Preview".

- [ ] **Step 6: Report to Bobby.**

  - Before and after screenshots of home, Research and Education, in light and dark.
  - The `git status --short` list.
  - A note that nothing was committed.
