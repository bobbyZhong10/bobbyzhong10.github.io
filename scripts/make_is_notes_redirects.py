#!/usr/bin/env python3
"""Write the redirect table of the IS-economics notes for a renumbered edition.

The table scripts/is_notes_redirects.tsv lists every file name of an earlier edition that is no longer
a page: old_file, kind (one | split), targets (comma-separated, the first is canonical), edition (the
edition the old name belonged to) and note. When chapters are renumbered, this script reads the
migration table of the renumbering (old_number, old_slug, new_number, new_slug, ...) and the current
redirect table, and writes the new table:

  * every row of an older edition is retargeted straight to the new file names, so no redirect hops
    through another redirect, and each "Chapter N" in its note is renumbered;
  * every page of the edition being replaced whose name changes gets a one-to-one row.

The script refuses collisions: the new page names, the replaced edition's old names and the older
editions' names must be pairwise distinct, no redirect may be named like a page, and every target
must be a page of the new edition. Run it again on its own output and it writes the same table.

Run from the repository root, for example:
  python3 scripts/make_is_notes_redirects.py --migration "$MIG" --table scripts/is_notes_redirects.tsv \\
      --replaced-edition 35 --out scripts/is_notes_redirects.tsv
  python3 scripts/make_is_notes_redirects.py ... --yaml   # print the _config.yml sitemap defaults
"""

from __future__ import annotations

import argparse
import csv
import io
import re
import sys
from pathlib import Path

COLUMNS = ["old_file", "kind", "targets", "edition", "note"]
LEGACY_COLUMNS = ["old_file", "kind", "targets", "note"]  # the table before the edition column
MIGRATION_COLUMNS = ["old_number", "old_slug", "new_number", "new_slug"]
COLLECTION = "notes/is-economics-methods"
FRONT_PAGES = {"index.html", "introduction.html"}
NUMBER = re.compile(r"\d\d")
CHAPTER = re.compile(r"Chapter (\d+)")


class TableError(Exception):
    """A problem with the inputs; reported without a traceback."""


def _name(number: str, slug: str) -> str:
    return f"{number}_{slug}.html"


def load_migration(path: Path) -> tuple:
    """(names, numbers, new_pages): old page -> new page and old number -> new number for every chapter
    that was a page of the replaced edition, plus the set of every new chapter page."""
    with open(path, encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    if not rows or any(column not in rows[0] for column in MIGRATION_COLUMNS):
        raise TableError(f"{path}: needs the columns {', '.join(MIGRATION_COLUMNS)}")
    names, numbers, new_pages = {}, {}, set()
    for row in rows:
        if not NUMBER.fullmatch(row["new_number"]):
            continue  # the unnumbered introduction keeps its name
        new = _name(row["new_number"], row["new_slug"])
        if new in new_pages:
            raise TableError(f"{path}: {new} appears twice as a new page")
        new_pages.add(new)
        if NUMBER.fullmatch(row["old_number"]):
            old = _name(row["old_number"], row["old_slug"])
            if old in names:
                raise TableError(f"{path}: {old} appears twice as an old page")
            names[old] = new
            numbers[int(row["old_number"])] = int(row["new_number"])
    return names, numbers, new_pages


def load_table(path: Path, legacy_edition: int) -> list:
    """Rows of the current redirect table; a table without the edition column belongs to legacy_edition."""
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader, None)
        if header not in (COLUMNS, LEGACY_COLUMNS):
            raise TableError(f"{path}: the header must be {' / '.join(COLUMNS)}, tab-separated")
        rows = []
        for line, fields in enumerate(reader, start=2):
            if not any(field.strip() for field in fields):
                continue
            fields = [field.strip() for field in fields] + [""] * (len(header) - len(fields))
            if len(fields) != len(header):
                raise TableError(f"{path}:{line}: expected at most {len(header)} fields, found {len(fields)}")
            row = dict(zip(header, fields))
            row.setdefault("edition", str(legacy_edition))
            row["targets"] = [name.strip() for name in row["targets"].split(",") if name.strip()]
            rows.append(row)
    return rows


def renumber(rows: list, names: dict, numbers: dict, new_pages: set, replaced_edition: int) -> list:
    """The redirect table of the new edition (see the module docstring)."""
    # Pages of the replaced edition whose name changes. Old numbers above its chapter count belong to
    # chapters that were staged under a temporary number and never published, so they get no redirect.
    replaced = {old: new for old, new in names.items() if old != new and int(old[:2]) <= replaced_edition}
    out = []
    for row in rows:
        if int(row["edition"]) == replaced_edition:
            continue  # regenerated below from the migration table
        moved = [name for name in row["targets"] if name in replaced]
        done = [name for name in row["targets"] if name in new_pages and name not in names]
        if moved and done:
            raise TableError(f"{row['old_file']}: targets mix old and new names: {', '.join(row['targets'])}")
        if not moved and not done:
            raise TableError(f"{row['old_file']}: cannot tell whether its targets "
                             f"({', '.join(row['targets'])}) are already renumbered")
        if moved:  # a row written for the replaced edition: retarget it and renumber its note
            row = {**row, "targets": [replaced.get(name, name) for name in row["targets"]],
                   "note": CHAPTER.sub(lambda m: f"Chapter {numbers.get(int(m.group(1)), int(m.group(1)))}",
                                       row["note"])}
        out.append(row)
    out += [{"old_file": old, "kind": "one", "targets": [new], "edition": str(replaced_edition), "note": ""}
            for old, new in sorted(replaced.items())]
    check(out, set(replaced), new_pages, replaced_edition)
    return out


def check(rows: list, old_replaced: set, new_pages: set, replaced_edition: int) -> None:
    """Refuse collisions, double hops and targets that are not pages of the new edition."""
    pages = new_pages | FRONT_PAGES
    older = [row["old_file"] for row in rows if int(row["edition"]) != replaced_edition]
    problems = []
    seen = set()
    for row in rows:
        if row["old_file"] in seen:
            problems.append(f"{row['old_file']} appears twice")
        seen.add(row["old_file"])
    for label, left, right in (("a new page name", pages, old_replaced),
                               ("a new page name", pages, set(older)),
                               (f"a name of the {replaced_edition}-chapter edition", old_replaced, set(older))):
        for name in sorted(left & right):
            problems.append(f"{name} is both {label} and an older edition's name")
    for row in rows:
        if row["old_file"] in pages:
            problems.append(f"redirect {row['old_file']} is named like a page of the new edition")
        for name in row["targets"]:
            if name in seen:
                problems.append(f"redirect {row['old_file']} hops through the redirect {name}")
            elif name not in new_pages:
                problems.append(f"redirect {row['old_file']}: {name} is not a page of the new edition")
        if row["kind"] not in ("one", "split") or (row["kind"] == "one") != (len(row["targets"]) == 1):
            problems.append(f"redirect {row['old_file']}: kind {row['kind']} with {len(row['targets'])} targets")
    if problems:
        raise TableError("refusing to write the table:\n  " + "\n  ".join(problems))


def table_text(rows: list) -> str:
    buffer = io.StringIO()
    writer = csv.writer(buffer, delimiter="\t", quoting=csv.QUOTE_NONE, lineterminator="\n", escapechar=None)
    writer.writerow(COLUMNS)
    for row in rows:
        fields = [row["old_file"], row["kind"], ",".join(row["targets"]), row["edition"]]
        writer.writerow(fields + [row["note"]] if row["note"] else fields)  # no trailing tab for an empty note
    return buffer.getvalue()


def yaml_defaults(rows: list, collection: str = COLLECTION) -> str:
    """The _config.yml defaults that keep every redirect page out of sitemap.xml, grouped by edition."""
    lines = []
    for edition in sorted({row["edition"] for row in rows}, key=int):
        lines.append(f"  # Redirect stubs for the {edition}-chapter file names of the IS economics notes: "
                     "keep them out of the sitemap")
        for row in rows:
            if row["edition"] == edition:
                lines += ["  - scope:", f'      path: "{collection}/{row["old_file"]}"', "    values:",
                          "      sitemap: false"]
    return "\n".join(lines) + "\n"


def main(argv: list | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--migration", type=Path, required=True, help="migration table of the renumbering (TSV)")
    parser.add_argument("--table", type=Path, required=True, help="the current redirect table (TSV)")
    parser.add_argument("--replaced-edition", type=int, required=True,
                        help="chapter count of the edition being replaced, e.g. 35")
    parser.add_argument("--legacy-edition", type=int, default=27,
                        help="edition of the rows of a table without the edition column (default 27)")
    parser.add_argument("--out", type=Path, help="write the new table here (it may be --table)")
    parser.add_argument("--yaml", action="store_true", help="print the _config.yml sitemap defaults")
    args = parser.parse_args(argv)
    try:
        names, numbers, new_pages = load_migration(args.migration)
        rows = renumber(load_table(args.table, args.legacy_edition), names, numbers, new_pages,
                        args.replaced_edition)
    except (TableError, OSError, ValueError) as error:
        print(f"make_is_notes_redirects.py: {error}", file=sys.stderr)
        return 2
    text = table_text(rows)
    if args.out:
        with open(args.out, "w", encoding="utf-8", newline="") as handle:
            handle.write(text)
        counts = {edition: sum(row["edition"] == edition for row in rows) for edition in {r["edition"] for r in rows}}
        print(f"wrote {args.out}: {len(rows)} redirects ("
              + ", ".join(f"{counts[e]} of the {e}-chapter edition" for e in sorted(counts, key=int)) + ")")
    if args.yaml:
        sys.stdout.write(yaml_defaults(rows))
    elif not args.out:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
