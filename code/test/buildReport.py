"""Build the model-quality report: a full detail file and a condensed pull-request comment.

data/testResults/model_qc_summary.md is the full, per-check breakdown (every row,
MEMOTE's per-section and per-test scores, everything) -- committed, so it is always
browsable on GitHub regardless of size. data/testResults/model_qc_comment.md is what
actually gets posted as the pull-request comment: one row per section (not per check),
naming only the checks that need attention (a new regression, or a pre-existing,
non-blocking finding) and linking to the full file for everything else. A check that is
clean contributes only to its section's count, never its own line in the comment.

Groups still being computed on this run are passed in the RUNNING_GROUPS environment
variable and show as *running*; the workflow calls this once with "all" before anything
has run, once with "memote" while the slow MEMOTE snapshot is still going, and once with
nothing when everything is in. No stamp files are involved.

Icon rule (per check, both files):
  * growth: white_check_mark if the model grows, x if it cannot (blocks the merge).
  * MEMOTE score: warning if the score dropped versus the target branch, else
    white_check_mark (a non-zero score is good).
  * every other (count) metric: x if the count rose versus the target branch (a
    regression this pull request introduced), warning if the count is non-zero
    (a pre-existing finding, non-blocking), white_check_mark if it is zero.
  * hourglass: the group is still running on this pull request.

Gates fail the build: the model cannot load (duplicate `!!omap` keys) or cannot grow, a
reaction direction is thermodynamically impossible, or an identifier is in the block
reserved for the animal GEMs. That last gate is silent while clean: its row appears only
when it finds something. Everything else is reported but does not block; a red x just
flags a regression for review.

Both files link to the CSVs and to each other relative to data/testResults, so the links
do not depend on the branch and keep working after the pull request is merged. The
post-qc-comment action prefixes these relative links with the branch URL when it posts
the comment, where a relative link would resolve against the pull-request page.

Usage:
    RUNNING_GROUPS=<all|memote|...> BASE_RESULTS_DIR=<dir> BASE_REF=<branch> \
        python code/test/buildReport.py
"""

import csv
import os
import re
import sys
from pathlib import Path

import qcStatus

RESULTS = Path("data/testResults")
FULL_MD = RESULTS / "model_qc_summary.md"
COMMENT_MD = RESULTS / "model_qc_comment.md"
BASE_DIR = os.environ.get("BASE_RESULTS_DIR", "")
BASE_REF = os.environ.get("BASE_REF", "the target branch")
COMMIT_SHA = os.environ.get("COMMIT_SHA", "")

# Groups whose results are still being computed on this run; their rows show as
# "running". The workflow passes this on each call - "all" before anything has run,
# "memote" while the (slow) MEMOTE snapshot is still going, empty once everything is
# in - so no commit or stamp file is needed to track freshness.
ALL_GROUPS = {"checks", "memote", "macaw"}
_running = os.environ.get("RUNNING_GROUPS", "")
RUNNING = set(ALL_GROUPS) if _running.strip() == "all" else {g.strip() for g in _running.split(",") if g.strip()}


def _slug(label: str) -> str:
    """GitHub heading-anchor slug for a table label. Mirrors GitHub's algorithm
    (lowercase, drop punctuation, spaces to hyphens) so a label links to the
    same-named section in this folder's README."""
    s = label.lower().replace("`", "")
    s = re.sub(r"[^\w\s-]", "", s)
    return s.strip().replace(" ", "-")


# The reaction-direction rows only catch the worst cases; the full summary says so above them.
REVERSIBILITY_NOTE = (
    "_The alarm and the warning flag only directions that the estimated \u0394G'm makes very unlikely; "
    "the alarm also flags a reaction that can release O2. Most reactions have no \u0394G estimate, so a "
    "reaction without an alarm or warning is not shown to have the right direction._"
)


MAX_LISTED = 10


def _reversibility_rows(directory: Path | None) -> list[dict]:
    path = (directory or Path("")) / "qc_reversibility.csv"
    if directory is None or not path.exists():
        return []
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def _reversibility_callouts(current: Path, base: Path | None) -> tuple[list[list[str]], bool]:
    """Name the reactions behind the alarm, and the warnings that are new vs base.
    Returns the callout blocks and whether there are new warnings."""
    rows = _reversibility_rows(current)
    base_warned = {r["reaction"] for r in _reversibility_rows(base) if r["verdict"] == "questionable"}
    alarms = [r for r in rows if r["verdict"] == "impossible"]
    new_warnings = [r for r in rows if r["verdict"] == "questionable" and r["reaction"] not in base_warned]
    if base is None or not (base / "qc_reversibility.csv").exists():
        new_warnings = []  # no baseline: every warning would look new

    def listed(found: list[dict]) -> list[str]:
        lines = [f"- `{r['reaction']}` {r['name']}: {r['note']}" for r in found[:MAX_LISTED]]
        if len(found) > MAX_LISTED:
            lines.append(f"- and {len(found) - MAX_LISTED} more")
        return lines

    blocks = []
    if alarms:
        blocks.append(["**Reaction-direction alarm(s), blocking:** make the reaction irreversible in "
                       "the other direction, or list it with the evidence in "
                       "`data/thermodynamics/reversibilityExceptions.tsv`."] + listed(alarms))
    if new_warnings:
        blocks.append(["**New reaction-direction warning(s), non-blocking:** worth a look."]
                      + listed(new_warnings))
    return blocks, bool(new_warnings)


def _labelled(label: str) -> str:
    """The test name, linked to its explanation in the testResults README. Full-detail
    file only, which sits next to the README, so the link is relative and does not
    depend on the branch; the condensed comment links whole sections to the full file
    instead (see module docstring)."""
    return f"[{label}](README.md#{_slug(label)})"


# (label, key, kind, group, detail_file)
# Structural gates and the model-QC reports share one section: the split between them
# was arbitrary (growth next to unused genes). The two gates (duplicate keys, growth)
# lead the table; every other row is a non-blocking report. Each label links to the
# matching section in this folder's README (see _labelled).
MODEL_ROWS = [
    ("Duplicate `!!omap` keys", "dup_keys", "count", "checks", "qc_duplicate_keys.csv"),
    ("Growth (biomass producible)", "growth", "growth", "checks", "qc_growth_blockers.csv"),
    ("Reaction directions: alarm", "rev_impossible", "count", "checks", "qc_reversibility.csv"),
    ("Reactions with no metabolites", "empty_rxn", "count", "checks", "qc_empty_reactions.csv"),
    ("Model / annotation-table inconsistencies", "annot_consistency", "count", "checks",
     "qc_annotation_consistency.csv"),
    ("Removed reactions or metabolites not deprecated", "removed_not_deprecated", "count", "checks",
     "qc_deprecation_completeness.csv"),
    ("Identifiers reserved for the animal GEMs", "reserved_ids", "count", "checks",
     "qc_reserved_identifiers.csv"),
    ("Metabolites missing formula", "missing_formula", "count", "checks", "qc_metabolite_completeness.csv"),
    ("Metabolites missing charge", "missing_charge", "count", "checks", "qc_metabolite_completeness.csv"),
    ("Formula or charge differs across compartments", "cross_compartment", "count", "checks",
     "qc_cross_compartment_formulas.csv"),
    ("Reaction bound / GPR issues", "reaction_issues", "count", "checks", "qc_reaction_sanity.csv"),
    ("Naming issues (missing or inconsistent)", "name_issues", "count", "checks",
     "qc_name_consistency.csv"),
    ("Reaction directions: warning", "rev_questionable", "count", "checks", "qc_reversibility.csv"),
    ("Outdated ΔG estimates", "rev_outdated", "count", "checks", "qc_reversibility.csv"),
    ("Exact-duplicate reaction groups", "dup_reactions", "count", "checks", "qc_duplicate_reactions.csv"),
    ("Reactions split across compartments", "split_compartments", "count", "checks", "qc_split_compartments.csv"),
    ("Twin reactions with a missing or conflicting EC number", "twin_reactions", "count", "checks",
     "qc_twin_reactions.csv"),
    ("Unused metabolites", "unused_met", "count", "checks", "qc_unused_entities.csv"),
    ("Unused genes", "unused_gene", "count", "checks", "qc_unused_entities.csv"),
    ("Malformed cross-references", "malformed", "count", "checks", "qc_annotation_issues.csv"),
    ("Cross-refs inconsistent across compartments", "inconsistent", "count", "checks", "qc_annotation_issues.csv"),
]
# The full report groups the model and network rows by topic, in this order; the
# testResults README explains them under the same headings. Gate rows block the merge.
NETWORK_SECTIONS = [
    ("Loading and growth", ["dup_keys", "growth"]),
    ("Reaction directions", ["rev_impossible", "rev_questionable", "rev_outdated"]),
    ("Mass and charge", ["missing_formula", "missing_charge", "cross_compartment", "mass_imbalance", "charge_imbalance",
                         "structure_inconsistent"]),
    ("Network structure", ["empty_rxn", "dup_reactions", "duplicates", "twin_reactions", "dead_end",
                           "split_compartments", "reaction_issues", "unused_met", "unused_gene"]),
    ("Identifiers and annotation", ["reserved_ids", "annot_consistency", "removed_not_deprecated", "name_issues",
                                    "malformed", "inconsistent"]),
]
GATE_KEYS = {"dup_keys", "growth", "rev_impossible", "reserved_ids"}
# Gates that should never fire: shown only when they find something, not as a clean row.
SILENT_WHEN_CLEAN = {"reserved_ids"}
MB_ROWS = [
    ("Reactions flagged by MACAW dead-end test", "dead_end", "count", "macaw", "macaw_results.tsv"),
    ("Reactions flagged as MACAW duplicates", "duplicates", "count", "macaw", "macaw_results.tsv"),
    ("Mass-imbalanced reactions", "mass_imbalance", "count", "macaw", "balance_results.csv"),
    ("Charge-imbalanced reactions", "charge_imbalance", "count", "macaw", "balance_results.csv"),
    ("Structure vs formula/charge inconsistencies", "structure_inconsistent", "count", "macaw",
     "qc_structure_consistency.csv"),
]
TASK_CHECKS = [
    ("YAML round-trip (cobrapy)", "roundtrip_cobra"),
    ("YAML round-trip (RAVEN)", "roundtrip_raven"),
    ("SBML round-trip", "roundtrip_sbml"),
    ("YAML lint", "yamllint"),
    ("Essential metabolic tasks", "tasks_essential"),
    ("Verification metabolic tasks", "tasks_verification"),
    ("Task files readable by RAVEN", "task_files"),
    ("Growth task with MAR00021 (animal GEMs)", "tasks_gr_mar00021"),
]
_DUP_COLS = ("duplicate_test_exact", "duplicate_test_directions", "duplicate_test_coefficients")


def _count_csv(path: Path, predicate=None, delimiter: str = ",") -> int | None:
    if not path.exists():
        return None
    with open(path, newline="", encoding="utf-8") as fh:
        return sum(1 for row in csv.DictReader(fh, delimiter=delimiter) if predicate is None or predicate(row))


def _distinct_csv(path: Path, column: str) -> int | None:
    if not path.exists():
        return None
    with open(path, newline="", encoding="utf-8") as fh:
        return len({row[column] for row in csv.DictReader(fh) if row.get(column)})


def _status_map(directory: Path) -> dict:
    """The combined qc_status.tsv as {check: result} ({} if absent). Holds the
    one-line checks (round-trip, yamllint, metabolic tasks) and the growth value."""
    path = directory / "qc_status.tsv"
    if not path.exists():
        return {}
    out: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) >= 2 and parts[0] != "check":
            out[parts[0]] = parts[1]
    return out


def _growth(directory: Path) -> float | None:
    try:
        return float(_status_map(directory)["growth"])
    except (KeyError, ValueError):
        return None


# memote_score.md is split into these two sections (see memoteSnapshot.py); each is
# parsed and compared only against the same section on the base branch, so a subset
# score is never diffed against a full-suite score.
MEMOTE_CORE = "Core subset"
MEMOTE_FULL = "Full suite"


def _memote_meta(directory: Path, title: str):
    """Parse one section of memote_score.md ->
    (total, mode, {section: score}, [(section, test, score)], model_version), or None
    if that section is absent or not yet computed (a placeholder with no total).
    model_version is empty for a section written before it was recorded."""
    path = directory / "memote_score.md"
    if not path.exists():
        return None
    full = path.read_text(encoding="utf-8")
    m = re.search(rf"^## {re.escape(title)}\s*$(.*?)(?=^## |\Z)", full, re.M | re.S)
    if m:
        text = m.group(1)
    elif title == MEMOTE_CORE:
        text = full  # back-compat: an older single-section file is the core subset
    else:
        return None
    total = re.search(r"Total score:\s*([\d.]+)\s*%", text)
    if not total:
        return None
    mode = re.search(r"Mode:\s*(.+?)\.", text)
    version = re.search(r"Model version:\s*(\w+)", text)
    sections = {m.group(1): float(m.group(2))
                for m in re.finditer(r"^\| (\w+) \| ([\d.]+)% \|$", text, re.M)}
    detailed = [(s, t, sc) for s, t, sc in re.findall(r"^\| (.+?) \| (.+?) \| ([\d.]+)% \|$", text, re.M)]
    return (float(total.group(1)), mode.group(1) if mode else "", sections, detailed,
            version.group(1) if version else "")


def _score_delta(cur, base) -> str:
    if cur is None or base is None:
        return ""
    d = cur - base
    if abs(d) < 0.05:
        return "0"
    return f"{d:+.1f} {':warning:' if d < 0 else ':white_check_mark:'}"


def _metrics(directory: Path) -> dict:
    completeness = directory / "qc_metabolite_completeness.csv"
    annotation = directory / "qc_annotation_issues.csv"
    unused = directory / "qc_unused_entities.csv"
    macaw = directory / "macaw_results.tsv"
    balance = directory / "balance_results.csv"
    reversibility = directory / "qc_reversibility.csv"
    return {
        "dup_keys": _count_csv(directory / "qc_duplicate_keys.csv"),
        "empty_rxn": _count_csv(directory / "qc_empty_reactions.csv"),
        "annot_consistency": _count_csv(directory / "qc_annotation_consistency.csv"),
        "removed_not_deprecated": _count_csv(directory / "qc_deprecation_completeness.csv"),
        "reserved_ids": _count_csv(directory / "qc_reserved_identifiers.csv"),
        "growth": _growth(directory),
        "missing_formula": _count_csv(completeness, lambda r: r.get("missing_formula") == "yes"),
        "missing_charge": _count_csv(completeness, lambda r: r.get("missing_charge") == "yes"),
        "cross_compartment": _count_csv(directory / "qc_cross_compartment_formulas.csv"),
        "reaction_issues": _count_csv(directory / "qc_reaction_sanity.csv"),
        "name_issues": _count_csv(directory / "qc_name_consistency.csv"),
        "rev_impossible": _count_csv(reversibility, lambda r: r.get("verdict") == "impossible"),
        "rev_questionable": _count_csv(reversibility, lambda r: r.get("verdict") == "questionable"),
        "rev_outdated": _count_csv(reversibility, lambda r: r.get("verdict") == "outdated"),
        "dup_reactions": _distinct_csv(directory / "qc_duplicate_reactions.csv", "group"),
        "split_compartments": _count_csv(directory / "qc_split_compartments.csv"),
        "twin_reactions": _distinct_csv(directory / "qc_twin_reactions.csv", "group"),
        "unused_met": _count_csv(unused, lambda r: r.get("kind") == "metabolite"),
        "unused_gene": _count_csv(unused, lambda r: r.get("kind") == "gene"),
        "malformed": _count_csv(annotation, lambda r: r.get("issue", "").startswith("malformed")),
        "inconsistent": _count_csv(annotation, lambda r: r.get("issue", "").startswith("inconsistent")),
        # "only when going ..." marks a reversible reaction limited to one direction; it can
        # still carry flux, so only true dead ends are counted.
        "dead_end": _count_csv(
            macaw,
            lambda r: r.get("dead_end_test", "") not in ("ok", "")
            and not r.get("dead_end_test", "").startswith("only when going"),
            delimiter="\t",
        ),
        "duplicates": _count_csv(
            macaw, lambda r: any(r.get(c, "") not in ("ok", "N/A", "") for c in _DUP_COLS), delimiter="\t"
        ),
        "mass_imbalance": _count_csv(balance, lambda r: r.get("mass_imbalance", "").strip() != ""),
        "charge_imbalance": _count_csv(balance, lambda r: r.get("charge_imbalance", "").strip() != ""),
        # the CSV lists only the inconsistent metabolites, so its row count is the metric
        "structure_inconsistent": _count_csv(directory / "qc_structure_consistency.csv"),
    }


IMPROVED = ":sparkles:"  # this got better vs base -- distinct from white_check_mark ("unchanged")


def _icon(value, base, kind):
    """Return (delta_text, icon, regression, fatal). ``white_check_mark`` means
    unchanged (clean now, and either no base or no change since it); an actual
    improvement -- a count that fell, a score that rose, growth that got fixed --
    gets IMPROVED instead, so "better than before" is never confused with "nothing
    to see here"."""
    if kind == "growth":
        grows = value > 1e-6
        if not grows:
            return "new" if base is None else (f"{value - base:+.3g}" if abs(value - (base or 0)) > 1e-6 else "0"), ":x:", False, True
        if base is None:
            return "new", ":white_check_mark:", False, False
        change = value - base
        delta = f"{change:+.3g}" if abs(change) > 1e-6 else "0"
        grew_before = base > 1e-6
        return delta, (":white_check_mark:" if grew_before else IMPROVED), False, False
    if kind == "score":  # higher is better; a drop is a (non-blocking) warning
        if base is None:
            return "new", (":white_check_mark:" if value > 0 else ":warning:"), False, False
        change = value - base
        if change < -0.05:
            return f"{change:+.1f}", ":warning:", True, False
        if change > 0.05:
            return f"{change:+.1f}", IMPROVED, False, False
        return "0", ":white_check_mark:", False, False
    # count: rose vs base -> regression (x); fell -> improved; non-zero and unchanged
    # -> pre-existing (warning); zero -> ok
    if base is None:
        return "new", (":warning:" if value > 0 else ":white_check_mark:"), False, False
    change = int(value) - int(base)
    if change > 0:
        return f"+{change}", ":x:", True, False
    if change < 0:
        return str(change), IMPROVED, False, False
    if value > 0:
        return "0", ":warning:", False, False
    return "0", ":white_check_mark:", False, False


def _cell(value, kind, detail, *, bold: bool = False) -> str:
    """The value, linked to its detail CSV (relative to data/testResults) when it is a
    positive count or a growth failure."""
    text = f"{value:.3g}" if kind == "growth" else (f"{value:.1f}" if kind == "score" else str(int(value)))
    if bold:
        text = f"**{text}**"
    linkable = (kind == "count" and value) or (kind == "growth" and value <= 1e-6)
    if detail and linkable:
        return f"[{text}]({detail})"
    return text


def _compute_rows(rows_spec, current: dict, base: dict) -> list[dict]:
    """Evaluate every (label, key, kind, group, detail) row once. Both the full-detail
    table and the condensed comment's section row/callouts are built from this list,
    so the two can never disagree with each other."""
    computed = []
    for label, key, kind, group, detail in rows_spec:
        value = current.get(key)
        if value is None or group in RUNNING:
            computed.append({"label": label, "kind": kind, "detail": detail, "key": key, "pending": True,
                              "icon": ":hourglass_flowing_sand:"})
            continue
        delta, icon, regression, fatal = _icon(value, base.get(key), kind)
        fatal = fatal or (key in ("dup_keys", "rev_impossible", "reserved_ids") and value > 0)
        if key == "rev_questionable":  # non-blocking by design; new ones are listed by name
            regression = False
            icon = ":warning:" if value else ":white_check_mark:"
        computed.append({
            "label": label, "kind": kind, "detail": detail, "key": key, "pending": False,
            "value": value, "delta": delta, "icon": icon, "regression": regression, "fatal": fatal,
        })
    return computed


def _drop_silent(computed: list[dict]) -> list[dict]:
    """Leave out the SILENT_WHEN_CLEAN rows unless they found something; while running
    they stay out too, so a check that should never fire adds no line to the report."""
    return [r for r in computed
            if r["key"] not in SILENT_WHEN_CLEAN or (not r["pending"] and r["value"])]


def _full_table(computed: list[dict]) -> list[str]:
    """Every row, unabbreviated. Full-detail file only."""
    lines = []
    for r in computed:
        name = _labelled(r["label"]) + (" **(gate)**" if r["key"] in GATE_KEYS else "")
        if r["pending"]:
            lines.append(f"| {name} | _running_ | | :hourglass_flowing_sand: |")
        else:
            lines.append(f"| {name} | {_cell(r['value'], r['kind'], r['detail'])} | "
                          f"{r['delta']} | {r['icon']} |")
    return lines


def _ordered(computed: list[dict]) -> list[dict]:
    """The rows in NETWORK_SECTIONS order, so callouts list them in the same order."""
    by_key = {r["key"]: r for r in computed}
    return [by_key[key] for _, keys in NETWORK_SECTIONS for key in keys if key in by_key]


def _sectioned_tables(computed: list[dict], head: str, sep: str) -> list[str]:
    """One table per NETWORK_SECTIONS topic; the reaction-direction caveat sits with its rows."""
    by_key = {r["key"]: r for r in computed}
    lines: list[str] = []
    for title, keys in NETWORK_SECTIONS:
        rows = [by_key[key] for key in keys if key in by_key]
        if not rows:
            continue
        lines += [f"#### {title}", ""]
        if title == "Reaction directions":
            lines += [REVERSIBILITY_NOTE, ""]
        lines += [head, sep, *_full_table(rows), ""]
    return lines


def _section_summary(computed: list[dict]) -> dict:
    """One section's condensed-comment row, plus the specific non-clean rows to name
    beneath it. A clean row contributes only to the section's count."""
    regressions = [r for r in computed if not r["pending"] and r.get("regression")]
    improved = [r for r in computed if not r["pending"] and r["icon"] == IMPROVED]
    warnings = [r for r in computed if not r["pending"] and r["icon"] == ":warning:"]
    pending = [r for r in computed if r["pending"]]
    fatal = any(r.get("fatal") for r in computed)
    if fatal:
        status = ":x: **blocked**"
    elif regressions:
        status = f":x: **{len(regressions)}** regression(s)"
    elif pending:
        status = f":hourglass_flowing_sand: **{len(pending)}** running"
    elif warnings:
        status = f":warning: **{len(warnings)}** pre-existing"
    elif improved:
        status = f"{IMPROVED} **{len(improved)}** improved"
    else:
        status = ":white_check_mark: all clean"
    return {
        "status": status, "fatal": fatal, "regressions": regressions,
        "improved": improved, "warnings": warnings, "pending": pending,
    }


def _callout(rows: list[dict], *, verb: str) -> list[str]:
    """A bulleted list naming specific rows, e.g. '**Pre-existing:**' /
    '- Cross-refs inconsistent across compartments: **3**'. Only called for rows that
    need naming -- a clean row is already fully accounted for by the section row's
    count. Returns the lines to insert (empty when there is nothing to name)."""
    if not rows:
        return []
    return [f"**{verb}:**"] + [
        f"- {r['label']}: {_cell(r['value'], r['kind'], r['detail'], bold=True)}" for r in rows
    ]


def _task_rows() -> list[dict]:
    """Round-trip, YAML lint and metabolic-task pass/fail from the shared qc_status.tsv
    the workflow writes. That file is committed, so it is present at checkout with
    stale values from a previous run; it is only refreshed once the checks in the
    early "checks" phase have run. While that phase is still going ("checks" in
    RUNNING) every row shows as running rather than the stale committed value; a
    missing key likewise means the check has not finished yet.

    Every one of these is a merge gate (see the README), unlike most of the model
    checks, so a failure here is always named, never folded into a bare count.
    """
    pending_group = "checks" in RUNNING
    status = {} if pending_group else _status_map(RESULTS)
    rows = []
    for label, name in TASK_CHECKS:
        val = status.get(name, "")
        if not val:
            rows.append({"label": label, "pending": True, "icon": ":hourglass_flowing_sand:", "result": "_running_"})
        elif "/" in val:  # tasks: "failed/total"
            failed, total = val.split("/")[:2]
            ok = int(failed) == 0
            rows.append({"label": label, "pending": False, "ok": ok,
                         "result": f"{total} passed" if ok else f"{failed} failed",
                         "icon": ":white_check_mark:" if ok else ":x:"})
        else:  # round-trip / lint: pass|fail
            ok = val.lower() == "pass"
            rows.append({"label": label, "pending": False, "ok": ok, "result": val,
                         "icon": ":white_check_mark:" if ok else ":x:"})
    return rows


def _task_summary(rows: list[dict]) -> dict:
    failed = [r for r in rows if not r["pending"] and not r["ok"]]
    pending = [r for r in rows if r["pending"]]
    if failed:
        status = f":x: **{len(failed)}** failed"
    elif pending:
        status = f":hourglass_flowing_sand: **{len(pending)}** running"
    else:
        status = ":white_check_mark: all pass"
    return {"status": status, "failed": failed, "pending": pending}


def _memote_data(current: Path, base: Path | None) -> dict:
    """Parsed MEMOTE state, shared by the full-file section and the condensed row."""
    if "memote" in RUNNING:
        return {"pending": True}
    core = _memote_meta(current, MEMOTE_CORE)
    if core is None:
        return {"pending": True}
    total, mode, sections, detailed, _ = core
    base_ok = bool(base and base.exists())
    b = _memote_meta(base, MEMOTE_CORE) if base_ok else None
    b_total, b_sections = (b[0], b[2]) if b else (None, {})
    full = _memote_meta(current, MEMOTE_FULL)
    bf = _memote_meta(base, MEMOTE_FULL) if base_ok else None
    # The full suite runs only on request, so its section can be left over from an
    # earlier model (e.g. inherited from the target branch). It counts as this
    # model's score only when it was computed on exactly this model version.
    full_current = bool(full and full[4] and full[4] == qcStatus.model_version())
    return {
        "pending": False, "total": total, "mode": mode, "sections": sections, "detailed": detailed,
        "b_total": b_total, "b_sections": b_sections, "full": full, "bf_total": bf[0] if bf else None,
        "full_current": full_current,
    }


def _memote_full_section(data: dict) -> str:
    if data["pending"]:
        return "_running_ &middot; :hourglass_flowing_sand:"
    lines = [f"**Total score: {data['total']:.1f}%** ({data['mode']}) &nbsp; "
             f"{_score_delta(data['total'], data['b_total'])}".rstrip(), ""]
    if data["sections"]:
        lines += ["| Section | Score | &Delta; vs base |", "| --- | ---: | ---: |"]
        lines += [f"| {sec} | {sc:.1f}% | {_score_delta(sc, data['b_sections'].get(sec))} |"
                  for sec, sc in data["sections"].items()]
    if data["detailed"]:
        lines += ["", "<details><summary>Per-test scores</summary>", "",
                  "| Section | Test | Score |", "| --- | --- | ---: |"]
        lines += [f"| {s} | {t} | {sc}% |" for s, t, sc in data["detailed"]]
        lines += ["", "</details>"]
    if data["full"] is not None and data["full_current"]:
        lines += ["", f"**Full suite: {data['full'][0]:.1f}%** &nbsp; "
                  f"{_score_delta(data['full'][0], data['bf_total'])} "
                  "&middot; _for this model version._".rstrip()]
    elif data["full"] is not None:
        lines += ["", f"_Full suite: {data['full'][0]:.1f}%, from an earlier model version; "
                  "comment_ `/run memote` _to update it._"]
    else:
        lines += ["", "_Full suite not run for this model version; comment_ `/run memote` _to add it._"]
    return "\n".join(lines)


def _memote_summary(data: dict) -> dict:
    if data["pending"]:
        return {"status": ":hourglass_flowing_sand: running"}
    # The full suite is the better score, so it is shown whenever it is current;
    # otherwise the core subset, which runs on every push. Each is compared only with
    # the same kind of score on the base branch.
    if data["full_current"]:
        total, base_total, kind = data["full"][0], data["bf_total"], "full suite"
    else:
        total, base_total, kind = data["total"], data["b_total"], "core subset"
    _, icon, dropped, _ = _icon(total, base_total, "score")
    return {"status": f"{icon} **{total:.1f}%** ({kind})", "dropped": dropped}


def _gene_essentiality_full_section() -> str:
    # Gene essentiality takes hours and is not run on every pull request. Its result
    # file (gene-essential.csv) is committed and persists across pull requests, so it
    # would be stale here - the result is shown in its own comment when run instead.
    return ("_Not run automatically (it takes hours). Comment_ `/run gene-essentiality` "
            "_to run it on this pull request; the result posts as its own comment._")


def _gates_line(current: dict, base: dict) -> str:
    """One-line status of the merge gates (duplicate keys, growth, direction alarms, and reserved
    identifiers when there are any), appended to the verdict so they are visible without
    following any link."""
    if "checks" in RUNNING:
        return ""
    parts = []
    for label, key, kind in (("duplicate keys", "dup_keys", "count"), ("growth", "growth", "growth"),
                             ("direction alarms", "rev_impossible", "count")):
        value = current.get(key)
        if value is None:
            if key == "rev_impossible":  # a base branch from before this check
                continue
            return ""
        _, icon, _, _ = _icon(value, base.get(key), kind)
        text = f"{value:.3g}" if kind == "growth" else str(int(value))
        parts.append(f"{label} **{text}** {icon}")
    if current.get("reserved_ids"):
        parts.append(f"reserved identifiers **{int(current['reserved_ids'])}** :x:")
    return " Gates: " + ", ".join(parts) + "."


def main() -> int:
    have_base = bool(BASE_DIR) and Path(BASE_DIR).exists()
    current = _metrics(RESULTS)
    base = _metrics(Path(BASE_DIR)) if have_base else {}

    network_rows = _drop_silent(_ordered(_compute_rows(MODEL_ROWS + MB_ROWS, current, base)))
    network_summary = _section_summary(network_rows)
    task_rows = _task_rows()
    task_summary = _task_summary(task_rows)
    memote_data = _memote_data(RESULTS, Path(BASE_DIR) if BASE_DIR else None)
    memote_summary = _memote_summary(memote_data)

    fatal = network_summary["fatal"] or bool(task_summary["failed"])
    regressions = len(network_summary["regressions"])
    pending = len(network_summary["pending"]) + len(task_summary["pending"]) + (1 if memote_data["pending"] else 0)
    warnings = len(network_summary["warnings"])

    if fatal:
        causes = [r["label"] for r in network_rows if r.get("fatal")] + [r["label"] for r in task_summary["failed"]]
        verdict = f":x: **Merge blocked:** {', '.join(causes)}."
    elif regressions:
        extra = f" ({pending} check(s) still running)" if pending else ""
        verdict = f":x: **{regressions}** regression(s) vs `{BASE_REF}`{extra}. Review the row(s) below."
    elif pending:
        verdict = f":hourglass_flowing_sand: **{pending}** check(s) still running. The rest are unchanged vs `{BASE_REF}`."
    elif not have_base:
        verdict = ":information_source: First run for this comparison; no target-branch baseline yet."
    elif warnings:
        verdict = f":warning: **{warnings}** pre-existing finding(s), no regressions vs `{BASE_REF}`. Non-blocking."
    else:
        verdict = f":white_check_mark: All checks clean, no regressions vs `{BASE_REF}`."
    verdict += _gates_line(current, base)

    # --- condensed comment: one row per section, only non-clean checks named ---
    full_report_status = "[model_qc_summary.md](model_qc_summary.md)"
    section_table = [
        "| Section | Status |",
        "| --- | --- |",
        f"| Model &amp; network checks ({len(network_rows)}) | {network_summary['status']} |",
        f"| Model file &amp; metabolic tasks ({len(task_rows)}) | {task_summary['status']} |",
        f"| MEMOTE | {memote_summary['status']} |",
        f"| Full report | {full_report_status} |",
    ]
    reversibility_blocks, new_warnings = _reversibility_callouts(RESULTS, Path(BASE_DIR) if have_base else None)
    # with new warnings, the warning row's count is not all pre-existing
    pre_existing = [r for r in network_summary["warnings"]
                    if not (new_warnings and r["key"] == "rev_questionable")]
    callout_blocks = [
        *reversibility_blocks,
        _callout(network_summary["regressions"], verb="Regression(s)"),
        (["**Gate failure(s):**"] + [f"- {r['label']}: {r['result']}" for r in task_summary["failed"]]
         if task_summary["failed"] else []),
        _callout(network_summary["improved"], verb="Improved"),
        _callout(pre_existing, verb="Pre-existing") if not regressions else [],
    ]
    callout_blocks = [b for b in callout_blocks if b]
    callouts: list[str] = []
    for i, block in enumerate(callout_blocks):
        if i:
            callouts.append("")
        callouts.extend(block)

    comment_lines = [
        "## Model quality report",
        "",
        verdict,
        "",
        *section_table,
        "",
        *callouts,
    ]
    if callouts:
        comment_lines.append("")
    comment_lines.append(
        f":white_check_mark: unchanged &middot; {IMPROVED} improved vs `{BASE_REF}` &middot; "
        f":warning: pre-existing, non-blocking &middot; :x: regression"
    )
    if COMMIT_SHA:
        comment_lines += ["", f"Results for commit {COMMIT_SHA[:7]}."]
    COMMENT_MD.write_text("\n".join(comment_lines) + "\n", encoding="utf-8")

    # --- full detail file: every row, unabbreviated ---
    head = f"| Check | Result | &Delta; vs `{BASE_REF}` | |"
    sep = "| --- | ---: | ---: | :---: |"
    task_head = "| Check | Result | |"
    task_sep = "| --- | ---: | :---: |"
    full_lines = [
        "## Model quality report -- full detail",
        "",
        "_This is the full, per-check breakdown behind the pull-request comment's summary table._ "
        "_Row names link to their explanation in the [testResults README](README.md)._",
        "",
        "### Model & network checks",
        "_Rows marked **(gate)** block the merge; every other row is a non-blocking report._",
        "",
        *_sectioned_tables(network_rows, head, sep),
        "### Model file and metabolic tasks",
        "",
        task_head, task_sep,
        *[f"| {_labelled(r['label'])} | {r['result']} | {r['icon']} |" for r in task_rows],
        "",
        f"### {_labelled('MEMOTE')}",
        "",
        _memote_full_section(memote_data),
        "",
        "_The total above is the fast core subset, run on every push. Comment_ `/run memote` "
        "_to run the full suite on this pull request; the summary shows it while the model is unchanged._",
        "",
        f"### {_labelled('Gene essentiality (Hart 2015)')}",
        "",
        _gene_essentiality_full_section(),
        "",
        ":x: = a count rose vs the target branch (regression) &middot; "
        ":warning: = a pre-existing non-zero finding (non-blocking) &middot; "
        ":hourglass_flowing_sand: = still running. Counts link to the CSV listing the exact entries.",
    ]
    FULL_MD.write_text("\n".join(full_lines) + "\n", encoding="utf-8")

    print("\n".join(comment_lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
