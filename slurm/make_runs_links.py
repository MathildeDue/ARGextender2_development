#!/usr/bin/env python3
"""Rebuild the legacy runs/ paths as a compatibility view of the reorganised results (2026-11-22).

On 2026-11-22 everything under runs/ was moved to results/, data/, development/, scratch/ and logs/
(restructure_mapping.tsv: old_path -> new_path). The job scripts, evaluation scripts, run manifests
(`work_dir`, output paths) and stored tables (`benchmark` columns) still name the old runs/ paths. This
script recreates every old path that lay under runs/ as a relative symlink to its new location, so all of
them resolve again. The real data stays where it is; runs/ only holds folders and symlinks.

  restructure_mapping.tsv is the only source: one symlink per row whose old_path starts with runs/
  (rows whose new_path is not a path, e.g. "(remove: symlinks only)", are ignored).
  Folders between runs/ and a link are created as real folders, so assemblies merged from two old
  benchmarks get one link per sample and new runs can still be written beside them.
  runs/cami/truth (kept on purpose by the restructure) is checked and never changed.

Safety:
  * `create` validates the whole plan first and changes nothing if any problem is found: an existing
    path that is not already the expected symlink, an ancestor that is a symlink or a file, a missing
    target, a target outside the repository or under runs/, an old path nested inside another one.
  * Nothing is ever overwritten. A path that is already the expected symlink is left as it is
    (rerunning `create` is safe and creates only what is missing).
  * Every folder and symlink the script creates is appended to the log (default logs/runs_links.tsv,
    flushed line by line) together with its exact link text.
  * `undo` removes only symlinks recorded in the log as created by this script, and only if they still
    hold the recorded link text and that still matches the mapping; then the logged folders, only if
    empty. Anything else is reported and left alone.
  * `--dry-run` (with create or undo) prints the plan and touches nothing, the log included.

Usage (from the repository root):
  python3 slurm/make_runs_links.py create --dry-run [--plan-out FILE]
  python3 slurm/make_runs_links.py create
  python3 slurm/make_runs_links.py check        # every expected link exists and resolves to its target
  python3 slurm/make_runs_links.py undo --dry-run
  python3 slurm/make_runs_links.py undo
Exit status: 0 ok, 1 problems found (nothing changed by create), 2 usage error.
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path, PurePosixPath

KEEP = {"runs/cami/truth"}  # existing compatibility link, never changed
LOG_FIELDS = ("time", "action", "path", "target")


@dataclass(frozen=True)
class Link:
    path: str  # repository-relative, e.g. runs/cami/bench_sasm/C-sasm-k25/sample_0
    target: str  # repository-relative real location, e.g. results/assemblies/C_mapping-k25/sample_0

    @property
    def text(self) -> str:
        """Relative link text, as stored in the symlink."""
        return os.path.relpath(self.target, os.path.dirname(self.path))


def read_mapping(mapping: Path) -> tuple[list[Link], list[str]]:
    links, errors = [], []
    with mapping.open(newline="") as f:
        for n, row in enumerate(csv.DictReader(f, delimiter="\t"), start=2):
            old, new = row["old_path"].strip().rstrip("/"), row["new_path"].strip().rstrip("/")
            if not old.startswith("runs/") or new.startswith("("):
                continue
            for p in (old, new):
                pp = PurePosixPath(p)
                if pp.is_absolute() or ".." in pp.parts:
                    errors.append(f"{mapping.name}:{n}: path must be repository-relative without '..': {p}")
            links.append(Link(old, new))
    seen: dict[str, Link] = {}
    for link in links:
        if link.path in seen:
            errors.append(f"old path listed twice: {link.path}")
        seen[link.path] = link
    for path in sorted(seen):
        for parent in PurePosixPath(path).parents:
            if str(parent) in seen:
                errors.append(f"old path {path} lies inside old path {parent}")
    return links, errors


def classify(repo: Path, link: Link) -> tuple[str, str]:
    """('create' | 'present' | 'keep' | 'error', detail) for one link."""
    p, t = repo / link.path, repo / link.target
    if not os.path.lexists(t):
        return "error", f"target missing: {link.target}"
    if os.path.islink(t):
        return "error", f"target is itself a symlink: {link.target}"
    if link.target == "runs" or link.target.startswith("runs/"):
        return "error", f"target lies under runs/: {link.target}"
    anc = repo
    for part in PurePosixPath(link.path).parts[:-1]:
        anc = anc / part
        if os.path.islink(anc) or (os.path.lexists(anc) and not anc.is_dir()):
            return "error", f"ancestor is not a real folder: {anc.relative_to(repo)}"
    if os.path.lexists(p):
        if os.path.islink(p) and os.readlink(p) == link.text:
            return ("keep" if link.path in KEEP else "present"), ""
        kind = f"symlink -> {os.readlink(p)}" if os.path.islink(p) else ("folder" if p.is_dir() else "file")
        return "error", f"path exists ({kind}), expected symlink -> {link.text}"
    if link.path in KEEP:
        return "error", f"{link.path} should already exist and is never created by this script"
    return "create", ""


def read_log(log: Path) -> list[dict[str, str]]:
    if not log.exists():
        return []
    with log.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class Logger:
    def __init__(self, log: Path) -> None:
        new = not log.exists()
        self.f = log.open("a", newline="")
        self.w = csv.writer(self.f, delimiter="\t", lineterminator="\n")
        if new:
            self.w.writerow(LOG_FIELDS)

    def write(self, action: str, path: str, target: str = "") -> None:
        self.w.writerow((datetime.now().isoformat(timespec="seconds"), action, path, target))
        self.f.flush()
        os.fsync(self.f.fileno())

    def close(self) -> None:
        self.f.close()


def create(repo: Path, links: list[Link], log: Path, dry_run: bool, plan_out: Path | None) -> int:
    results = [(link, *classify(repo, link)) for link in links]
    errors = [(link, d) for link, s, d in results if s == "error"]
    todo = [link for link, s, _ in results if s == "create"]
    counts = {s: sum(1 for _, x, _ in results if x == s) for s in ("create", "present", "keep", "error")}
    dirs: list[str] = []
    for link in todo:
        for parent in reversed(PurePosixPath(link.path).parents[:-1]):  # runs, runs/cami, ...
            if not os.path.lexists(repo / parent) and str(parent) not in dirs:
                dirs.append(str(parent))
    print(
        f"plan: {len(links)} mapped runs/ paths: {counts['create']} to create, {counts['present']} already "
        f"present, {counts['keep']} kept unchanged, {counts['error']} problems; {len(dirs)} folders to create"
    )
    if plan_out:
        with plan_out.open("w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(("status", "path", "link_text", "target", "detail"))
            for link, s, d in results:
                w.writerow((s, link.path, link.text, link.target, d))
        print(f"plan written to {plan_out}")
    for link, d in errors:
        print(f"PROBLEM {link.path}: {d}", file=sys.stderr)
    if errors:
        print("nothing changed", file=sys.stderr)
        return 1
    if dry_run or not todo:
        print("dry run: nothing changed" if dry_run else "nothing to do")
        return 0
    logger = Logger(log)
    try:
        for d in dirs:
            os.mkdir(repo / d)  # fails if it appeared meanwhile: never reuse a path we did not check
            logger.write("mkdir", d)
        for link in todo:
            os.symlink(link.text, repo / link.path)  # never replaces: raises FileExistsError
            logger.write("link", link.path, link.text)
    finally:
        logger.close()
    print(f"created {len(dirs)} folders and {len(todo)} symlinks; log: {log}")
    return check(repo, links)


def check(repo: Path, links: list[Link]) -> int:
    bad = 0
    for link in links:
        p, t = repo / link.path, repo / link.target
        if not os.path.islink(p):
            print(f"MISSING {link.path}", file=sys.stderr)
            bad += 1
        elif os.readlink(p) != link.text:
            print(f"WRONG {link.path} -> {os.readlink(p)} (expected {link.text})", file=sys.stderr)
            bad += 1
        elif not p.exists() or os.path.realpath(p) != os.path.realpath(t):
            print(f"UNRESOLVED {link.path} -> {link.text}", file=sys.stderr)
            bad += 1
    print(f"check: {len(links) - bad} of {len(links)} links resolve to their mapped targets")
    return 1 if bad else 0


def undo(repo: Path, links: list[Link], log: Path, dry_run: bool) -> int:
    expected = {link.path: link.text for link in links}
    owned_links: dict[str, str] = {}
    owned_dirs: list[str] = []
    for r in read_log(log):
        if r["action"] == "link":
            owned_links[r["path"]] = r["target"]
        elif r["action"] == "unlink":
            owned_links.pop(r["path"], None)
        elif r["action"] == "mkdir":
            owned_dirs.append(r["path"])
        elif r["action"] == "rmdir" and r["path"] in owned_dirs:
            owned_dirs.remove(r["path"])
    remove, skipped = [], 0
    for path, text in owned_links.items():
        p = repo / path
        if not os.path.lexists(p):
            print(f"gone already: {path}")
        elif not os.path.islink(p) or os.readlink(p) != text or expected.get(path) != text:
            print(f"SKIP {path}: no longer the symlink this script created (-> {text})", file=sys.stderr)
            skipped += 1
        else:
            remove.append(path)
    print(f"undo: {len(remove)} symlinks to remove, {skipped} skipped, {len(owned_dirs)} logged folders")
    if dry_run:
        print("dry run: nothing changed")
        return 1 if skipped else 0
    logger = Logger(log)
    try:
        for path in remove:
            os.unlink(repo / path)
            logger.write("unlink", path, owned_links[path])
        for d in sorted(owned_dirs, key=lambda x: x.count("/"), reverse=True):
            p = repo / d
            if os.path.islink(p) or not p.is_dir():
                continue
            if any(p.iterdir()):
                print(f"kept non-empty folder {d}")
                continue
            os.rmdir(p)
            logger.write("rmdir", d)
    finally:
        logger.close()
    return 1 if skipped else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=("create", "check", "undo"))
    ap.add_argument("--dry-run", action="store_true", help="create/undo: show the plan, change nothing")
    ap.add_argument("--repo", type=Path, default=Path(__file__).resolve().parent.parent)
    ap.add_argument("--mapping", type=Path, help="default: REPO/restructure_mapping.tsv")
    ap.add_argument("--log", type=Path, help="default: REPO/logs/runs_links.tsv")
    ap.add_argument("--plan-out", type=Path, help="create: write the per-path plan as TSV here")
    a = ap.parse_args()
    repo = a.repo.resolve()
    mapping = a.mapping or repo / "restructure_mapping.tsv"
    log = a.log or repo / "logs" / "runs_links.tsv"
    if not (repo / "legacy" / "checksums.sha256").is_file():
        ap.error(f"{repo} is not the ARGprofiler2 repository")
    links, errors = read_mapping(mapping)
    for e in errors:
        print(f"PROBLEM {e}", file=sys.stderr)
    if errors:
        return 1
    if a.command == "create":
        return create(repo, links, log, a.dry_run, a.plan_out)
    if a.command == "check":
        return check(repo, links)
    return undo(repo, links, log, a.dry_run)


if __name__ == "__main__":
    sys.exit(main())
