#!/usr/bin/env python3
"""Prepare an uncompiled Rust experiment in a clean detached worktree only."""
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent


def git(*args, check=True):
    return subprocess.run(["git", "-C", str(ROOT), *args], check=check,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)


def main():
    if git("symbolic-ref", "-q", "HEAD", check=False).returncode != 1:
        raise SystemExit("Refusing: use a detached experimental worktree, not a branch checkout.")
    if git("status", "--porcelain").stdout:
        raise SystemExit("Refusing: experimental worktree must be clean.")
    plan = json.loads((HERE / "rust-trial-plan.json").read_text())
    overlay = (HERE / "wide_fold.rs").read_text()
    updates = {}
    for file in plan["files"]:
        path = ROOT / file["path"]
        if git("hash-object", str(path)).stdout.strip() != file["blob"]:
            raise SystemExit(f"Refusing: source blob does not match: {file['path']}")
        source = path.read_text()
        for change in file["replacements"]:
            old, new = change["old"], change["new"].replace("@@WIDE_FOLD_SOURCE@@", overlay)
            if source.count(old) != 1:
                raise SystemExit(f"Refusing: anchor not unique: {file['path']}")
            source = source.replace(old, new, 1)
        updates[path] = source
    # Validate all anchors and source identities before changing any file.
    for path, source in updates.items():
        path.write_text(source)
    print("Draft Rust trial applied. No build, commit, push, or validation performed.")
    print(git("diff", "--stat").stdout, end="")


if __name__ == "__main__":
    main()
