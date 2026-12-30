#!/usr/bin/env python3
"""Compare the programs and paper used here with one revision per supplier."""
from __future__ import annotations

import argparse
import json
import os
import re
import urllib.request
from pathlib import Path

if not __debug__:
    raise SystemExit("sync_shared_files.py: refusing to run under python -O")

ROOT = Path(__file__).resolve().parent.parent

UPSTREAM_FILES = [
    ("dossiers", "demonstrators/boson_fermion_stabilizer_and_symplectic_pauli.py", "verify/boson_fermion_stabilizer_and_symplectic_pauli.py"),
    ("dossiers", "demonstrators/nonabelian_gauge_holonomy_and_cographic_faults.py", "verify/nonabelian_gauge_holonomy_and_cographic_faults.py"),
    ("dossiers", "demonstrators/coalescing_nodes_divided_differences.py", "verify/coalescing_nodes_divided_differences.py"),
    ("dossiers", "shipping_pack/nordic_rectangular_bbp_shrink.m", "notes/nordic_rectangular_bbp_shrink.m"),
    ("dossiers", "shipping_pack/test_nordic_rectangular_bbp_shrink.m", "notes/test_nordic_rectangular_bbp_shrink.m"),
    ("collatz", "shipping_pack/D2_Carrier_Bias_Order_Note.tex", "tex/D2_Carrier_Bias_Order_Note.tex"),
    ("collatz", "explore/verification/verify_two_sided_ladder.py", "verify/verify_two_sided_ladder.py"),
]


def read_url(url, headers=None):
    req = urllib.request.Request(url, headers={"User-Agent": "TheCosmicPattern-notes-sync", **(headers or {})})
    with urllib.request.urlopen(req, timeout=20) as response:
        return response.read()


def revision(repo):
    token = os.environ.get("GITHUB_TOKEN") or os.environ.get("GH_TOKEN")
    headers = {"Authorization": f"Bearer {token}"} if token else {}
    data = read_url(f"https://api.github.com/repos/TheCosmicPattern/{repo}/commits/main", headers)
    sha = json.loads(data)["sha"]
    if not re.fullmatch("[0-9a-f]{40}", sha):
        raise ValueError(f"missing revision for {repo}")
    return sha


def check_inputs(transfers, root):
    # The paper and programs people actually use still require a supplier
    # if both the import list and an inventory generated from it lose a row.
    guide = (root / "README.md").read_text(encoding="utf-8")
    # Follow the documented use. D2 receives both its letter and its
    # verifier from Collatz. A local-only program outside the table is free
    # to run without becoming an import.
    required = set()
    for row in guide.splitlines():
        if not row.startswith("| "):
            continue
        supplier = "collatz" if row.startswith("| D2 ") else "dossiers"
        required.update((supplier, name) for name in re.findall(
            r"\]\((verify/[\w.-]+\.py|notes/[\w.-]+\.m|tex/[\w.-]+_Note\.tex)(?:#[^)]*)?\)", row))
    received = [(repo, dest) for repo, _, dest in transfers]
    if not required or sorted(received) != sorted(required):
        raise ValueError(f"imports disagree with local uses: expected {sorted(required)}, got {received}")
    for repo, source, dest in transfers:
        local = root / dest
        if (Path(source).name != local.name or ".." in Path(source).parts
                or not re.fullmatch(r"(?:[\w.-]+/)+[\w.-]+", source) or local.resolve() != local
                or not local.is_file() or not local.read_bytes().strip()):
            raise ValueError(f"missing, empty or misdirected input: {dest} from {repo}/{source}")


def compare(transfers, root, apply=False):
    check_inputs(transfers, root)
    # A moving branch can supply two files that were never released
    # together. Pin first and read every input before changing any copy.
    pins = {repo: revision(repo) for repo in sorted({p[0] for p in transfers})}
    edits = {}
    for repo, source, dest in transfers:
        url = f"https://raw.githubusercontent.com/TheCosmicPattern/{repo}/{pins[repo]}/{source}"
        data = read_url(url)
        if not data.strip():
            raise ValueError(f"empty upstream file: {source}")
        path = root / dest
        same = path.read_bytes() == data
        print(f"[{'OK' if same else 'DRIFT'}] {dest} <- {repo}@{pins[repo]}/{source}")
        if not same:
            edits[path] = data
    if apply:
        for path, data in edits.items():
            path.write_bytes(data)
        print(f"Updated {len(edits)} files")
    return int(bool(edits) and not apply)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--local", action="store_true", help="Check inputs without network access")
    action.add_argument("--check", action="store_true", help="Compare against supplier revisions (default)")
    action.add_argument("--apply", action="store_true", help="Replace differing local copies")
    args = parser.parse_args()
    if args.local:
        check_inputs(UPSTREAM_FILES, ROOT)
        print("All documented imports are present")
        return 0
    return compare(UPSTREAM_FILES, ROOT, args.apply)


if __name__ == "__main__":
    raise SystemExit(main())
