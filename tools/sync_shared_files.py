#!/usr/bin/env python3
"""Check or sync the 7 authoritative mirrored files owned by dossiers and collatz into notes.

Zero third-party dependencies. Refuses to run under python -O.
"""
from __future__ import annotations

import argparse
import hashlib
import os
import sys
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


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def fetch_raw(repo: str, path: str, ref: str = "main") -> bytes:
    url = f"https://raw.githubusercontent.com/TheCosmicPattern/{repo}/{ref}/{path}"
    headers = {"User-Agent": "TheCosmicPattern-notes-sync"}
    token = os.environ.get("GITHUB_TOKEN") or os.environ.get("GH_TOKEN")
    if token:
        headers["Authorization"] = f"Bearer {token}"
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req, timeout=20) as resp:
        return resp.read()


def self_test_failing_twin() -> None:
    """Prove byte-drift detection rejects a single-byte mutation."""
    a = b"exact-bytes"
    b = b"exact-bytez"
    assert sha256_bytes(a) != sha256_bytes(b), "failing twin: mutated bytes collided"


def main() -> int:
    parser = argparse.ArgumentParser(description="Check or sync upstream mirrored files into notes")
    parser.add_argument("--check", action="store_true", help="Exit 1 if any mirrored file differs from upstream main")
    parser.add_argument("--apply", action="store_true", help="Overwrite drifted local mirror files with upstream main bytes")
    args = parser.parse_args()

    self_test_failing_twin()
    drifted: list[str] = []
    for repo, upstream_path, local_rel in UPSTREAM_FILES:
        local_path = ROOT / local_rel
        assert local_path.exists(), f"missing local mirror: {local_rel}"
        upstream_bytes = fetch_raw(repo, upstream_path)
        local_bytes = local_path.read_bytes()
        if sha256_bytes(upstream_bytes) != sha256_bytes(local_bytes):
            drifted.append(f"{local_rel} <- {repo}/{upstream_path}")
            if args.apply:
                local_path.write_bytes(upstream_bytes)
                print(f"[SYNCED] {local_rel} <- {repo}/{upstream_path}")
            else:
                print(f"[DRIFT]  {local_rel} != {repo}/{upstream_path}")
        else:
            print(f"[OK]     {local_rel} == {repo}/{upstream_path}")

    if drifted and not args.apply:
        print(f"{len(drifted)} mirrored file(s) drifted from upstream main", file=sys.stderr)
        return 1
    print(f"[PASS] {len(UPSTREAM_FILES)}/{len(UPSTREAM_FILES)} mirrored files checked ({len(drifted)} updated)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
