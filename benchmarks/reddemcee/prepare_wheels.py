#!/usr/bin/env python3
"""Download dependency wheels for offline installation on another machine."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def main() -> int:
    root = Path(__file__).resolve().parent
    req = root / "requirements_local.txt"
    if not req.exists():
        req = root / "requirements.txt"
    wheels = root / "wheels"

    parser = argparse.ArgumentParser(description="Prepare ./wheels for offline install.")
    parser.add_argument(
        "--only-binary",
        action="store_true",
        help="Require binary wheels only. Fails if a package has no wheel for this platform.",
    )
    args = parser.parse_args()

    if not req.exists():
        print(f"Missing requirements file: {req}", file=sys.stderr)
        return 1

    wheels.mkdir(exist_ok=True)
    cmd = [sys.executable, "-m", "pip", "download", "-r", str(req), "-d", str(wheels)]
    if args.only_binary:
        cmd += ["--only-binary", ":all:"]

    print("Running:", " ".join(cmd))
    rc = subprocess.call(cmd)
    if rc != 0:
        return rc

    print("\nWheel download finished:")
    print(f"    {wheels}")
    print("\nreddemcee and fast_kepler are installed from ./vendor, not from wheels.")
    print("Copy this whole folder to the new computer, then run:")
    print("    python3 install.py --offline")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
