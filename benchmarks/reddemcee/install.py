#!/usr/bin/env python3
"""Install dependencies for the 51Peg reddemcee package."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def run(cmd: list[str]) -> int:
    print("Running:", " ".join(cmd))
    return subprocess.call(cmd)


def main() -> int:
    root = Path(__file__).resolve().parent
    req = root / "requirements_linux.txt"
    if not req.exists():
        req = root / "requirements.txt"
    wheels = root / "wheels"
    vendor = root / "vendor"
    local_packages = [
        vendor / "fast_kepler-0.5.1",
        vendor / "reddemcee-main",
    ]

    parser = argparse.ArgumentParser(description="Install dependencies for this package.")
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Install third-party dependencies only from ./wheels.",
    )
    args = parser.parse_args()

    if not req.exists():
        print(f"Missing requirements file: {req}", file=sys.stderr)
        return 1

    dep_cmd = [sys.executable, "-m", "pip", "install"]
    if args.offline:
        if not wheels.exists():
            print(f"Offline mode requested but wheels folder is missing: {wheels}", file=sys.stderr)
            return 1
        dep_cmd += ["--no-index", "--find-links", str(wheels)]
    dep_cmd += ["-r", str(req)]

    rc = run(dep_cmd)
    if rc != 0:
        return rc


    for package_dir in local_packages:
        if not package_dir.exists():
            print(f"Missing local package source: {package_dir}", file=sys.stderr)
            return 1
        local_cmd = [
            sys.executable,
            "-m",
            "pip",
            "install",
            "--no-deps",
            "--no-build-isolation",
            str(package_dir),
        ]
        rc = run(local_cmd)
        if rc != 0:
            return rc

    print("\nInstall finished. Run:")
    print("    python3 rv/run_51peg_cmatch_8x50.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
