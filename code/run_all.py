#!/usr/bin/env python3
"""Master verification runner for tilted-dirac-2d-lifshitz-limit-counting-operator.
Runs inside the standard 'math' venv (numpy + sympy + mpmath, no scipy) and ends with ALL PASS.
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    script = HERE / "verify.py"
    proc = subprocess.run([sys.executable, "-B", str(script)], check=False)
    if proc.returncode != 0:
        sys.exit(proc.returncode)


if __name__ == "__main__":
    main()
