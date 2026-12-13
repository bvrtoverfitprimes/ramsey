import argparse
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"

JOBS = [
    ("check_profile_certificate", ["check_profile_certificate.py"]),
    ("check_small_recursive", ["check_small_recursive.py"]),
    ("check_budget_interval", ["check_budget_interval.py"]),
    ("audit_budget_interval_original", ["audit_budget_interval.py", "original"]),
    ("audit_budget_interval_joined", ["audit_budget_interval.py", "joined"]),
    ("audit_budget_interval_nine", ["audit_budget_interval.py", "nine"]),
    ("check_clique_bridge", ["check_clique_bridge.py"]),
    ("check_recursive_profiles", ["check_recursive_profiles.py", "47"]),
    ("audit_recursive_profiles", ["audit_recursive_profiles.py", "47"]),
]
LONG = {"check_recursive_profiles", "audit_recursive_profiles"}


def main():
    parser = argparse.ArgumentParser(description="Run the exact rational checks.")
    parser.add_argument("mode", nargs="?", choices=("full", "quick"), default="full")
    mode = parser.parse_args().mode
    OUT.mkdir(exist_ok=True)
    failed = False
    for name, args in JOBS:
        if mode == "quick" and name in LONG:
            continue
        start = time.monotonic()
        result = subprocess.run(
            [sys.executable, *args], cwd=HERE, capture_output=True, text=True
        )
        output = OUT / f"{name}.txt"
        output.write_text(result.stdout + result.stderr, encoding="utf-8")
        failed |= result.returncode != 0
        print(f"{name}: exit {result.returncode}, {time.monotonic() - start:.1f} s", flush=True)
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
