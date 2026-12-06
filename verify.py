"""Run every finite calculation accompanying the manuscript."""
from pathlib import Path
import subprocess
import sys


CHECKS = (
    "verify_seam.py",
    "verify_construction.py",
    "verify_six_cone.py",
    "verify_seven.py",
    "verify_octic_family.py",
    "verify_octic_upper.py",
    "verify_identities.py",
)


def main():
    if not __debug__:
        sys.exit("The checks use assertions. Run python verify.py with optimization disabled.")
    directory = Path(__file__).resolve().parent / "scripts"
    for filename in CHECKS:
        print(f"Running {filename}", flush=True)
        subprocess.run([sys.executable, str(directory / filename)], check=True)
    print(f"All {len(CHECKS)} verification scripts passed.")


if __name__ == "__main__":
    main()
