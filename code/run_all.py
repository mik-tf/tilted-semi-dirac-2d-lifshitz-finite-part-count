"""Replay all verification certificates for tilted-semi-dirac-2d-lifshitz-finite-part-count."""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

def main():
    print("Running verify.py...")
    r1 = subprocess.run([sys.executable, "-B", str(HERE / "verify.py")], check=False)
    if r1.returncode != 0:
        return r1.returncode
    print("\nRunning run_c99.sh...")
    r2 = subprocess.run(["bash", str(HERE / "run_c99.sh")], check=False)
    if r2.returncode != 0:
        return r2.returncode
    print("\nALL PASS")
    return 0

if __name__ == "__main__":
    sys.exit(main())
