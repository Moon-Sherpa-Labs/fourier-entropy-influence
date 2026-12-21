"""Replay the standard-library checks. Pass --numpy for additional diagnostics."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def run(where, filename):
    subprocess.run([sys.executable, "-B", "-W", "error", filename],
                   cwd=where, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--numpy', action='store_true')
    args = parser.parse_args()
    print("160-bit interval verification", flush=True)
    run(ROOT, "verify.py")
    print("192-bit interval verification", flush=True)
    with TemporaryDirectory() as path:
        work = Path(path)
        text = (ROOT / "bounds.py").read_text(encoding='utf-8')
        if text.count("BITS = 160") != 1:
            raise ValueError("precision line changed")
        (work / "bounds.py").write_text(text.replace("BITS = 160", "BITS = 192"),
                                        encoding='utf-8')
        (work / "verify.py").write_bytes((ROOT / "verify.py").read_bytes())
        run(work, "verify.py")
    print("Rounding diagnostic", flush=True)
    run(ROOT, "test_approximation.py")
    if args.numpy:
        print("NumPy and decimal diagnostics", flush=True)
        run(ROOT, "check.py")


if __name__ == "__main__":
    main()
