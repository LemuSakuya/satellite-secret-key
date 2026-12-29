"""Replay the finite checks accompanying the revised rate interval."""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Enable assertions")


def run(relative, record=None):
    path = ROOT / relative
    print("Checking", relative, flush=True)
    data = subprocess.check_output([sys.executable, "-E", "-S", "-B", path.name],
                                   cwd=path.parent)
    if record is None:
        print(data.decode().rstrip())
    else:
        target = path.with_name(record)
        if target.read_bytes() != data:
            raise ValueError("Replay differs from " + str(target))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true",
                        help="also recompute both stages of the construction")
    parser.add_argument("--audit", action="store_true",
                        help="also run independent interval and projection checks")
    args = parser.parse_args()
    run("lower/quick.py")
    for name in ("root/sharp", "entropy/verify_nested", "mixture/projection",
                 "mixture/refine_projection", "entropy/verify_penalty",
                 "entropy/verify_physical_scales", "entropy/verify_delayed",
                 "entropy/verify_capped"):
        run(name + ".py", name.split("/")[-1] + ".txt")
    if args.audit:
        run("audit/check_sharp.py", "sharp_independent.txt")
        run("audit/check_projection.py", "projection_independent.txt")
    if args.full:
        run("lower/verify.py", "verified.txt")
    print("Requested revision checks passed.")


if __name__ == "__main__":
    main()
