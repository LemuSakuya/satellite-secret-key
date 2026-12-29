"""Verify both stages from scratch without consulting saved prices."""

import argparse
from pathlib import Path
import subprocess
import sys

import refine

if not __debug__:
    raise RuntimeError("Assertions required")


def verify(workers):
    root = Path(__file__).resolve().parent
    cmd = [sys.executable, "-E", "-S", "-B", "-u", "fourfold.py", "--workers", str(workers)]
    print("Stage 1. Crossed lower trees and mixed allocation", flush=True)
    lines = []
    with subprocess.Popen(cmd, cwd=root, stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            lines.append(line)
            print(line, end="", flush=True)
        status = proc.wait()
        if status:
            raise subprocess.CalledProcessError(status, cmd)
    print("Stage 2. Conversion, pure O octet and same-type peers", flush=True)
    return refine.solve("".join(lines), workers)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=(1, 2), default=2)
    verify(parser.parse_args().workers)
