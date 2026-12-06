#!/usr/bin/env python3
"""Keeps the code examples of readme.md and this folder in step.

In readme.md every example is a code block preceded by a marker comment
naming its file, optionally followed by a plain block with its output:

    <!-- examples/example.c -->
    ```c
    ...the code...
    ```

    ```
    $ cc ...           (lines starting with "$ " are commands, not output)
    ...the output...
    ```

1. Every marked code block must be identical to its file in this folder,
   and every example file (.c, .cpp, .py, .m; check_* excluded) must be
   shown in readme.md.
2. An output block must match what the example prints, if a runner for it
   is given. Numbers are compared with a small tolerance, so a residual of
   2e-16 instead of 0 on another compiler or CPU does not count as a
   difference.

Usage: python3 check.py [--run FILE=PROGRAM ...] [--python]

  --run example.c=./build/example_c   run this program for examples/example.c
                                      (make check passes all C/C++ examples)
  --python                            run the .py examples with this
                                      interpreter (needs cl1norm installed)

Without runners only the code is compared.
"""

import argparse
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
README = os.path.join(HERE, "..", "readme.md")
EXTENSIONS = (".c", ".cpp", ".py", ".m")
TOL = 1e-9

BLOCK = re.compile(
    r"^<!-- examples/([\w.]+) -->\n"      # marker
    r"```\w*\n(.*?)^```\n"                # code block
    r"(?:\n```\n(.*?)^```\n)?",           # optional output block
    re.S | re.M)


def numbers_match(expected, actual):
    exp_tok, act_tok = expected.split(), actual.split()
    if len(exp_tok) != len(act_tok):
        return False
    for e, a in zip(exp_tok, act_tok):
        if e == a:
            continue
        try:
            if abs(float(e.strip("[],")) - float(a.strip("[],"))) > TOL:
                return False
        except ValueError:
            return False
    return True


def read(path):
    with open(path, encoding="utf-8", newline="") as f:
        return f.read().replace("\r\n", "\n")


def main():
    parser = argparse.ArgumentParser(
        description="Check the code examples of readme.md against examples/.")
    parser.add_argument("--run", action="append", default=[],
                        metavar="FILE=PROGRAM",
                        help="program that runs examples/FILE")
    parser.add_argument("--python", action="store_true",
                        help="run the .py examples (needs cl1norm installed)")
    args = parser.parse_args()
    runners = {}
    for item in args.run:
        name, _, program = item.partition("=")
        if not program:
            parser.error("--run needs FILE=PROGRAM, got %r" % item)
        runners[name] = [program]

    failed = False
    shown = set()
    checked = []
    for name, code, output in BLOCK.findall(read(README)):
        shown.add(name)
        path = os.path.join(HERE, name)
        if not os.path.exists(path):
            print("readme.md: examples/%s does not exist" % name)
            failed = True
            continue
        if code != read(path):
            print("readme.md: the code block differs from examples/%s" % name)
            failed = True

        cmd = runners.get(name)
        if cmd is None and args.python and name.endswith(".py"):
            cmd = [sys.executable, path]
        if cmd is None or not output:
            continue
        expected = "\n".join(line for line in output.splitlines()
                             if not line.startswith("$ "))
        run = subprocess.run(cmd, stdout=subprocess.PIPE,
                             universal_newlines=True)
        if run.returncode != 0 or not numbers_match(expected, run.stdout):
            print("readme.md: the output of examples/%s differs from %s "
                  "(exit code %d):\n--- readme\n%s\n--- program\n%s"
                  % (name, " ".join(cmd), run.returncode, expected,
                     run.stdout))
            failed = True
        checked.append(name)

    for name in sorted(os.listdir(HERE)):
        if (name.endswith(EXTENSIONS) and not name.startswith("check")
                and name not in shown):
            print("readme.md: examples/%s is not shown (no marker)" % name)
            failed = True
    for name in runners:
        if name not in checked:
            print("readme.md: no output block for examples/%s" % name)
            failed = True
    if args.python:
        for name in sorted(shown):
            if name.endswith(".py") and name not in checked:
                print("readme.md: no output block for examples/%s" % name)
                failed = True

    if failed:
        sys.exit(1)
    print("readme.md shows examples/%s%s"
          % (", ".join(sorted(shown)),
             "; output checked: " + ", ".join(checked) if checked else ""))


if __name__ == "__main__":
    main()
