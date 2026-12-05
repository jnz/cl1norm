#!/usr/bin/env python3
"""Keeps the "Examples" section of readme.md and this folder in step.

1. Every code block of the section (```c, ```cpp, ```python, ```matlab)
   must be identical to its file in this folder.
2. The output block after the C, the C++ and the Python example (the lines
   that do not start with "$ ") must match what the program prints. Numbers
   are compared with a small tolerance, so a residual of 2e-16 instead of 0
   on another compiler or CPU does not count as a difference.

Usage: python3 check.py [--c BIN] [--cpp BIN] [--python]

The output of an example is only checked if its runner is given: --c and
--cpp name the built programs (make check passes both), --python runs
example.py with this interpreter (needs the cl1norm package installed).
Without runners only the code blocks are compared.
"""

import argparse
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
README = os.path.join(HERE, "..", "readme.md")

# language tag of a code block -> file in this folder
SOURCES = {"c": "example.c", "cpp": "example_eigen.cpp",
           "python": "example.py", "matlab": "example.m"}

TOL = 1e-9


def examples_section(text):
    # the section ends at the next setext heading ("Name" + "----" line)
    m = re.search(r"^Examples\n-+\n(.*?)(?=^\S[^\n]*\n-+\n|\Z)", text, re.S | re.M)
    if not m:
        sys.exit("check.py: no 'Examples' section in readme.md")
    return m.group(1)


def code_blocks(section):
    """(language, content) of every fenced code block, in order."""
    return re.findall(r"^```(\w*)\n(.*?)^```\n", section, re.S | re.M)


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


def main():
    parser = argparse.ArgumentParser(
        description="Check the Examples section of readme.md against examples/.")
    parser.add_argument("--c", metavar="BIN", help="built C example")
    parser.add_argument("--cpp", metavar="BIN", help="built C++ example")
    parser.add_argument("--python", action="store_true",
                        help="run example.py (needs cl1norm installed)")
    args = parser.parse_args()
    runners = {}
    if args.c:
        runners["c"] = [args.c]
    if args.cpp:
        runners["cpp"] = [args.cpp]
    if args.python:
        runners["python"] = [sys.executable, os.path.join(HERE, "example.py")]

    with open(README, encoding="utf-8", newline="") as f:
        text = f.read().replace("\r\n", "\n")
    blocks = code_blocks(examples_section(text))

    failed = False
    seen = set()
    checked = []
    last_lang = None
    for lang, content in blocks:
        if lang in SOURCES:
            path = os.path.join(HERE, SOURCES[lang])
            with open(path, encoding="utf-8", newline="") as f:
                source = f.read().replace("\r\n", "\n")
            if content != source:
                print("readme.md: the ```%s block differs from examples/%s"
                      % (lang, SOURCES[lang]))
                failed = True
            seen.add(lang)
            last_lang = lang
        elif lang == "" and last_lang in ("c", "cpp", "python"):
            seen.add(last_lang + " output")
            if last_lang in runners:
                expected = "\n".join(line for line in content.splitlines()
                                     if not line.startswith("$ "))
                cmd = runners[last_lang]
                run = subprocess.run(cmd, stdout=subprocess.PIPE,
                                     universal_newlines=True)
                if run.returncode != 0 or not numbers_match(expected, run.stdout):
                    print("readme.md: the output after the ```%s block differs "
                          "from %s (exit code %d):\n--- readme\n%s\n"
                          "--- program\n%s"
                          % (last_lang, " ".join(cmd), run.returncode,
                             expected, run.stdout))
                    failed = True
                checked.append(last_lang)
            last_lang = None

    for want in list(SOURCES) + ["c output", "cpp output", "python output"]:
        if want not in seen:
            print("readme.md: no %s block in the Examples section" % want)
            failed = True

    if failed:
        sys.exit(1)
    print("readme.md examples match examples/%s"
          % (" and the output of: " + ", ".join(checked) if checked else ""))


if __name__ == "__main__":
    main()
