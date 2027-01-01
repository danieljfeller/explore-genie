#!/usr/bin/env python3
"""Build the student and solution notebooks from the scripts in solutions/.

solutions/NN_name.py is the single source of truth, written in jupytext "percent" format.
Cells tagged  # %% tags=["solution"]  are answers:
  * markdown answer cells are removed from the student version;
  * code answer cells keep the lines up to "# --- your code from here" and replace the
    rest with "# YOUR CODE HERE"; a code answer cell without that marker is removed.

    python build_notebooks.py            # write exercises/*.ipynb and executed solutions/*.ipynb
    python build_notebooks.py --no-exec  # skip execution (faster)
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOL, EXE = HERE / "solutions", HERE / "exercises"
MARK = "# --- your code from here"
KERNEL = '{"kernelspec": {"name": "python3", "display_name": "Python 3 (ipykernel)", "language": "python"}}'
HEADER = re.compile(r"^# %%(?P<rest>.*)$")


def split_cells(text: str) -> list[tuple[str, list[str]]]:
    cells, header, body = [], None, []
    for line in text.splitlines():
        if HEADER.match(line):
            if header is not None:
                cells.append((header, body))
            header, body = line, []
        else:
            body.append(line)
    if header is not None:
        cells.append((header, body))
    return cells


def student_version(text: str) -> str:
    out = []
    for header, body in split_cells(text):
        is_solution = 'tags=["solution"]' in header
        is_markdown = "[markdown]" in header
        if not is_solution:
            out.append(header)
            out.extend(body)
            continue
        if is_markdown:
            continue
        if not any(l.strip() == MARK for l in body):
            continue
        keep = []
        for l in body:
            keep.append(l)
            if l.strip() == MARK:
                break
        keep.append("# YOUR CODE HERE")
        keep.append("")
        out.append(header.replace(' tags=["solution"]', ""))
        out.extend(keep)
    return "\n".join(out).rstrip() + "\n"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-exec", action="store_true")
    ap.add_argument("--only", nargs="*", help="prefixes to build, e.g. 03 07")
    a = ap.parse_args()
    EXE.mkdir(exist_ok=True)
    scripts = sorted(SOL.glob("[0-9][0-9]_*.py"))
    if a.only:
        scripts = [s for s in scripts if s.name[:2] in a.only]
    for script in scripts:
        text = script.read_text()
        stu = EXE / script.name
        stu.write_text(student_version(text))
        subprocess.run([sys.executable, "-m", "jupytext", "--quiet", "--to", "ipynb", "--update-metadata", KERNEL, str(stu)], check=True)
        stu.unlink()  # students get the notebook only
        subprocess.run([sys.executable, "-m", "jupytext", "--quiet", "--to", "ipynb",
                        "--update-metadata", KERNEL, str(script)], check=True)
        if not a.no_exec:
            print("executing", script.name)
            subprocess.run([sys.executable, "-m", "nbconvert", "--log-level=ERROR", "--to", "notebook", "--execute", "--inplace",
                            "--ExecutePreprocessor.kernel_name=python3", "--ExecutePreprocessor.timeout=1200",
                            str(script.with_suffix(".ipynb"))], check=True, cwd=SOL)
    print("done")


if __name__ == "__main__":
    main()
