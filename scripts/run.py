#!/usr/bin/env python3
"""Run one deck and show the solver's own progression lines as they come.

    python3 scripts/run.py parameters/cyst12.xml

The build directory is taken as build/ next to this repository unless --build says
otherwise. The solver prints its progression itself, so this script only streams it and
reports the wall time and the last line of the statistics table.
"""

import argparse
import os
import subprocess
import sys
import time

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

parser = argparse.ArgumentParser()
parser.add_argument("deck", help="path of the parameter file")
parser.add_argument("--build", default=os.path.join(root, "build"), help="directory holding the binary")
args = parser.parse_args()

binary = os.path.join(args.build, "simucell2d")
if not os.path.exists(binary):
    sys.exit("no binary at %s, build it first" % binary)

deck = os.path.abspath(args.deck)
start = time.time()
proc = subprocess.Popen([binary, deck], cwd=args.build, stdout=subprocess.PIPE,
                        stderr=subprocess.STDOUT, text=True, bufsize=1)
out_folder = None
for raw in proc.stdout:
    line = raw.rstrip()
    print(line, flush=True)
proc.wait()
elapsed = time.time() - start
print("wall time %.1f s, exit code %d" % (elapsed, proc.returncode))

# Find the output folder from the deck and print the last line of the statistics table
with open(deck) as f:
    text = f.read()
tag = "<output_mesh_folder_path>"
if tag in text:
    folder = text.split(tag)[1].split("</output_mesh_folder_path>")[0].strip()
    stats = os.path.join(args.build, folder, "simulation_statistics.csv")
    if os.path.exists(stats):
        with open(stats) as f:
            rows = f.read().strip().split("\n")
        if len(rows) > 1:
            print("last statistics line")
            print(rows[0])
            print(rows[-1])

sys.exit(proc.returncode)
