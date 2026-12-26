#!/usr/bin/env python3
"""Prints the counts per path of data/counts_np*_nt*.csv: show_counts.py [FILE ...]"""
import csv
import glob
import os
import sys

from run_search_campaign import DATA

files = sys.argv[1:] or sorted(glob.glob(os.path.join(DATA, "counts_np*_nt*.csv")))
print("| Problem | Search | Ranks x threads | Paths | Crossings per path | Bound tests per path "
      "| Triangle tests per path | Candidate triangles | Search time (s) |")
print("|---|---|---|---|---|---|---|---|---|")
for path in files:
    for row in csv.DictReader(open(path)):
        paths = float(row["Paths"])
        print(f"| {row['problem']} | `{row['config']}` | {row['ranks']} x {row['threads']} | "
              f"{int(paths):,} | {float(row['Crossings']) / paths:.2f} | "
              f"{float(row['Box tests']) / paths:.1f} | "
              f"{float(row['Triangle tests']) / paths:.1f} | "
              f"{int(row['Candidate triangles']):,} | {float(row['Search time (s)']):.2f} |")
