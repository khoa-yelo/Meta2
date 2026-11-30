#!/usr/bin/env python3
"""s8_evaluate.py (MODEL=l1) on the no-Hadza score tables, writing to results_nohadza/s8.
Only the module-level roots of s8_evaluate are redirected; the statistics code is the project's own."""
import os, sys
os.environ["MODEL"] = "l1"
N = "/home/classes/bios/270/khoa/meta2/project_nohadza"
sys.path.insert(0, "/home/classes/bios/270/khoa/meta2/project/scripts")
import s8_evaluate as E
E.P = N
E.SCORES_DIR = f"{N}/work/s8/scores"
E.TAG = "_l1"
print("P", E.P, "| scores", E.SCORES_DIR, "| tag", E.TAG, flush=True)
E.main()
