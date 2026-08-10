"""Deeper stored-data analysis for the surf-chem paper.

Run via the driver in the parent directory:

    ~/miniforge/envs/ct-dev/bin/python deeper_analysis.py all
"""
import matplotlib

try:
    matplotlib.use("Agg")
except Exception:
    pass
