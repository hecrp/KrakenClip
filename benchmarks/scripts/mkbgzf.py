"""Compress a file to BGZF with Biopython, as bgzip would. Usage: mkbgzf.py IN OUT"""
import sys

from Bio import bgzf

with open(sys.argv[1], "rb") as source, bgzf.BgzfWriter(sys.argv[2], "wb") as target:
    while chunk := source.read(1 << 20):
        target.write(chunk)
