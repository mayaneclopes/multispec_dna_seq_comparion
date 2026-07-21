from Bio import SeqIO
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

fasta_file = "sequences.fasta" 

print("========== STEPS 1 AND 2: READING FASTA FILE ==========\n")

try:
    for record in SeqIO.parse(fasta_file, "fasta"):
        print(f"ID: {record.id}")
        print(f"Description: {record.description}")
        print(f"Sequence: {record.seq[:30]}... (total size: {len(record.seq)})")
        print("-" * 40)
except FileNotFoundError:
    print(f"Error: {fasta_file} not found.")