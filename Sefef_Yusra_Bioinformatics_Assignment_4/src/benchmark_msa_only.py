
import time
import os
import pandas as pd
import sys
sys.path.append('/home/ubuntu/sequence_alignment_project/src')
from progressive_alignment import progressive_alignment
from iterative_refinement import iterative_refinement

def read_fasta(filename):
    with open(filename, 'r') as f:
        lines = f.readlines()
        sequence = "".join([line.strip() for line in lines if not line.startswith(">")])
    return sequence

def benchmark_msa():
    data_dir = "/home/ubuntu/sequence_alignment_project/data"
    results_dir = "/home/ubuntu/sequence_alignment_project/results"
    os.makedirs(results_dir, exist_ok=True)

    # Test-Set: Globins
    globins = ["P69905", "P68871", "P02144"]
    sequences = [read_fasta(os.path.join(data_dir, f"{acc}.fasta")) for acc in globins]

    results = []

    print("Starting Progressive Alignment...")
    start = time.time()
    progressive_alignment(sequences)
    end = time.time()
    results.append({"Method": "Progressive", "Time": end - start})
    print(f"Progressive Alignment took {end - start:.2f}s")

    print("Starting Iterative Refinement...")
    start = time.time()
    iterative_refinement(sequences, iterations=2) # Reduzierte Iterationen für Geschwindigkeit
    end = time.time()
    results.append({"Method": "Iterative", "Time": end - start})
    print(f"Iterative Refinement took {end - start:.2f}s")

    df = pd.DataFrame(results)
    df.to_csv(os.path.join(results_dir, "msa_benchmark.csv"), index=False)
    print("MSA benchmark completed.")

if __name__ == '__main__':
    benchmark_msa()
