import time
import os
import pandas as pd
import statistics

from needleman_wunsch import needleman_wunsch
from smith_waterman import smith_waterman
from gotoh import gotoh
from banded_needleman_wunsch import banded_needleman_wunsch
from blast_style import blast_style

def benchmark_pairwise(runs=5):
    results_dir = "results"
    os.makedirs(results_dir, exist_ok=True)

    test_cases = [
        ("GAATTCGGATCA", "GGATTCGAATCA", "Short (~12)"),
        ("AGCTAGCTAGCTAGCTAGCTAGCT", "AGCTAGCTAGCTAGCTAGCTAGCT", "Medium (24)"),
        ("ATGC" * 100, "ATGC" * 98 + "ATGGATGC" + "ATGC" * 1, "Long (400)"),
    ]

    results = []
    print(" Starting Benchmark Pairwise Alignment (multiple iterations)...\n")
    for seq1, seq2, pair_name in test_cases:
        print(f"Testing: {pair_name} (Length: {len(seq1)} / {len(seq2)})")

        methods = [
            ("Needleman-Wunsch", lambda s1=seq1, s2=seq2: needleman_wunsch(s1, s2, 2, -1, -2)),
            ("Smith-Waterman",   lambda s1=seq1, s2=seq2: smith_waterman(s1, s2, 2, -1, -1)),
            ("Gotoh (Affine)",   lambda s1=seq1, s2=seq2: gotoh(s1, s2, 2, -1, -5, -1)),
            ("Banded NW",        lambda s1=seq1, s2=seq2: banded_needleman_wunsch(s1, s2, 2, -1, -2, band_width=20)),
            ("BLAST-style",      lambda s1=seq1, s2=seq2: blast_style(s1, s2, k=5, threshold=2)),
        ]

        for method_name, func in methods:
            times = []
            scores = []
            for _ in range(runs):
                start = time.time()
                result = func()
                elapsed = time.time() - start
                times.append(elapsed)
                if method_name != "BLAST-style":
                    score = result[2] if isinstance(result, tuple) else 0
                    scores.append(score)

            avg_time = statistics.mean(times)
            avg_score = statistics.mean(scores) if scores else "N/A"

            results.append({
                "Method": method_name,
                "Pair": pair_name,
                "Length": len(seq1),
                "Avg Time (s)": round(avg_time, 5),
                "Avg Score": round(avg_score, 1) if isinstance(avg_score, float) else avg_score
            })

    df = pd.DataFrame(results)
    df.to_csv(os.path.join(results_dir, "pairwise_benchmark_final.csv"), index=False)

    print("\n Benchmark completed!")
    print(df.to_string(index=False))

if __name__ == "__main__":
    benchmark_pairwise(runs=10)   # 10 تكرارات لدقة أفضل