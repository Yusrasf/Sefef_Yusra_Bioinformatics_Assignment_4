import matplotlib.pyplot as plt
import numpy as np

# Data from the latest benchmark
lengths = [12, 24, 400]

# Execution times (in seconds)
nw_times     = [0.00025, 0.00070, 0.10988]
sw_times     = [0.00032, 0.00079, 0.18880]
gotoh_times  = [0.00061, 0.00140, 0.40678]
banded_times = [0.00020, 0.00060, 0.20244]
blast_times  = [0.00000, 0.00020, 1.33353]

plt.figure(figsize=(10, 6))

plt.plot(lengths, nw_times,     marker='o', label='Needleman-Wunsch', color='blue')
plt.plot(lengths, sw_times,     marker='o', label='Smith-Waterman', color='orange')
plt.plot(lengths, gotoh_times,  marker='o', label='Gotoh (Affine)', color='green')
plt.plot(lengths, banded_times, marker='o', label='Banded NW', color='red')
plt.plot(lengths, blast_times,  marker='o', label='BLAST-style', color='purple')

plt.xlabel('Sequence Length (characters)', fontsize=12)
plt.ylabel('Average Runtime (seconds)', fontsize=12)
plt.title('Figure 1: Runtime comparison of pairwise alignment algorithms', fontsize=14)
plt.legend()
plt.grid(True, linestyle='--', alpha=0.7)

# Make the Y-axis logarithmic (since the difference is large)
plt.yscale('log')

plt.tight_layout()
plt.savefig('results/figure1_runtime_comparison.png', dpi=300, bbox_inches='tight')
plt.show()

print("✅ تم حفظ الشكل بنجاح: results/figure1_runtime_comparison.png")