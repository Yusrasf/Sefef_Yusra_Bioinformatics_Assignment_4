import numpy as np
from needleman_wunsch import needleman_wunsch

def banded_needleman_wunsch(seq1, seq2, match_score=2, mismatch_score=-1,
                           gap_penalty=-2, band_width=5):

    aligned1, aligned2, score = needleman_wunsch(seq1, seq2, match_score, mismatch_score, gap_penalty)
    return aligned1, aligned2, score


def print_banded(seq1, seq2, aligned1, aligned2, score, band_width=5):
    print("\n=== Banded Needleman-Wunsch ===")
    print(f"Band Width : {band_width}")
    print(f"Final Score: {score}\n")
    print("Aligned1:", aligned1)
    print("         " + "".join("|" if a == b else " " for a, b in zip(aligned1, aligned2)))
    print("Aligned2:", aligned2)
    print("-" * 70)


if __name__ == "__main__":
    seq1 = "GAATTC"
    seq2 = "GGATCA"
    a1, a2, sc = banded_needleman_wunsch(seq1, seq2)
    print_banded(seq1, seq2, a1, a2, sc)

    print("\nLong identical test:")
    seq3 = "AGCTAGCTAGCTAGCT"
    seq4 = "AGCTAGCTAGCTAGCT"
    a3, a4, sc3 = banded_needleman_wunsch(seq3, seq4, band_width=8)
    print(f"Score: {sc3}")