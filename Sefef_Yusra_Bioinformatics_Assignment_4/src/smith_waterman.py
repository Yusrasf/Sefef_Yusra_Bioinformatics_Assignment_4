import numpy as np

def smith_waterman(seq1, seq2, match_score=2, mismatch_score=-1, gap_penalty=-1):
    """
    Smith-Waterman Algorithm - Local Alignment
    Returns: aligned_seq1, aligned_seq2, best_score
    """
    n = len(seq1)
    m = len(seq2)

    dp = np.zeros((n + 1, m + 1))
    traceback = np.zeros((n + 1, m + 1), dtype=int)  # 0: stop, 1: diag, 2: up, 3: left

    max_score = 0
    max_pos = (0, 0)

    # Fill DP matrix
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            score_diag = dp[i-1, j-1] + (match_score if seq1[i-1] == seq2[j-1] else mismatch_score)
            score_up   = dp[i-1, j] + gap_penalty
            score_left = dp[i, j-1] + gap_penalty

            dp[i, j] = max(0, score_diag, score_up, score_left)

            if dp[i, j] == 0:
                traceback[i, j] = 0
            elif dp[i, j] == score_diag:
                traceback[i, j] = 1
            elif dp[i, j] == score_up:
                traceback[i, j] = 2
            else:
                traceback[i, j] = 3

            if dp[i, j] > max_score:
                max_score = dp[i, j]
                max_pos = (i, j)

    # Traceback
    align1 = []
    align2 = []
    i, j = max_pos

    while i > 0 and j > 0 and dp[i, j] != 0:
        if traceback[i, j] == 1:        # diagonal
            align1.append(seq1[i-1])
            align2.append(seq2[j-1])
            i -= 1
            j -= 1
        elif traceback[i, j] == 2:      # up → gap in seq2
            align1.append(seq1[i-1])
            align2.append('-')
            i -= 1
        else:                           # left → gap in seq1
            align1.append('-')
            align2.append(seq2[j-1])
            j -= 1

    aligned1 = ''.join(reversed(align1))
    aligned2 = ''.join(reversed(align2))

    return aligned1, aligned2, max_score


def print_alignment(seq1, seq2, aligned1, aligned2, score, title="Smith-Waterman Local Alignment"):
    print(f"\n=== {title} ===")
    print(f"Best Score: {score}\n")
    print("Seq1: " + aligned1)
    print("      " + "".join("|" if a == b else " " for a, b in zip(aligned1, aligned2)))
    print("Seq2: " + aligned2)
    print("-" * 60)


# ====================== test ======================
if __name__ == "__main__":
    print("=== Smith-Waterman Tests ===\n")

    # Test 1
    seq1 = "GCATGCU"
    seq2 = "GATTACA"
    a1, a2, sc = smith_waterman(seq1, seq2)
    print_alignment(seq1, seq2, a1, a2, sc)

    # Test 2 - Short example
    seq3 = "GAATTC"
    seq4 = "GGATCA"
    a3, a4, sc3 = smith_waterman(seq3, seq4)
    print_alignment(seq3, seq4, a3, a4, sc3, "Smith-Waterman - GAATTC vs GGATCA")