
import numpy as np

def needleman_wunsch(seq1, seq2, match_score=2, mismatch_score=-1, gap_penalty=-2):
    n = len(seq1)
    m = len(seq2)

    # Initialize the matrix
    dp = np.zeros((n + 1, m + 1))

    # Initialisiere die erste Zeile und Spalte
    for i in range(1, n + 1):
        dp[i, 0] = dp[i - 1, 0] + gap_penalty
    for j in range(1, m + 1):
        dp[0, j] = dp[0, j - 1] + gap_penalty

    # Fill the DP matrix
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            match = dp[i - 1, j - 1] + (match_score if seq1[i - 1] == seq2[j - 1] else mismatch_score)
            delete = dp[i - 1, j] + gap_penalty
            insert = dp[i, j - 1] + gap_penalty
            dp[i, j] = max(match, delete, insert)

    # Traceback to reconstruct the alignment
    aligned_seq1 = []
    aligned_seq2 = []
    i, j = n, m

    while i > 0 or j > 0:
        if i > 0 and j > 0 and dp[i, j] == dp[i - 1, j - 1] + (match_score if seq1[i - 1] == seq2[j - 1] else mismatch_score):
            aligned_seq1.append(seq1[i - 1])
            aligned_seq2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and dp[i, j] == dp[i - 1, j] + gap_penalty:
            aligned_seq1.append(seq1[i - 1])
            aligned_seq2.append('-')
            i -= 1
        else:
            aligned_seq1.append('-')
            aligned_seq2.append(seq2[j - 1])
            j -= 1

    return ''.join(aligned_seq1[::-1]), ''.join(aligned_seq2[::-1]), dp[n, m]

if __name__ == '__main__':
    seq1 = "GCATGCU"
    seq2 = "GATTACA"
    aligned_seq1, aligned_seq2, score = needleman_wunsch(seq1, seq2)
    print(f"Sequence 1: {aligned_seq1}")
    print(f"Sequence 2: {aligned_seq2}")
    print(f"Score: {score}")

    seq3 = "AGCT"
    seq4 = "AGCT"
    aligned_seq3, aligned_seq4, score3 = needleman_wunsch(seq3, seq4)
    print(f"\nSequence 1: {aligned_seq3}")
    print(f"Sequence 2: {aligned_seq4}")
    print(f"Score: {score3}")

    seq5 = "GAATTC"
    seq6 = "GGATCA"
    aligned_seq5, aligned_seq6, score5 = needleman_wunsch(seq5, seq6, match_score=1, mismatch_score=-1, gap_penalty=-1)
    print(f"\nSequence 1: {aligned_seq5}")
    print(f"Sequence 2: {aligned_seq6}")
    print(f"Score: {score5}")
