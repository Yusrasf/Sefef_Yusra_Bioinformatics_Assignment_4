import numpy as np
from needleman_wunsch import needleman_wunsch


def _needleman_wunsch_score_only(seq1, seq2, match=2, mismatch=-1, gap=-2):

    _, _, score = needleman_wunsch(seq1, seq2, match, mismatch, gap)
    return score


def print_msa(msa, title="Progressive Alignment Result"):

    print(f"\n=== {title} ===")
    print(f"Number of sequences: {len(msa)}")
    print(f"Alignment length: {len(msa[0]) if msa else 0}\n")
    for i, seq in enumerate(msa):
        print(f"Seq {i + 1}: {seq}")
    print("-" * 80)


def progressive_alignment(sequences, match=2, mismatch=-1, gap=-2):

    if not sequences:
        return []
    if len(sequences) == 1:
        return [sequences[0]]

    num_seq = len(sequences)

    similarity_matrix = np.zeros((num_seq, num_seq))
    for i in range(num_seq):
        for j in range(i + 1, num_seq):
            score = _needleman_wunsch_score_only(sequences[i], sequences[j], match, mismatch, gap)
            similarity_matrix[i, j] = score
            similarity_matrix[j, i] = score

    current_profiles = [[seq] for seq in sequences]

    while len(current_profiles) > 1:

        max_score = -np.inf
        best_i, best_j = 0, 1

        for i in range(len(current_profiles)):
            for j in range(i + 1, len(current_profiles)):
                rep1 = current_profiles[i][0]
                rep2 = current_profiles[j][0]
                score = _needleman_wunsch_score_only(rep1, rep2, match, mismatch, gap)

                if score > max_score:
                    max_score = score
                    best_i, best_j = i, j


        profile1 = current_profiles[best_i]
        profile2 = current_profiles[best_j]

        aligned_profile1, aligned_profile2 = align_two_profiles(profile1, profile2, match, mismatch, gap)


        if best_j > best_i:
            del current_profiles[best_j]
            del current_profiles[best_i]
        else:
            del current_profiles[best_i]
            del current_profiles[best_j]

        current_profiles.append(aligned_profile1 + aligned_profile2)

    return current_profiles[0]


def align_two_profiles(profile1, profile2, match=2, mismatch=-1, gap=-2):
    rep1 = profile1[0]
    rep2 = profile2[0]

    aligned_rep1, aligned_rep2, _ = needleman_wunsch(rep1, rep2, match, mismatch, gap)

    new_profile1 = apply_gaps_to_profile(profile1, aligned_rep1)
    new_profile2 = apply_gaps_to_profile(profile2, aligned_rep2)

    return new_profile1, new_profile2


def apply_gaps_to_profile(profile, aligned_rep):
    new_profile = []
    for seq in profile:
        new_seq = []
        seq_idx = 0
        for char in aligned_rep:
            if char == '-':
                new_seq.append('-')
            else:
                new_seq.append(seq[seq_idx] if seq_idx < len(seq) else '-')
                seq_idx += 1
        new_profile.append(''.join(new_seq))
    return new_profile


# ====================== test ======================
if __name__ == "__main__":
    print("=== Progressive Alignment Test ===\n")

    test_seqs = [
        "ATGCATGCATGC",
        "ATGCGTGCATGC",
        "ATGCATGGATGC",
        "ATGCTTGCATGC"
    ]

    msa = progressive_alignment(test_seqs)
    print_msa(msa, "Improved Progressive Alignment")