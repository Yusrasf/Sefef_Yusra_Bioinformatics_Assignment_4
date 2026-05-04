
import numpy as np

class ProfileHMM:
    def __init__(self, match_states, insert_states, delete_states, transitions, emissions):
        self.match_states = match_states
        self.insert_states = insert_states
        self.delete_states = delete_states
        self.transitions = transitions # Dictionary: (from_state, to_state) -> probability
        self.emissions = emissions   # Dictionary: (state, character) -> probability

    def viterbi(self, sequence):
        """
Implements the Viterbi algorithm for aligning a sequence to a profile HMM.
"""
        L = len(sequence)
        N = len(self.match_states) # Anzahl der Match-Zustände (entspricht der Länge des Profils)

        # Initialize Viterbi matrices for Match, Insert, Delete states
        # dp_M[k][i]: highest score for aligning the first i characters of the sequence
        # to the k-th match state of the HMM.
        dp_M = np.full((N + 1, L + 1), -np.inf) # N+1 für Start/Ende, L+1 für 0-basierte Sequenz
        dp_I = np.full((N + 1, L + 1), -np.inf)
        dp_D = np.full((N + 1, L + 1), -np.inf)

        # Initialize traceback matrices (optional, for reconstructing the alignment)
        tb_M = np.zeros((N + 1, L + 1), dtype=int)
        tb_I = np.zeros((N + 1, L + 1), dtype=int)
        tb_D = np.zeros((N + 1, L + 1), dtype=int)

        # Start state (assuming we start before the first match state)
        # The probability of transitioning to the first match state
        # or to the first insert/delete state.
        # For simplicity, we assume we start at M0 and can transition to M1, I1, or D1.
        # Alternatively, we could have an explicit start state S.
        # Here we simplify and set dp_M[0,0] = 0 (log-probability)
        dp_M[0, 0] = 0.0 # Log-probability of 1.0

        # Fülle die DP-Matrizen
        for i in range(1, L + 1):
            for k in range(1, N + 1):
                char = sequence[i - 1]

                # Emission probability for the current character in match state k
                emit_M = self.emissions.get((self.match_states[k-1], char), -np.inf) # Log-probability
                # Emission probability for the current character in insert state k
                emit_I = self.emissions.get((self.insert_states[k-1], char), -np.inf) # Log-probability



                from_M_prev = dp_M[k - 1, i - 1] + self.transitions.get((self.match_states[k-2] if k > 1 else 'S', self.match_states[k-1]), -np.inf) if k > 0 else -np.inf
                from_I_prev = dp_I[k - 1, i - 1] + self.transitions.get((self.insert_states[k-2] if k > 1 else 'S', self.match_states[k-1]), -np.inf) if k > 0 else -np.inf
                from_D_prev = dp_D[k - 1, i - 1] + self.transitions.get((self.delete_states[k-2] if k > 1 else 'S', self.match_states[k-1]), -np.inf) if k > 0 else -np.inf

                # Find the maximum path to M_k
                max_prev_M = max(from_M_prev, from_I_prev, from_D_prev)
                dp_M[k, i] = max_prev_M + emit_M


                from_M_curr = dp_M[k, i - 1] + self.transitions.get((self.match_states[k-1], self.insert_states[k-1]), -np.inf)
                from_I_curr = dp_I[k, i - 1] + self.transitions.get((self.insert_states[k-1], self.insert_states[k-1]), -np.inf)
                from_D_curr = dp_D[k, i - 1] + self.transitions.get((self.delete_states[k-1], self.insert_states[k-1]), -np.inf)


                max_prev_I = max(from_M_curr, from_I_curr, from_D_curr)
                dp_I[k, i] = max_prev_I + emit_I


                from_M_prev_D = dp_M[k - 1, i] + self.transitions.get((self.match_states[k-2] if k > 1 else 'S', self.delete_states[k-1]), -np.inf) if k > 0 else -np.inf
                from_I_prev_D = dp_I[k - 1, i] + self.transitions.get((self.insert_states[k-2] if k > 1 else 'S', self.delete_states[k-1]), -np.inf) if k > 0 else -np.inf
                from_D_prev_D = dp_D[k - 1, i] + self.transitions.get((self.delete_states[k-2] if k > 1 else 'S', self.delete_states[k-1]), -np.inf) if k > 0 else -np.inf


                max_prev_D = max(from_M_prev_D, from_I_prev_D, from_D_prev_D)
                dp_D[k, i] = max_prev_D


        max_score_M = dp_M[N, L]
        max_score_I = dp_I[N, L]
        max_score_D = dp_D[N, L]

        final_score = max(max_score_M, max_score_I, max_score_D)



        return final_score


if __name__ == '__main__':
    # Example of a simple profile HMM
    # Assume we have a profile with 3 match states
    # M1, M2, M3
    # I1, I2, I3
    # D1, D2, D3

    # States
    match_states = ["M1", "M2", "M3"]
    insert_states = ["I1", "I2", "I3"]
    delete_states = ["D1", "D2", "D3"]


    transitions = {
        # from Start zu M1, I1, D1
        ("S", "M1"): np.log(0.8),
        ("S", "I1"): np.log(0.1),
        ("S", "D1"): np.log(0.1),

        # from M_k zu M_{k+1}, I_k, D_{k+1}
        ("M1", "M2"): np.log(0.7),
        ("M1", "I1"): np.log(0.2),
        ("M1", "D2"): np.log(0.1),

        ("M2", "M3"): np.log(0.7),
        ("M2", "I2"): np.log(0.2),
        ("M2", "D3"): np.log(0.1),

        # from I_k zu M_{k+1}, I_k, D_{k+1}
        ("I1", "M2"): np.log(0.5),
        ("I1", "I1"): np.log(0.4),
        ("I1", "D2"): np.log(0.1),

        ("I2", "M3"): np.log(0.5),
        ("I2", "I2"): np.log(0.4),
        ("I2", "D3"): np.log(0.1),

        # from D_k zu M_{k+1}, I_k, D_{k+1}
        ("D1", "M2"): np.log(0.6),
        ("D1", "I1"): np.log(0.1),
        ("D1", "D2"): np.log(0.3),

        ("D2", "M3"): np.log(0.6),
        ("D2", "I2"): np.log(0.1),
        ("D2", "D3"): np.log(0.3),
    }

    # Emission probabilities (log-probabilities)
    # Example values; must be learned from an alignment
    emissions = {
        ("M1", "A"): np.log(0.4), ("M1", "C"): np.log(0.3), ("M1", "G"): np.log(0.2), ("M1", "T"): np.log(0.1),
        ("M2", "A"): np.log(0.1), ("M2", "C"): np.log(0.2), ("M2", "G"): np.log(0.4), ("M2", "T"): np.log(0.3),
        ("M3", "A"): np.log(0.2), ("M3", "C"): np.log(0.1), ("M3", "G"): np.log(0.3), ("M3", "T"): np.log(0.4),

        ("I1", "A"): np.log(0.25), ("I1", "C"): np.log(0.25), ("I1", "G"): np.log(0.25), ("I1", "T"): np.log(0.25),
        ("I2", "A"): np.log(0.25), ("I2", "C"): np.log(0.25), ("I2", "G"): np.log(0.25), ("I2", "T"): np.log(0.25),
        ("I3", "A"): np.log(0.25), ("I3", "C"): np.log(0.25), ("I3", "G"): np.log(0.25), ("I3", "T"): np.log(0.25),
    }


    hmm = ProfileHMM(match_states, insert_states, delete_states, transitions, emissions)


    sequence = "ACG"
    score = hmm.viterbi(sequence)
    print(f"Viterbi Score für '{sequence}': {score}")

    sequence2 = "AGCT"
    score2 = hmm.viterbi(sequence2)
    print(f"Viterbi Score für '{sequence2}': {score2}")

    sequence3 = "ACGTACG"
    score3 = hmm.viterbi(sequence3)
    print(f"Viterbi Score für '{sequence3}': {score3}")
