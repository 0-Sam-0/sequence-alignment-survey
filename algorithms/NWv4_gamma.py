"""
Global Needleman-Wunsch with a general gap weight gamma(k), charged per run.

VARIANT of NWv4.py: where NWv4 applies a linear penalty (g per gap column), here a
run of k consecutive gaps costs gamma(k) = g_open + g_ext * k, the same affine form
used by SW.py. This is the survey's Equation (4) with the zero removed and the
traceback pinned at (m, n) -- that is, global rather than local.

Its purpose is to reproduce the global alignment of the worked example in survey
section 6.6, where it is set against Smith-Waterman's local alignment under
identical scoring parameters.

Recurrence:
    S(i,j) = max{ S(i-1,j-1) + s(x_i,y_j),
                  max_{1<=k<=i} ( S(i-k,j) - gamma(k) ),
                  max_{1<=l<=j} ( S(i,j-l) - gamma(l) ) }
with S(0,0) = 0, S(i,0) = -gamma(i), S(0,j) = -gamma(j).

Costs O(mn(m+n)) time and O(mn) space, like SW.py: the inner scans over k and l are
deliberately not optimized in the manner of Gotoh, so as to stay faithful to the
general form.
"""

import argparse


def needleman_wunsch_gamma(A, B, match_score=1.0, mismatch_score=-1/3,
                           gap_penalty_base=1.0, gap_penalty_extension=1/3):
    """Global alignment with gamma(k) charged once per run of gaps.

    Args:
        A, B: the two sequences
        match_score: score for a matching pair (default: 1.0)
        mismatch_score: score for a mismatching pair (default: -1/3)
        gap_penalty_base: g_open, charged once per run (default: 1.0)
        gap_penalty_extension: g_ext, charged per symbol of the run (default: 1/3)

    Returns:
        (aligned_A, aligned_B), score
    """
    m, n = len(A), len(B)

    def gamma(k):
        return gap_penalty_base + gap_penalty_extension * k

    def similarity(a, b):
        return match_score if a == b else mismatch_score

    S = [[0.0] * (n + 1) for _ in range(m + 1)]
    # ptr[i][j] = (direction, steps_in_A, steps_in_B)
    ptr = [[None] * (n + 1) for _ in range(m + 1)]

    # Borders: one sequence exhausted, the other set against a single run of gaps
    for i in range(1, m + 1):
        S[i][0] = -gamma(i)
        ptr[i][0] = ('vert', i, 0)
    for j in range(1, n + 1):
        S[0][j] = -gamma(j)
        ptr[0][j] = ('horiz', 0, j)

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            diag = S[i - 1][j - 1] + similarity(A[i - 1], B[j - 1])

            vert, vert_k = float('-inf'), 0
            for k in range(1, i + 1):
                cand = S[i - k][j] - gamma(k)
                if cand > vert:
                    vert, vert_k = cand, k

            horiz, horiz_l = float('-inf'), 0
            for l in range(1, j + 1):
                cand = S[i][j - l] - gamma(l)
                if cand > horiz:
                    horiz, horiz_l = cand, l

            S[i][j] = max(diag, vert, horiz)

            # Ties resolved diagonal, then vertical, then horizontal,
            # as in SW.py
            if S[i][j] == diag:
                ptr[i][j] = ('diag', 1, 1)
            elif S[i][j] == vert:
                ptr[i][j] = ('vert', vert_k, 0)
            else:
                ptr[i][j] = ('horiz', 0, horiz_l)

    # Traceback from (m, n) down to (0, 0): global, with no early exit
    aligned_A, aligned_B = [], []
    i, j = m, n
    while i > 0 or j > 0:
        direction, di, dj = ptr[i][j]
        if direction == 'diag':
            aligned_A.append(A[i - 1])
            aligned_B.append(B[j - 1])
            i, j = i - 1, j - 1
        elif direction == 'vert':
            for step in range(di):
                aligned_A.append(A[i - 1 - step])
                aligned_B.append('-')
            i -= di
        else:
            for step in range(dj):
                aligned_A.append('-')
                aligned_B.append(B[j - 1 - step])
            j -= dj

    return (''.join(reversed(aligned_A)), ''.join(reversed(aligned_B))), S[m][n]


def read_file(filepath):
    """Read the contents of a file."""
    try:
        with open(filepath, 'r') as f:
            return f.read().strip()
    except FileNotFoundError:
        print(f"Error: File {filepath} not found")
        raise SystemExit(1)


def main():
    parser = argparse.ArgumentParser(
        description='Global alignment with a gap weight gamma(k) charged per run')
    parser.add_argument('file1', help='First sequence file')
    parser.add_argument('file2', help='Second sequence file')
    parser.add_argument('lse', nargs='?', type=int, default=100,
                        help='Truncate both sequences to this many characters (default: %(default)s)')
    parser.add_argument('--match', type=float, default=1.0,
                        help='Score for matching characters (default: 1.0)')
    parser.add_argument('--mismatch', type=float, default=-1/3,
                        help='Score for mismatching characters (default: -0.333)')
    parser.add_argument('--gap-base', type=float, default=1.0,
                        help='g_open, charged once per run of gaps (default: 1.0)')
    parser.add_argument('--gap-ext', type=float, default=1/3,
                        help='g_ext, charged per symbol of the run (default: 0.333)')
    args = parser.parse_args()

    A = read_file(args.file1)[:args.lse]
    B = read_file(args.file2)[:args.lse]

    (a, b), score = needleman_wunsch_gamma(
        A, B, args.match, args.mismatch, args.gap_base, args.gap_ext)

    matches = sum(1 for p, q in zip(a, b) if p == q and p != '-')
    gaps = a.count('-') + b.count('-')
    mismatches = len(a) - matches - gaps
    runs = sum(1 for k in range(len(a))
               if (a[k] == '-' or b[k] == '-')
               and (k == 0 or not (a[k - 1] == '-' or b[k - 1] == '-')))

    print(f"Sequence A: {A}")
    print(f"Sequence B: {B}")
    print()
    print(f"  {a}")
    print(f"  {b}")
    print()
    print(f"Score:        {score:.4f}")
    print(f"Columns:      {len(a)}")
    print(f"Matches:      {matches}")
    print(f"Mismatches:   {mismatches}")
    print(f"Gap columns:  {gaps}  (in {runs} runs)")
    print(f"Identity:     {100 * matches / len(a):.1f}%")


if __name__ == '__main__':
    main()
