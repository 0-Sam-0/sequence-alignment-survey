'''
Hirschberg's Algorithm B implementation as described in:
    `A Linear Space Algorithm for Computing Maximal Common Subsequences`
    D.S. Hirschberg
    Communications of the ACM, June 1975, Volume 18, Number 6

VERSION 2: Algorithm B - Space-optimized row computation
- Computes only one row at a time using two arrays K(0,j) and K(1,j)
- Time complexity: O(mn)
- Space complexity: O(m+n)
- Returns vector LL where LL(j) = L(m,j)
'''

import argparse

def Algorithm_B(m, n, A, B):
    """Implements Algorithm B from Hirschberg's paper.
    Computes only the last row of the L matrix using linear space.

    Args:
        m: Length of sequence A
        n: Length of sequence B
        A: First sequence (string)
        B: Second sequence (string)

    Returns:
        LL: Vector of length (n+1) where LL[j] = L(m,j)
    """

    K = [[0] * (n + 1) for _ in range(2)]

    for j in range(n + 1):
        K[1][j] = 0

    for i in range(1, m + 1):
        K[0] = K[1][:]
        for j in range(1, n + 1):
            if A[i - 1] == B[j - 1]:
                K[1][j] = K[0][j - 1] + 1
            else:
                K[1][j] = max(K[1][j - 1], K[0][j])

    LL = K[1]

    return LL

def read_file(filepath):
    """Reads the content of a file."""
    try:
        with open(filepath, 'r') as f:
            return f.read().strip()
    except FileNotFoundError:
        print(f"Error: File {filepath} not found")
        raise SystemExit(1)

def main():
    """Handles command line interface."""
    parser = argparse.ArgumentParser(description='Hirschberg Algorithm B - Space-optimized computation')
    parser.add_argument('file1', help='First sequence file')
    parser.add_argument('file2', help='Second sequence file')
    parser.add_argument('lse', nargs='?', type=int, default=100, help='Truncate both sequences to this many characters (default: %(default)s)')

    args = parser.parse_args()

    # Read sequences from files
    seq1 = read_file(args.file1)
    seq2 = read_file(args.file2)
    lse = args.lse

    # Truncate sequences to specified length
    A = seq1[:lse]
    B = seq2[:lse]
    m = len(A)
    n = len(B)

    print(f"Sequence A (first {lse} chars): {A}")
    print(f"Sequence B (first {lse} chars): {B}")
    print(f"Length m = {m}, n = {n}")
    print()

    # Execute Algorithm B
    LL = Algorithm_B(m, n, A, B)

    # Display results
    print(f"LCS Length LL(n) = {LL[n]}")
    print()
    print(f"LL Vector (first 20 elements if longer): {LL[:min(20, len(LL))]}")

if __name__ == "__main__":
    main()