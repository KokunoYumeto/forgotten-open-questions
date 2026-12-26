"""18_c4_queens.py: Starter experiment for Vol. II, Question 18
(Wilhelm Ahrens 1921 in Gauss Werke XII — C_4-symmetric n-queens).

Exhaustively counts quarter-turn (90-degree rotationally symmetric) n-queens
solutions (OEIS A033148) and the Ahrens-Kraitchik-Knuth quotient
A260189(n) = A033148(n) / 2^(floor(n/4)) for small n, and prints an explicit
C_4-symmetric 12-queens board.
Single-threaded pure Python (stdlib only).
"""
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def solve_c4_queens(n):
    """Return (total_C4_solutions, first_solution_or_None) for board size n."""
    if n % 4 not in (0, 1):
        return 0, None
    cols = [False] * n
    d1 = [False] * (2 * n - 1)
    d2 = [False] * (2 * n - 1)
    board = [-1] * n
    if n % 2 == 1:
        mid = n // 2
        board[mid] = mid
        cols[mid] = True
        d1[2 * mid] = True
        d2[n - 1] = True

    count = 0
    first = None

    def set_q(r, c, flag):
        board[r] = c if flag else -1
        cols[c] = flag
        d1[r + c] = flag
        d2[r - c + n - 1] = flag

    def bt(r):
        nonlocal count, first
        while r < n and board[r] != -1:
            r += 1
        if r == n:
            count += 1
            if first is None:
                first = list(board)
            return
        for c in range(n):
            pts = ((r, c), (c, n - 1 - r), (n - 1 - r, n - 1 - c), (n - 1 - c, r))
            if any(board[pr] != -1 or cols[pc] or d1[pr + pc] or d2[pr - pc + n - 1] for pr, pc in pts):
                continue
            # Check the four orbit queens do not mutually attack each other
            if (
                len({pr for pr, _ in pts}) == 4
                and len({pc for _, pc in pts}) == 4
                and len({pr + pc for pr, pc in pts}) == 4
                and len({pr - pc for pr, pc in pts}) == 4
            ):
                for pr, pc in pts:
                    set_q(pr, pc, True)
                bt(r + 1)
                for pr, pc in pts:
                    set_q(pr, pc, False)

    bt(0)
    return count, first


def verify_solution(board):
    n = len(board)
    assert sorted(board) == list(range(n))
    assert len({r + c for r, c in enumerate(board)}) == n
    assert len({r - c for r, c in enumerate(board)}) == n
    # Verify exact 90-degree rotational invariance: (r, c) -> (c, n-1-r)
    pts = {(r, c) for r, c in enumerate(board)}
    rot = {(c, n - 1 - r) for r, c in pts}
    assert pts == rot


def main():
    print("Quarter-turn (C_4-symmetric) n-queens counts (OEIS A033148 & A260189):")
    print(f"  {'n':>2} | {'A033148(n)':>10} | {'D4 classes':>10} | {'2^floor(n/4)':>12} | {'A260189(n)':>10}")
    sol12 = None
    for n in [1, 4, 5, 8, 9, 12, 13, 16, 17, 20, 21]:
        cnt, first = solve_c4_queens(n)
        pw = 1 << (n // 4)
        assert cnt % pw == 0
        if first is not None:
            verify_solution(first)
        if n == 12:
            sol12 = first
        d4 = 1 if n == 1 else cnt // 2
        print(f"  {n:2d} | {cnt:10d} | {d4:10d} | {pw:12d} | {cnt // pw:10d}")

    print("\nExplicit C_4-symmetric 12-queens solution (1-based column per row top-to-bottom; equivalently rank per file bottom-to-top):")
    print(" ", [c + 1 for c in sol12])
    for r, c in enumerate(sol12):
        print("  " + " ".join("Q" if j == c else "." for j in range(12)))


if __name__ == "__main__":
    main()
