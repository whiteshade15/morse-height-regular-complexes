# Referee report on ../PROOF.md (md5 d561ec8e...), 31 Dec 2026

Tags: [P] proved/re-derived here, [C] cited source actually read, [S] assumed, [G] conjectured.

## Verdict
| Item | Verdict |
|---|---|
| Theorem A (regular CW, all fields) | correct [P] |
| Theorem B, upper bound (1+o(1)) n/log_q n | correct [P] |
| Theta_q(n/log n) corollary | correct, one sentence missing (D1) |
| Explicit complex, N=14, m=15, over F_2: rank 15, height exactly 3 | confirmed by an independent algorithm [P, computer-assisted]; F_2 only, height is 2 over F_3 (D2) |

No wrong statement and no gap that breaks a proof was found.

## 1. Statements against the source [C]
- Morse height = minimal length of a terminal sequence; gradient = no nontrivial closed regular path; cancellation =
  Def. 2. Same as in PROOF.md. Empty gradients are allowed by the source, so "at most h rounds" is consistent.
- Both questions are asked in Section 6. Bullet 1 is quoted exactly. In bullet 3 the quote drops ", e.g. F_2".
- Parallel edges: allowed. The source never restates the definition of a regular CW complex, so the standard one applies
  (closed cells are embedded balls). Its own regular dunce hat (Section 3) has 3 vertices and 8 edges, so it has parallel
  edges. K_X is regular for N >= 2 (N = 2 checked: two digons at two vertices, D_j is still an embedded disc).
  Polygons with equal boundary (repeated columns) are also allowed.
- The source's experiment is on a triangulation library. A reader may understand question 1 as about simplicial complexes;
  PROOF.md Section 4 says this is open. The title/abstract of any write-up should say "regular CW".
- Prior work (blakestone-x/math) is described accurately: n/(4 log_q n) for n x n matrices, regular case and upper bound left
  open. I did not search for other prior work.

## 2. Line by line
- **Section 1: correct [P].** Arc direction, lower triangularity, (1), and "exactly r pairs" hold. Pairs in other degrees only
  delete unused rows/columns of D. Partial gradients are covered by compositions; r >= 1 holds where it is used.
- **Lemma 1: correct [P].** Holds in char 2 (0 != 1 is all that is used). The bound counts one composition in the identity order.
  Exhaustive check r <= 4 (F_2, F_3), r <= 3 (F_5, Q).
- **Construction, (2), (3): correct [P].** 4N cells, dd = 0, incidences +1.
- **Lemma 2: correct [P].** Two full pairs give row relation 1,1,-1,-1 on four distinct rows, nontrivial in every
  characteristic. |I| <= r and |I| >= r-1 give the exponent. Checked over all X for N = 2, 3.
- **Lemma 3: correct [P].** rank <= N/2 implies rank <= floor(N/2), J can be padded; 2NJ - J^2 <= N^2 - N^2/4. Exhaustive N <= 4 (F_2), N <= 3 (F_3, Q).
- **Lemma 4: correct [P].** Numerators and denominators are minors of size <= N; p > N^(N/2) is strict; degree 1 entries never
  change. (Sharper: N x N 0/1 determinants are <= (N+1)^((N+1)/2)/2^N.)
- **Proof of Theorem A: correct [P].** Recomputed: E = r(2 log N + 3.5 - r/(2h)); r/(2h) > 3 log N + 5; E < -(N/2) log N - 0.75N;
  characteristics times ranks times this = 2N 2^(-0.75N). N = 40: total 7.5e-8. The exact union bound is < 1 for all N = 40..4000.
  h = 0: height >= 1 > N/(12 log N+20), fine; h >= 1 gives height >= h+1, so the strict inequality is right.
- **Lemma 5: correct [P].** r = 1 (T = 0, one pair, round 2 empty), T from |R_t| >= |R_(t-1)|/q, distinctness of rows and columns,
  Schur entry B(r_t,c_s) - v_s, strict count T > r^e/(q-1) in case 2: all hold. Run literally on 720 matrices,
  q = 2,3,5, r = 1..24, e = 0.05 to 0.95: bound always met.
- **Theorem B: correct [P].** g is nondecreasing; phases <= r/g + 1; odd/even split is disjoint, and the union is acyclic; the other
  boundaries stay zero; sum r_p <= n/2 since rank d_p + rank d_(p+1) <= dim C_p. The o(1) depends on q, as "Fix q" says.

## 3. Defects (none affects correctness of A or B)
- **D1, minor.** Theta_q(n/log n) for complexes with exactly n cells needs padding: take N = floor(n/4) and add isolated
  vertices (still regular, height unchanged). Say so.
- **D2, moderate for presentation.** The explicit complex is not in PROOF.md, whose Section 4 says no explicit complex is given
  "by the proof". If it is announced, state "over F_2". It has height exactly 2 over F_3 (witness in f3_check.log), so it does not
  illustrate the all-fields claim. Over F_5, F_7 and Q (and every p > 131072) two rounds do not suffice.
- **D3, minor.** The bound of Theorem A exceeds 2 only from N = 228 (up to 912 cells) and is below 1 for N < 100. The 57-cell
  example is much smaller; the text should say from where the theorem answers "greater than two".
- **D4, cosmetic.** Quote of bullet 3 drops "e.g. F_2"; literally, the supremum over a fixed field is infinite (prior work), so
  the "maximum" is per number of cells. Say so.
- **D5, cosmetic.** The constants are far apart: 1/(48 log_2 n) (regular) or 1/(8 log_q n) (prior work, in cells) against 1/log_q n.

## 4. The explicit F_2 claim, by a different algorithm (two_round.cpp)
Two rounds kill D = [X; 1-X] iff for some 15 rows R with B = D[R] invertible there are R1, C1 with B[R1,C1] and
B^-1[C2,R2] both permutable to triangular with nonzero diagonal: (B^-1)[C2,R2] is the inverse of the second pivot block, and the inverse
of a permuted triangular matrix is one [P]. By (3), B invertible with 15 rows among 14 pairs forces exactly one full pair: at most
14*2^13 = 114688 sets R. One of the two blocks has size >= 8. The program lists every such block in B and in B^-1 (each once,
canonical topological order) and tests the complementary block. The author's program instead searches first gradients.
Degree 1 does not matter: its pairs only delete rows of D, and at the end the 13 unused edges form a spanning tree.

Output (claim_all_fields.log):
p=2 m=15 height<=2: NO | bases R 114688, large triangular blocks in B 1104683328, in B^-1 0, nodes 1705451904, 49.85s
  two-round witness: round-1 rows b1 a2 a3 a4 b5 a8 b10 a13 cols 0 2 3 6 7 9 12 14; round-2 rows a1 b6 a7 a9 b11 a12 a14
p=3 m=15 height<=2: YES | bases R 793, large triangular blocks in B 7083437, in B^-1 0, nodes 10708373, 0.29s
p=5 m=15 height<=2: NO | bases R 114688, large triangular blocks in B 1104683328, in B^-1 0, nodes 1698800512, 45.81s
p=7 m=15 height<=2: NO | bases R 114688, large triangular blocks in B 1104683328, in B^-1 0, nodes 1698513280, 45.26s
p=1000003 m=15 height<=2: NO | bases R 114688, large triangular blocks in B 1104683328, in B^-1 0, nodes 1698513280, 46.21s
So over F_2 height >= 3. Every one of the 114688 sets R is a basis, so rank = 15. The zero count in B^-1 looked suspicious; a separate
Python recursion on 12 random R gave longest triangular block 6 or 7 in B^-1, consistent.
p = 1000003 stands for Q and all p > 131072: 15 x 15 0/1 determinants are at most 16^8/2^15 = 131072.

Three rounds suffice (cert3.log), checked on the full 57-cell complex with raw definitions (acyclicity by DFS on all
cells, pairwise cancellation in two orders, dd = 0 after each round, final boundary zero):
round 1 (7 pairs): (b11,D2) (b5,D3) (b10,D13) (b12,D12) (b1,D14) (a7,D1) (a4,D8)
round 2 (5 pairs): (a11,D10) (a13,D4) (a3,D11) (b14,D5) (a6,D0)
round 3 (16 pairs): (a9,D7) (a2,D6) (a8,D9) (v1,a1) (v13,a14) (v2,b2) (v3,b3) (v4,b4) (v5,a5) (v6,b6) (v7,b7) (v8,b8) (v9,b9) (v10,a10) (v12,b13) (v11,a12)
(a_i, b_i numbered 1..14, polygons D0..D14 = bits 0..14, a_i from v_(i-1) to v_i, indices mod 14)

## 5. Validation of two_round against raw definitions (raw_height.cpp: all gradients on all cells)
- validate.log: every K_X with N = m = 3 over F_2 and F_3, plus random K_X and general matrices up to 7x7: all agree.
- validate3.log: general matrices over F_3, F_5, F_7, including 66 of height exactly 3: all agree.
- FMS 9x9 example over F_2: two_round says NO, consistent with their height 3 [C].
- Row-set shortcut equals enumeration of all m-subsets of rows on 40 small cases.
- F_2, height 3: random search gave two invertible 8x8 matrices for which two_round says NO; the raw program gives height 3 for
  both (end of validate3.log). None among about 22000 random invertible 6x6 and 7x7. Side remark: these non-regular examples are
  smaller than the 9x9 one of [FMS, Example 24].
- Limit: for K_X itself, height 3 was not reachable by the raw program; the NO for N = 14 rests on two_round (and, separately,
  on the author's search).

## 6. Weakest point and what would change my mind
- Weakest point: the scope (regular CW with long polygons, not simplicial), then the computer-assisted lower bound for the
  explicit complex. The theorems do not depend on that computation.
- I would change my verdict on A if a matching with more than one full pair {a_i,b_i}, {a_j,b_j} among the pivots existed (excluded
  by (3)), or on the example if someone gave a two-round elimination over F_2.
- Lower priority: whether height > 2 occurs for triangulations: open, no opinion.

## 7. Reproduce
g++ -O3 -march=native -o /tmp/tr2 two_round.cpp; g++ -O2 -march=native -std=c++17 -o /tmp/rh raw_height.cpp
/tmp/tr2 kx 2 15 12230 9395 29498 11616 22261 6926 11139 2286 11800 18319 4601 24943 23626 26137   (about 50 s, one core)
python3 validate.py full; python3 validate3.py; python3 lemmas.py; python3 cert3.py; python3 f3_check.py
The author's verify.py was also run once: ALL CHECKS PASSED (not used as evidence here).
