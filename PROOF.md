# Morse height of regular complexes, and the maximum over a finite field

Setting (Furmanek, Mazur, Soriano-Trigueros, arXiv:2612.07313v1, "[FMS]"). A Lefschetz complex is a finite
based chain complex over a field F. A combinatorial gradient V is an acyclic matching of cells (s,t), s a facet
of t; cancelling V gives the Morse complex X/V, whose cells are the unmatched cells. The Morse height MH_F(X) is
the least h for which there are gradients V_1 on X, V_2 on X/V_1, ..., V_h with (…(X/V_1)/…)/V_h of zero boundary.
"Regular" means: the Lefschetz complex of a regular CW complex (closed cells are embedded balls; parallel edges are allowed,
as in the regular dunce hat of [FMS, Section 3]). log is base 2 unless a base is written.

## Statements

**Theorem A (regular complexes).** For every N >= 40 there is a regular CW complex K of dimension 2 with at most
4N cells such that, for EVERY field F, MH_F(K) > N/(12 log N + 20).
So regular complexes have unbounded Morse height, over all fields at once with the same complex. This answers
the first question of [FMS, Section 6] ("Is it true that regular complexes cannot have Morse height greater than
two?") negatively, for regular CW complexes. The bound exceeds 2 from N = 228 on; much smaller explicit examples over F_2
are in Section 4.

**Theorem B (maximum over a finite field).** Fix a prime power q. Every Lefschetz complex over F_q with n cells
has Morse height at most (1+o(1)) n / log_q n as n -> infinity.
With Theorem A, the maximum Morse height of an n-cell complex over F_q, and also the maximum over regular complexes
only, is Theta_q(n / log n): for n not a multiple of 4 take N = floor(n/4) and add isolated vertices, which keeps the
complex regular and does not change its height. This answers, up to a constant factor and as a function of the number of
cells, "What is the maximum height for a specific field, e.g. F_2?" (without a bound on the cells there is no maximum).
The constants are far apart: about 1/(48 log_2 n) here for regular complexes, 1/(8 log_q n) from the prior work below
for general ones, against 1/log_q n.

Prior work: for infinite fields, unbounded height of general complexes follows from [FMS, Section 5]. Over each fixed
finite field it is proved in "Unbounded discrete Morse height over every fixed finite field" (29 Dec 2026),
https://github.com/blakestone-x/math/tree/main/Topology/Furmanek-Mazur-SorianoTrigueros-FixedField-MorseHeight-Unbounded-20261229,
with the lower bound (1-o(1)) n/(4 log_q n) for n x n invertible matrices (non-regular complexes); that text states that
it leaves open the regular question and the matching upper bound. Section 1 below (a gradient is a triangular pivot
block; h rounds give orders of rows and columns and a composition) corresponds to its Lemmas 1 and 2, and the counting
of Section 2 (union bound over orders and compositions, Cauchy-Schwarz) is the same as its counting in general form.
New here: the regular construction, the count for 0/1 matrices over any field, uniformity over all fields, Theorem B
and the example of Section 4.

## 1. Gradients are triangular blocks

Let D be the matrix of the boundary from p-cells to (p-1)-cells (rows: (p-1)-cells). Let V be a gradient and let
(s_1,t_1),...,(s_k,t_k) be its pairs with dim t_i = p. Draw an arc i -> j (i != j) if D(s_j,t_i) != 0. A directed cycle
would give the closed regular path t_i, s_j, t_j, ..., so the arcs are acyclic, and the pairs can be ordered so that
D(s_j,t_i) = 0 for j < i: the pivot block is lower triangular with nonzero diagonal. Conversely, pairs whose block is
triangular with nonzero diagonal in some order have no directed cycle. Cancelling them replaces D by the Schur
complement of the block (cancellation is Gaussian pivoting, and by [FMS, Thm 3] the order is irrelevant).

Cancelling a pair (s,t) with dim t = p changes only incidences (x,y) with s facet of y and x facet of t, so
dim y = p, dim x = p-1: apart from deleting s and t, only the boundary in degree p changes. (1)

Consequently, if MH_F(X) <= h and r is the rank of D, then there are a sequence of r distinct rows, a sequence of r
distinct columns, and a composition r = n_1+...+n_k with 1 <= k <= h, such that the r x r submatrix A of D in these
orders is *h-good*: for l = 1..k, after eliminating the first l-1 blocks, the l-th diagonal block (size n_l) of
the Schur complement is lower triangular with nonzero diagonal. Indeed the final boundary is zero and each pivot
lowers the rank by one, so exactly r pairs are used in degree p; empty steps are dropped. Pairs in other degrees only
delete rows or columns of D, by (1), and the used rows and columns are never deleted before use.

## 2. Counting

**Lemma 1.** Let F be any field, r = n_1+...+n_k. The number of r x r matrices with entries in {0,1} (as elements of F)
that are good for this composition is at most 2^(r^2 - sum_l n_l(n_l-1)/2).
Proof. Split A into blocks A_ij. If A is good, the l-th pivot block is
 A_ll - A_{l,<l} (A_{<l,<l})^{-1} A_{<l,l},
where A_{<l,<l} is invertible (its determinant is, up to sign, the product of the pivots). The subtracted term depends
only on off-diagonal blocks and on A_11,...,A_{l-1,l-1}. Choose all off-diagonal blocks freely, then the
diagonal blocks for l = 1,2,... in order: in A_ll, each of the n_l(n_l-1)/2 entries above the diagonal must
equal a determined element of F, so has at most one admissible value; the others have at most two. QED

**Construction.** Let N >= 2. The graph G_N has vertices v_0,...,v_{N-1} (indices mod N) and, for i = 1..N, two parallel
edges a_i, b_i from v_{i-1} to v_i. For a 0/1 matrix X of size N x N let K_X be G_N with N two-cells D_1..D_N, where D_j is
attached by a homeomorphism onto the simple closed curve through v_0, v_1, ..., v_{N-1} that uses a_i if X_ij = 1 and
b_i if X_ij = 0. Each closed 2-cell is a closed disc, each edge has two distinct ends, so K_X is a regular CW complex;
it has 4N cells. With edges oriented from v_{i-1} to v_i, over every field
 boundary(D_j) = sum_i X_ij a_i + (1 - X_ij) b_i. (2)
Let D_X be this 2N x N matrix: all its entries are 0 or 1, and row(a_i) + row(b_i) = (1,...,1). (3)

**Lemma 2.** Fix a field F, an integer r, a composition of r into at most h parts, r distinct rows and r distinct
columns of D_X, in order. For at most 2^(N^2 + r - S) of the matrices X, S = sum_l n_l(n_l-1)/2, is the corresponding
submatrix good.
Proof. A good matrix is invertible. If both rows of two pairs {a_i,b_i}, {a_j,b_j}, i != j, were selected, (3) would
give a linear relation between four distinct rows of the submatrix. So at most one i has both rows selected (assuming goodness is
possible), and the set I of indices i with a selected row has |I| >= r-1. The submatrix is an injective function of the
|I| r entries X_ij, i in I, j a selected column. By Lemma 1 at most 2^(r^2 - S) values of these are good, and the other
N^2 - |I| r entries of X are free. The total is at most 2^(N^2 - |I| r + r^2 - S) <= 2^(N^2 + r - S). QED

**Lemma 3.** For every field F, at most 2^(N^2) 2^(N - N^2/4) matrices X have rank_F(D_X) <= N/2.
Proof. rank D_X >= rank X, as X is a submatrix of D_X. If rank X <= N/2, some set J of floor(N/2) columns spans the column
space W. A subspace W of F^N of dimension d contains at most 2^d vectors of {0,1}^N (project injectively to d
suitable coordinates). There are at most 2^N sets J, 2^(N|J|) choices for the columns in J, and 2^(|J|) for each
other column: with |J| = floor(N/2) at most 2^(N + N|J| + (N-|J|)|J|). As f(x) = Nx + (N-x)x = 2Nx - x^2 is increasing on [0,N],
this is at most 2^(N + N^2 - N^2/4). QED

**Lemma 4.** MH_F(K_X) depends only on the characteristic of F, and equals MH_Q(K_X) if the characteristic is a prime
p > N^(N/2). So for each X there are at most N^(N/2) + 1 cases to consider.
Proof. All incidences and Schur complements stay in the prime field, and gradients and the zero-boundary condition only
use which entries vanish. After some cancellations, every entry of the degree-2 boundary is, up to sign, a quotient of two
minors of D_X (Schur determinant formula), the denominator being a nonzero minor; the degree-1 boundary keeps its
original entries +-1, 0 by (1). Minors of size m <= N of a 0/1 matrix are at most m^(m/2) <= N^(N/2) in absolute value
(Hadamard), so for p > N^(N/2) a minor vanishes mod p iff it vanishes over Q. By induction on the number of steps
the same sequences of gradients exist over F_p and over Q with the same zero patterns. QED

**Proof of Theorem A.** Let N >= 40, h = floor(N/(12 log N + 20)); if h = 0 the claim holds since the boundary is
nonzero. Let h >= 1 and choose X uniformly at random.
For a fixed characteristic, if MH(K_X) <= h and r = rank D_X > N/2, Section 1 gives r rows, r columns and a
composition with at most h parts whose submatrix is good. There are at most (2N)^r N^r 2^r such data. By
Cauchy-Schwarz S >= r^2/(2h) - r/2. By Lemma 2 the probability for this r is at most 2^E with
 E = r(2 log N + 2) + r + r/2 - r^2/(2h) = r(2 log N + 3.5 - r/(2h)).
As r > N/2, r/(2h) > N/(4h) >= 3 log N + 5, so E < -r(log N + 1.5) < -(N/2) log N - 0.75 N.
Summing over the at most N values of r, adding Lemma 3, and multiplying by the at most 2 N^(N/2) = 2^(1+(N/2) log N)
characteristics of Lemma 4, the probability that MH_F(K_X) <= h for some field F is less than
 2N 2^(-0.75 N) + 2^(1 + (N/2) log N + N - N^2/4).
For N = 40 this is below 80 * 2^(-30) + 2^(1+106.5+40-400) < 1, and both terms decrease for N >= 40. So some X works
for all fields at once. QED

## 3. The upper bound over F_q

**Lemma 5.** Let A be a matrix of rank r >= 1 over F_q and 0 < e < 1. In at most two rounds, both acting only on A, the
rank can be lowered by at least max(1, g(r)), where g(r) = min( (1-e) log_q r , r^e/(q-1) ).
Proof. One pair is always possible, which gives the 1. Restrict to an invertible r x r submatrix B.
*Case 1: some column c_0 and value v != 0 have R_0 = {i : B(i,c_0) = v} of size >= r^(1-e).* While |R_{t-1}| >= 2, the rows
of B in R_{t-1} are distinct, so some column c_t is not constant on R_{t-1}; let v_t be a most frequent value of c_t on
R_{t-1}, R_t = {i in R_{t-1} : B(i,c_t) = v_t}, and choose r_t in R_{t-1} \ R_t. Then |R_t| >= |R_{t-1}|/q. Stop when
R_T = {rho}; so T >= log_q |R_0| >= (1-e) log_q r. The columns c_0,...,c_T are distinct, since c_s is constant on R_s,
which contains R_{t-1} for t > s; the rows r_1..r_T, rho are distinct as r_t is in R_{t-1} \ R_t.
Round 1: cancel the single pair (rho,c_0). For s,t >= 1 the new entry is
 B(r_t,c_s) - B(r_t,c_0) v^{-1} B(rho,c_s) = B(r_t,c_s) - v_s,
because r_t and rho lie in R_0 and rho in R_s. It is nonzero for t = s, and zero for t > s, since then r_t is in R_{t-1}, a subset of R_s.
Round 2: the pairs (r_t,c_t), t = 1..T, form a triangular block with nonzero diagonal, so they form a gradient. The rank falls by T+1.
*Case 2: otherwise* every column of B has fewer than (q-1) r^(1-e) nonzero entries. Put R_0 = all rows. While R_{t-1} is
nonempty choose a column c_t not zero on R_{t-1} (rows of B are nonzero), r_t in R_{t-1} with B(r_t,c_t) != 0, and
R_t = {i in R_{t-1} : B(i,c_t) = 0}. Then |R_t| > |R_{t-1}| - (q-1) r^(1-e), so at least r^e/(q-1) steps occur.
B(r_t,c_s) = 0 for t > s and c_t is distinct from the earlier columns, which vanish on R_{t-1}. So all pairs
(r_t,c_t) form one gradient. QED

**Proof of Theorem B.** Let T(r) be the largest number of rounds needed to bring a matrix over F_q of rank at most r
to zero. While the rank exceeds r^(1-e), two rounds lower it by at least g(r^(1-e)) = (1-e)^2 log_q r for large r (g is nondecreasing);
afterwards at most r^(1-e) single-pair rounds remain. So
 T(r) <= 2( r/((1-e)^2 log_q r) + 1 ) + r^(1-e), that is T(r) <= (2+o(1)) r/log_q r (let e -> 0).
Let X have n cells and let r_p be the rank of its boundary in degree p. First treat all even p in parallel: in each
round, take the union of the chosen gradients for the even degrees. The pairs have cells of dimensions (p-1,p), p even,
so they are disjoint for different p, and the union is acyclic: a regular path goes up only from an odd to an even
dimension, so once it goes down from dimension p-1 (odd) to p-2 (even) it can never rise again to p-1; hence a closed
path stays in dimensions p-1, p, where the gradient is acyclic. By (1) different degrees do not interact. After
max_{p even} T(r_p) rounds all even boundaries are zero. Then do the same for odd p; by (1) the even boundaries stay
zero. Since T is nondecreasing and sum r_p <= n/2 (each unit of rank uses a pair of cells),
 MH(X) <= T(x) + T(y), where x, y are the two maxima and x + y <= n/2.
If z <= n^(1-e) then T(z) <= z <= n^(1-e) = o(n/log n); otherwise T(z) <= (2+o(1)) z/((1-e) log_q n). Adding the two terms
and letting e -> 0, MH(X) <= (2+o(1)) (n/2)/log_q n = (1+o(1)) n/log_q n. QED

## 4. Explicit examples over F_2 (computer-assisted)

**Example.** N = 13, 14 polygons D_0..D_13, 53 cells (13 vertices, 26 edges, 14 polygons). For i = 1..13, D_j uses a_i if bit
j of the i-th number below is 1, and b_i otherwise:
 13058 14474 5669 2406 1355 944 4346 5006 6555 9174 7490 13526 14936.
Over F_2 its degree-2 boundary has rank 14 and its Morse height is exactly 3.
- *At least 3.* As the polygons have full column rank, every polygon must be matched with an edge. The program
  check_height.cpp lists all gradients of round 1 on edges and polygons, partial ones included, and
  tests whether the quotient can be finished in one round. That test is the greedy collapse: remove a polygon that is the
  only one left on some edge, and repeat; it finds a perfect gradient iff there is one, since a removable polygon stays
  removable when others are removed. Pairs (vertex, edge) only delete rows, which never helps. The search is
  exhaustive (99975757 nodes) and finds nothing. A second program written by the reviewer, using inverses of bases
  instead of first gradients (review/two_round.cpp), gives the same answer.
- *At most 3.* Pairs, found and checked on all 53 cells from the definitions by certificate53.py (the pairs with a vertex
  form a spanning tree):
  round 1: (b9,D2) (a5,D3) (b10,D12) (a13,D13) (a6,D7) (b12,D5);
  round 2: (b3,D4) (a10,D9) (b2,D8) (a11,D6) (a8,D1) (a7,D0);
  round 3: (a1,D11) (a4,D10)
  (v1,b1) (v2,a2) (v3,a3) (v4,b4) (v5,b5) (v6,b6) (v7,b7) (v8,b8) (v9,a9) (v12,b13) (v11,a12) (v10,b11).

A 57-cell example (N = 14, 15 polygons: 12230 9395 29498 11616 22261 6926 11139 2286 11800 18319 4601 24943 23626 26137)
was checked in the same two ways. The height depends on the field: over F_3 the 57-cell complex has height 2.
We do not know the smallest example.

## 5. What is not proved
- Simplicial complexes: Theorem A gives regular CW complexes whose 2-cells are long polygons. Whether triangulations
  (the kind tested in [FMS]) can have height > 2 is not answered. Subdividing K_X may lower the height.
- Theorem A is an existence proof by counting; it gives no explicit complex that works over all fields.
- Constants are not optimised; over Q the maximum for regular complexes is only known here to be between
  c n/log n and n/2.
