# Morse height of regular CW complexes

Author: Cyrus White (whiteshade15). Found and written with the help of an AI assistant (Claude).

The *Morse height* of a complex is the least number of successive discrete gradients needed to reduce it to a complex with zero boundary. Height one means that a perfect discrete Morse function exists. It was introduced by B. Furmanek, J. Mazur and M. Soriano-Trigueros, *How far is a complex from admitting a perfect discrete Morse function?*, [arXiv:2612.07313](https://arxiv.org/abs/2612.07313), who ask (Section 6):

- "Is it true that regular complexes cannot have Morse height greater than two?"
- "What is the maximum height for a specific field, e.g. F_2?"

**Results** (proofs in [PROOF.md](PROOF.md)).

1. **No.** There are regular CW complexes of dimension 2 with n cells whose Morse height is at least c n / log n, for an absolute constant c > 0. The same complex works over every field at once.
2. An explicit regular CW complex with **53 cells** has Morse height exactly 3 over F_2 (computer-assisted).
3. Over a fixed finite field F_q, every complex with n cells has Morse height at most (1+o(1)) n / log_q n. With result 1, the maximum over complexes with n cells is of order **n / log n**, for regular complexes as well as for general ones.

**Idea.** Take a closed chain of N digons and glue N polygons, each running once around the chain and choosing one side of every digon at random. The complex has 4N cells but N² random bits, while an elimination in few rounds would describe those bits too briefly. For the upper bound, one pivot turns the rows into differences from one row, and repeated majority choices then give log_q n pivots in a single gradient.

## Earlier work
For infinite fields, unbounded height of general complexes follows from the paper itself (Section 5: matrices without zero minors, Cauchy matrices). For each fixed finite field it was proved, before this text, in [Unbounded discrete Morse height over every fixed finite field](https://github.com/blakestone-x/math/tree/main/Topology/Furmanek-Mazur-SorianoTrigueros-FixedField-MorseHeight-Unbounded-20261229) (blakestone-x/math, 29 December 2026), with a lower bound of order n / log n for general (non-regular) complexes; this answers the paper's question about a fixed field for finite fields. Our lower bound uses the same method: gradients are triangular pivot blocks, and one counts the possible elimination histories. That text leaves open the regular case and the matching upper bound. We searched arXiv, OpenAlex, GitHub and the web on 30 December 2026 and found nothing on the two points above; Zenodo could not be searched.

## Limits
- "Regular" means regular CW complex. The 2-cells here are long polygons. **Whether a simplicial complex can have Morse height greater than two is not settled here**; the experiment in the paper was on triangulations. Added on 31 December 2026: a later text, [morse-height-simplicial-complexes](https://github.com/whiteshade15/morse-height-simplicial-complexes), proves that it can, with unbounded height (existence only).
- Result 1 is an existence proof by counting. The bound exceeds 2 only from 912 cells on.
- The lower half of result 2 rests on an exhaustive computer search.
- The constants in the lower and upper bounds are far apart.

## Check
`sh run_checks.sh` (python3 and g++, about 2 minutes, fixed seeds) ends with `RUN COMPLETE`. `review/` holds the report and the separate programs of a reviewing agent; the report was written on a draft, and its remarks D1 to D4 have been taken into account. `lean/Halving.lean` (Lean 4.20.0, no Mathlib) checks the combinatorial core of the upper bound (Lemma 5, case 1); the rest is not formalised.
