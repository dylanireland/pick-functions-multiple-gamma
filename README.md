# Multiple gamma functions, Pick functions and Bernstein functions

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.11762](https://hexagonmath.org/2612.11762).

In 2016 S. Das and A. Swaminathan made a conjecture about the multiple gamma functions [1]. The paper in this repository,
[paper.tex](paper.tex), shows for which orders it is true, and what is true instead for the others.

## The multiple gamma functions

The gamma function continues the numbers 1, 1, 2, 6, 24, 120, ... to all complex numbers except 0, -1, -2, ... In the same way
one can multiply again, and again:

| m | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | --- | --- | --- | --- | --- | --- |
| G_0(m) = m | 1 | 2 | 3 | 4 | 5 | 6 |
| G_1(m), the gamma function | 1 | 1 | 2 | 6 | 24 | 120 |
| G_2(m), the G-function of Barnes | 1 | 1 | 1 | 2 | 12 | 288 |
| G_3(m) | 1 | 1 | 1 | 1 | 2 | 24 |

Except in the first row, every number is the product of its left neighbor and of the number above that one. The row of G_n
begins with n+1 ones.

## The question

A Pick function is a function that maps the upper half of the complex plane into itself or into the real line. Such functions
are sums of very simple fractions, and one can read off many inequalities from this. C. Berg and H. L. Pedersen proved that

    log G_n(z+1) / (z^n Log z)

is a Pick function for n = 1, and Pedersen proved it for n = 2. Das and Swaminathan conjectured the same for all n. In 2017 they
and Pedersen found that it is false for n = 3, because of what happens near z = 0 [2].

## The answer

Replace z^n by any polynomial Q of degree n with real coefficients and leading coefficient 1. The quotient

    log G_n(z+1) / (Q(z) Log z)

is a Pick function exactly if the zeros of Q are real numbers c_1, ..., c_n with

    c_1 = 0 <= c_2 <= 2 <= c_3 <= 3 <= c_4 <= 4 <= ... <= c_n <= n.

For Q = z^n all zeros are 0. This is allowed for n = 1 and n = 2, but not for n >= 3.

Das and Swaminathan also asked whether their quotient is a Bernstein function, that is, whether it is positive and its
derivatives have the signs +, -, +, -, ... This is true for exactly one polynomial Q of each degree,

    Q(z) = z (z-2) (z-3) ... (z-n).

The reason is in the table: log G_n(z+1) is 0 for z = 0, 1, ..., n, and Log z takes care of the zero at 1.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes a few seconds. The last line has to be CONFIRMED. The
program compares the main formula with the table in exact arithmetic, compares the rule for the zeros with a direct calculation
for 28000 polynomials, and computes an integral formula numerically for n = 1, 2, 3, 4.

    python3 second_check.py

This takes a few seconds, too. It shares no code with the first program, computes log G_n in another way, and looks for points
in the upper half plane where the quotient has a negative imaginary part.

That the statements hold for all orders rests on the proofs in the paper, not on the programs.

## What was known, and what is open

- The conjecture and the question on Bernstein functions are in [1]. The cases n = 1 and n = 2 are due to Berg and Pedersen, and
  to Pedersen. The failure for n = 3 and another repair for n = 3, in which a term is subtracted, are in [2].
- On 31 December 2026, six days after this repository was made public, K. Itsuwa posted [another
  disproof](https://github.com/Kokyrt/math-results-2026/blob/main/decade-old-conjectures-2026/papers/das_swaminathan_holomorphic.tex)
  of the conjecture, for those n >= 3 for which the derivative of log G_n at 1 is not 0. The main formula of the paper here shows
  that this is so for every n.
- The contour integral in the proof is the method of [3].
- Not settled here: what happens if the zeros -1, -2, -3, ... behind the gamma functions are replaced by other negative numbers.
  Pedersen has a result for n = 1 [4].

How the work was made is stated in the Acknowledgments of the paper.

1. S. Das and A. Swaminathan, [Pick functions related to the multiple gamma functions of order
   n](https://arxiv.org/abs/1601.03167v1), preprint, 2016.
2. S. Das, H. L. Pedersen and A. Swaminathan, [Pick functions related to the triple gamma
   function](https://doi.org/10.1016/j.jmaa.2017.05.080), *Journal of Mathematical Analysis and Applications* 455 (2017), 1124-1138.
3. C. Berg and H. L. Pedersen, [A one-parameter family of Pick functions defined by the gamma function and related to the volume
   of the unit ball in n-space](https://arxiv.org/abs/0912.2185), *Proceedings of the American Mathematical Society* 139 (2011),
   2121-2132.
4. H. L. Pedersen, [Pick functions related to entire functions having negative
   zeros](https://etna.ricam.oeaw.ac.at/vol.27.2007/pp94-112.dir/pp94-112.pdf), *Electronic Transactions on Numerical Analysis* 27
   (2007), 94-112.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
