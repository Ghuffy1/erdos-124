# Which problem does the manuscript address?

The [prize entry JSP-000131](https://github.com/TheJustinSunPrize/awards/blob/main/problems/catalog-0101-0200.md#JSP-000131) concerns restricted digits and eventual additive representation. The [earlier catalog bibliography](https://github.com/TheJustinSunPrize/awards/blob/7be685ccb752500ddb47b714db8948e5666a4ce1/problems/catalog-0101-0200.md#JSP-000131) identifies the original literature. This note specifies the finite formulation in [Erdős 124](https://www.erdosproblems.com/124).

Let $D$ be a finite set of distinct integers at least three. For $k\ge0$ write

$$
P(d,k)=\left\{\sum_{j\in J}d^j:\ J\subseteq\{k,k+1,\ldots\},\ |J|<\infty\right\},
\qquad
\sigma=\sum_{d\in D}\frac1{d-1}.
$$

The sum is indexed by the individual bases, as in the conjecture in [Burr, Erdős, Graham and Li, p. 133](https://mathweb.ucsd.edu/~ronspubs/96_05_integer_powers.pdf#page=1). The empty exponent set contributes zero, so separate switches for omitting rows are redundant. A digit restriction to zero and one together with divisibility by $d^k$ is precisely membership in $P(d,k)$. Two labels with the same numerical value in different rows are separate choices.

## Positive cutoffs

[Theorem 1](paper/Powers.pdf#page=1) gives the proposed sufficiency proof for $\sigma\ge1$, $\gcd D=1$ and every integer $k\ge1$, including reciprocal equality. The threshold may depend on $D$ and $k$. A finite deleted set is avoided by choosing a larger cutoff than all its exponents. In the opposite direction, deleting all lower exponents realizes any given cutoff. The [last step](paper/Powers.pdf#page=84) applies to every fixed deletion.

## The known zero-cutoff assertion

The first question of Erdős 124 is already resolved, as credited to Boris Alexeev using Aristotle on the problem page. Here is a short proof for completeness. Suppose $\sigma\ge1$. Process all labels $d^j$ with $j\ge0$ in nondecreasing order. If the next weight is $w$, let $P_d$ be the least power of $d$ at least $w$. The sum of weights strictly below $w$ is

$$
\sum_{d\in D}\frac{P_d-1}{d-1}\ge(w-1)\sigma\ge w-1.
$$

Earlier members of a tie only increase the sum already processed. Starting with the singleton interval at zero, if the preceding interval is $[0,S]$ in integers, its translate by $w\le S+1$ continues coverage through $S+w$. The capacities tend to infinity. All nonnegative integers occur, without a gcd hypothesis.

## The known obstructions

For a positive cutoff the common gcd divides every represented integer. Thus the gcd must be one. The reciprocal obstruction is attributed to Carl Pomerance by Burr, Erdős, Graham and Li. We include an elementary finite-family argument.

Assume $D$ is nonempty and $\sigma<1$. Choose $\epsilon>0$ with $e^\epsilon\sigma<1$. There are arbitrarily large positive integers $t$ such that for each $d\in D$ one can choose an integer $j_d$ with $|j_d\log d-t|<\epsilon/2$. Indeed, partition the unit cube in $|D|$ dimensions into $Q^{|D|}$ equal boxes with side length $1/Q$. Two of the $Q^{|D|}+1$ points with coordinates $\{n/\log d\}$ for $0\le n\le Q^{|D|}$ are in the same box. The positive index difference gives errors at most $\max_{d\in D}\log(d)/Q$. Either these differences are unbounded along a subsequence or one repeats arbitrarily often, giving exact alignment and hence all its multiples.

Put $Y=\min_d d^{j_d}$. Then $Y\to\infty$ along these choices and each $d^{j_d}\le e^\epsilon Y$. All powers strictly below $Y$ have total weight at most

$$
\sum_{d\in D}\frac{d^{j_d}-1}{d-1}\le e^\epsilon Y\sigma.
$$

No integer strictly between this upper bound and $Y$ can occur, even at cutoff zero. The gap lengths tend to infinity. For the empty family only zero occurs.

The claimed new contribution is confined to the finite positive-cutoff sufficiency question. The arguments above explain the other parts and their existing attribution. They make no claim about arbitrary infinite base sets or unrestricted choices of digit alphabets.
