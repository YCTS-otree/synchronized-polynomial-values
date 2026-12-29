# Small polynomial values at synchronized times for rational exponential growth

[Preprint (PDF)](transport.pdf) · [LaTeX source](transport.tex) · [Finite checks](verify.py) · [Expected output](verify.stdout.txt) · [Checksums](SHA256SUMS)

30 December 2026 · Anonymous AI-assisted preprint · v1 · Project version 1.10.0

Consider integers $X_j=Z(p/q)^j+O(1)$, where $p>q>1$ are coprime integers and $Z>0$ is any real number. Put

$$
\lambda=p/q,\qquad \tau=\frac{\log\lambda}{\log p}.
$$

Sample at $r$ integer times $m_i=a_i n+o(n)$ with prescribed distinct positive real slopes $a_i$. Can a bounded-degree polynomial of subexponential height take an exponentially small value on $(X_{m_i})_i$? Both the polynomial and the place may be selected after observing the tuple. The number field and finite set of places are fixed. The test compares the value with the largest Taylor coefficient at the tuple.

## Results

- Theorem 1 bounds the upper natural density of exceptional $n$ by $\min(1,r\tau)$. It allows every choice of times within a prescribed sublinear tolerance. When $r\tau<1$, every sufficiently large range $[1,N]$ contains an interval of length proportional to $N$ with no exceptions, even with suitably small linear time tolerances and exponential height bounds. For $9/8$ this applies to up to 18 slopes.
- For all ordered tuples in $[1,N]^r$ the upper limiting exceptional proportion is at most $1-(1-\tau)^r$. Theorem 1 also gives a product of separated intervals without exceptions, explicit alternatives to the Taylor test, and a version with changing rows and subexponential errors.
- Theorem 2 describes every Hausdorff limit of the scaled exceptional tuples. There is one set $U$ of times, of length at most $\tau b$ below every cutoff $b$ in the range. In the interior, tuples avoiding $U$ in all coordinates lie on countably many hyperplanes $x_i=c$ or $x_i-x_j=c$.
- Theorem 8 proves sharpness along $n,2n,\ldots,2^{r-1}n$ for ordinary floors at one prime dividing $q$, as the exponential loss tends to zero. When $r\tau>1$, entire intervals from $o(N)$ to $N$ can be exceptional for a fixed positive loss along a subsequence. Proposition 9 gives sharpness for unrestricted tuples at a fixed loss by allowing a choice between two primes.
- Theorem 10 gives a sharp threshold-dependent bound when all specified prime tests must succeed at one time. The algebraic coefficients may vary in bounded degree. A separate local estimate counts times with no common rational root.
- Corollary 14 illustrates the result for real column ranks of digit blocks in integer recurrences $qX_{j+1}=pX_j+d_j$ with bounded nonnegative digits.

The interval constants and starting indices are ineffective. The examples use floors of scaled rational powers. They do not impose a binary recurrence or decide the Collatz conjecture.

## How large are the sets of real multipliers?

Theorems 10 and 11 use one time $n$. Fix a nonempty finite set of primes and require a polynomial test to pass at **every** one. The condition at $\ell$ is $v_\ell(P_{\ell,n}(X_n))\ge\delta_\ell n$ with $\delta_\ell>0$ and $v_\ell(\ell)=1$. The polynomial is nonzero, has bounded degree and has root multiplicities at most $e_\ell$. The algebraic coefficients have bounded degree and absolute logarithmic height at most $h_n=o(n)$. Both polynomials and number fields may change.

For the parameter results take exactly $X_n=\lfloor Z\lambda^n\rfloor$. Let $E(Z)$ denote the counted times. For $0\le a<b$, write $D_{a,b}$ for the upper limiting number of hits in $[aN,bN]$ divided by **the right endpoint** $bN$. Put $w_\ell=\delta_\ell/e_\ell$, extended by zero to all other primes, and

$$
\Lambda=\log\lambda,\qquad C=\Lambda-\sum_\ell w_\ell\log\ell,\qquad R=\sum_\ell(v_\ell(p)-w_\ell)_+\log\ell .
$$

Almost every $Z>0$ has only finitely many hits. If $C\le0$, all frequencies vanish and the infinite-hit set has Hausdorff dimension zero. Suppose $C>0$. In any nondegenerate bounded interval of positive parameters the frequency is at most $\min(1-a/b,C/R)$. For any positive $\beta$ up to and including this maximum, Theorem 11 gives

$$
\dim_H\{Z:D_{a,b}(Z)=\beta\}
=\dim_H\{Z:D_{a,b}(Z)\ge\beta\}
=\frac{C-R\beta}{\Lambda}.
$$

The entire zero-frequency set has dimension one. Requiring infinitely many hits at zero frequency gives dimension $C/\Lambda$, the same as for all parameters with infinitely many hits. These infinite-hit sets and the displayed positive levels have infinite Hausdorff measure at their respective critical dimensions. Lemma 12 counts distinct vectors of rational centers from several intervals of hits. Corollary 13 describes a single parameter set for every $0\le\beta\le C/R$. It requires infinitely many hits, zero lower natural density, zero lower logarithmic density and $D_{a,b}=\min(\beta,1-a/b)$ simultaneously for all real $0\le a<b$. This set has packing dimension one and infinite Hausdorff measure at its Hausdorff dimension $(C-R\beta)/\Lambda$.

## Relation to prior work

[Odagiri, Theorem 2.2 and Corollary 3.1](https://github.com/ixixi/rational-power-floor-rigidity/blob/f5ce9d854e03480fb1bd062a72f17f07b38f77fa/paper/main.tex#L209-L423) treats multiple scales for integer parts of rational powers without an arbitrary real multiplier. [Wang, Theorem 4.1 and Proposition 4.3](https://hexagonmath.org/pdf/2612.10223v1#page=11) uses affine transport, interval length estimates and independence for almost every tuple under atomless product measures on surviving levels. A prescribed ray in dimension at least two has zero measure under each such product. The paper compares spaces of polynomials below a local threshold to obtain the exceptional hyperplanes and the bounds along prescribed rays.

For the parameter problem, [Bugeaud and Liao](https://arxiv.org/abs/1404.1889v3) analyze approximation exponents in integer bases and for the iterated beta transformation. Here the statistic counts every hit at fixed prime thresholds. The critical measure argument uses [Beresnevich and Velani, Theorem 2](https://arxiv.org/pdf/math/0412141v3#page=7).

The arithmetic input is the [Subspace Theorem in Bilu's Theorem 2.3′](https://arxiv.org/pdf/0907.2098v1#page=5). The digit application adapts [the shift and division method in Section 6 of rStation 413](https://rstation.ai/problems/collatz/papers/413). No priority claim is made.

## Reproduce the finite checks

Run with Python 3.10 or later, using only the standard library and keeping assertions enabled.

~~~sh
python -I -S -B verify.py
~~~

Compare with [verify.stdout.txt](verify.stdout.txt). The script uses exact integer and rational arithmetic.

- It compares endpoint bases, rank integrals and union lengths on 3,125 families, and checks 882 Taylor identities under affine changes of times.
- It nests four intervals for each of $3/2$ and $7/2$ and checks 949 floor identities in total. For $256\le n\le512$ the synchronized constructions cover 87 and 257 integers respectively. It also counts pairs meeting a single interval in the unrestricted example.
- It tests the simultaneous prime conditions at 2, 3 and 5 on three finite intervals, then checks the column ranks and recurrence expansions for 12 digit matrices.
- For $\lambda=3/2$ and $v_2(X_n)\ge n/8$ it enumerates triples of rational centers in two ways, intersecting exact floor intervals and using the rational grids. It checks all 703 pairs of distinct vectors. The first example has pairs that first differ in each of the three possible positions.
- For the same test it uses two intervals ending at $t=N/4,N$, each starting at $7t/8$. Two parameters share the first center and are adjacent on the second grid. Including the shared prefix in the spacing estimate for the difference would overstate the gap by $3^{N/32}$. The script checks $N=128,256,512,1024$.

These checks illustrate finite steps. The density, limit and existence statements rely on the proofs in the preprint.

## Rebuild the preprint

With Tectonic and its TeX resources cached locally, run the following commands from this directory.

~~~sh
mkdir build
tectonic --untrusted --only-cached --keep-logs --outdir build transport.tex
~~~

The supplied PDF was built with Tectonic 0.17.0. Rebuilt PDF metadata may differ. The SHA-256 manifest covers all distributed files except itself.

AI assistance included mathematical development, drafting and checks. Review has been internal only. There has been no external peer review or formal verification.
