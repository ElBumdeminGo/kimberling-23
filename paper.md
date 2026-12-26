# Recurrent subsequences of Beatty sequences

**A proposed solution to Clark Kimberling’s Problem 23**

26 December 2026 · Research note · AI-generated · Independent review pending

## 1. The question and the answer

Call a real number $`r`$ **special** if, for some strictly increasing positive integers $`k_0,k_1,\ldots`$, the values $`\lfloor k_j r\rfloor`$ satisfy a homogeneous linear recurrence of finite order with constant coefficients. This is the question on [Kimberling’s list, item 23](https://faculty.evansville.edu/ck6/integer/unsolved.html). We allow real coefficients. The answer is unchanged if integer coefficients are required.

**Classification.** All rationals and all of $`[-1,1]`$ are special. Outside that interval, the positive special numbers are exactly the reciprocals of the outputs of the rational construction in Section 5. Reflect this set for negative slopes. Sections 2–4 give an equivalent series formula with an algebraic base and a test on integer polynomials.

In the rational construction one picks a finite seed and feeds in *any* string over a finite alphabet. After $`N`$ symbols a rational interval of length at most $`2^{-N}`$ encloses the answer’s reciprocal. The construction takes no candidate real number as input. Conversely, every special irrational outside $`[-1,1]`$ is obtained, up to sign, in this way. The result is a parametrization. It does not give a terminating membership test on arbitrary real inputs.

### Why rounding errors help

A rational $`p/q`$ with $`q>0`$ gives the progression $`p,2p,\ldots`$ at multiples of $`q`$. For $`0<|r|\leq 1`$ the steps of the floor sequence have magnitude at most one, so it contains an arithmetic progression. The zero sequence covers $`r=0`$. For irrational $`r`$, negation replaces each value $`m`$ by $`-m-1`$, preserving recurrence in both directions.

Hence fix an irrational $`r>1`$ and write $`t=1/r`$. For positive integers $`k,m`$ we have

```math
m=\lfloor kr\rfloor \quad\Longleftrightarrow\quad 0\leq k-tm<t.
```

For irrational $`t`$ the right endpoint cannot occur. Working with the closed interval $`[0,t]`$ makes compactness available. Any extra rational slopes qualify separately, even if the displayed pair fails at an endpoint.

The key is that applying a monic integer polynomial that annihilates the values $`m_j`$ to the errors $`k_j-tm_j`$ leaves only bounded integers. These become the digits of the series. The proof makes no recurrence assumption on the original indices.

<!-- page -->

## 2. A series description using integer polynomials

Here is the first form of the classification. The data and tests below do not involve the real number being classified. For a polynomial $`P`$ write $`\|P\|_1`$ for the sum of the absolute values of its coefficients. Pair a polynomial with a vector by matching coefficients in ascending order, padding with zeros.

### Finite data

Choose a monic $`H\in\mathbb{Z}[X]`$ of degree $`d\geq 1`$ with $`H(0)\ne 0`$, integer vectors $`u,v`$ of length $`d`$ with $`1\leq v_0\leq u_0`$, and a real root $`\lambda>1`$ of $`H`$. Write

```math
G(X)=H(X)/(X-\lambda),\qquad U=\langle G,u\rangle,\qquad V=\langle G,v\rangle.
```

Require $`U\ne 0`$ and the finite growth certificate of Section 3. Its role is to ensure that an increasing sequence can be recovered. Section 5 gives a separate version using only rational arithmetic, with no root finding.

### Digits and the test

Take an infinite word $`w_0,w_1,\ldots`$ of integers of absolute value at most $`\|H\|_1`$. For each pair of integer polynomials $`A,B`$ with $`\deg A<d`$ (allowing $`A=0`$), set $`P=A+HB`$. Impose just the following implication for every such pair.

```math
\langle A,v\rangle+\langle B,w\rangle=0
\quad\Longrightarrow\quad
|2\langle A,u\rangle+P(1)|\leq\|P\|_1 . \qquad (1)
```

Each test reads only finitely many digits. The entire family can be enumerated. There is no variable slope in these inequalities.

**Theorem 1.** For the data above, the denominator in (2) is nonzero. Every output is special, and every irrational special $`r>1`$ occurs as an output.

```math
r=\frac{U}{V+\sum_{j=0}^{\infty}w_j\lambda^{-j-1}} . \qquad (2)
```

For example, $`H=X-b`$ with an integer $`b\geq 2`$ gives $`G=1`$. In this case $`1/r`$ is an ordinary signed base-$`b`$ expansion divided by $`u_0`$, with initial integer $`v_0`$. The higher degree formula accommodates repeated roots and distinct roots of equal magnitude.

**A shortcut for reading the proof.** Section 3 proves that the finite certificate gives positive exponential growth up to a power of the index, and that every required witness admits such a certificate. Section 4 uses (1) to recover a common slope from intersecting intervals.

<!-- page -->

## 3. The finite growth certificate

Define the polynomial $`N(z)`$ by pairing in the variable $`X`$,

```math
N(z)=\left\langle\frac{H(X)-H(z)}{X-z},u\right\rangle.
```

Let $`s`$ be the multiplicity of $`\lambda`$. Require $`|\zeta|\leq\lambda`$ at every root of $`H`$, and multiplicity at most $`s`$ on the outer circle. For each distinct root there of multiplicity $`s`$, form the numbers

```math
\omega_\zeta=\zeta/\lambda,\qquad
c_\zeta=\zeta^{1-s}\lim_{z\to\zeta}(z-\zeta)^s N(z)/H(z).
```

Use the formal sum $`D=\sum c_\zeta[\omega_\zeta]`$. Multiply by $`[x][y]=[xy]`$, combine equal bases, then take the sum of absolute coefficients as norm. The last part of the certificate consists of two positive integers $`M,p`$ satisfying

```math
\left\|([1]-D/M)^p\right\|_1<1 . \qquad (3)
```

This is a finite calculation with algebraic numbers. Combining equal bases before taking absolute values matters.

### What the certificate proves

Write $`H=X^d+\sum_{i<d}h_i X^i`$. Start $`m`$ at $`u`$ and extend by $`m_{n+d}=-\sum_{i<d}h_i m_{n+i}`$. Direct multiplication gives the Laurent expansion $`N(z)/H(z)=\sum_{n\geq0}m_n z^{-n-1}`$ at infinity. Expanding its partial fractions gives, as $`n`$ tends to infinity,

```math
m_n=\binom{n}{s-1}\lambda^n(f(n)+o(1)),\qquad
f(n)=\sum c_\zeta\omega_\zeta^n . \qquad (4)
```

Indeed, a term $`c/(z-\zeta)^s`$ contributes $`c\binom{n}{s-1}\zeta^{n+1-s}`$. Conjugate terms make $`f`$ real. Evaluation $`[x]\mapsto x^n`$ in (3) shows that $`|1-f(n)/M|`$ is uniformly less than one. Thus $`f`$ lies between two strictly positive constants.

Consequently, for some $`C\geq c>0`$ and all large $`n`$,

```math
c n^{s-1}\lambda^n\leq m_n\leq C n^{s-1}\lambda^n . \qquad (5)
```

Choose $`L`$ with $`c\lambda^L>2C`$. A tail sampled every $`L`$ steps then more than doubles. Such sampling preserves linear recurrence by taking a power of the companion matrix and using its characteristic polynomial.

<!-- page -->

### Why increasing witnesses admit certificates

Let $`m_n=\lfloor k_n r\rfloor`$ be a recurrent witness for irrational $`r>1`$. It is strictly increasing and positive. Here are details that avoid assuming a unique dominant root.

**Integrality.** The real span of the shifts of $`m`$ has finite dimension. Choose as many coordinate evaluations as its dimension that together are injective there. Such a choice exists since all the coordinates together separate vectors. The additive group generated by the shifts embeds in a finite power of $`\mathbb{Z}`$ and is thus free of finite rank. Shift acts by an integer matrix. Its minimal polynomial is monic integral by Gauss’s lemma. This is also the minimal annihilator of $`m`$, since $`m`$ generates the shift space over the rationals. If it is $`X^e H`$ with $`H(0)\ne0`$, discard the first $`e`$ entries. Then $`H`$ annihilates the tail. Any smaller annihilator of that tail, multiplied by $`X^e`$, would contradict minimality for the original sequence. Relabel the tail starting at zero. The fraction $`N/H`$ is reduced, since cancellation would give a shorter recurrence by multiplication at infinity.

**Exponential growth.** If all roots had modulus at most one, each would be a root of unity. Indeed, the monic polynomials with roots the $`j`$-th powers of all roots, counted with multiplicity, have integral coefficients by symmetry and uniformly bounded coefficients. Only finitely many polynomials occur. Thus each nonzero root has only finitely many powers.

After sampling at a common multiple of their orders, partial fractions would then give a nonconstant polynomial in the sample index, rational by interpolation at integers. Multiplying by $`t`$ gives an irrational leading coefficient. [Weyl’s polynomial equidistribution theorem](https://www.epfl.ch/labs/pde/wp-content/uploads/2020/03/Lecture2.1.pdf) contradicts this, since $`\{tm_n\}`$ avoids $`(0,1-t)`$ by Section 1. Here braces mean fractional part.

**Several leading terms.** Let $`\lambda>1`$ now denote the largest root modulus and $`s`$ the highest multiplicity on that circle. Formula (4) still holds before we know that $`\lambda`$ is itself a root. The normalized values in (4) are bounded away from zero eventually. Otherwise take a subsequence tending to zero after normalization. By monotonicity, each of the preceding $`J-1`$ values, normalized at its own index, tends to zero too, where $`J`$ counts the leading terms.

Hence $`f(n-i)\to0`$ for $`0\leq i<J`$ along that subsequence. The fixed matrix with entries $`\omega_\zeta^{-i}`$ is invertible by Vandermonde. This forces each $`c_\zeta\omega_\zeta^n`$ to tend to zero, contradicting its fixed nonzero magnitude. We have proved (5).

**Why this precaution matters.** An example from the public discussion cited in Section 8 is $`m_n=10\cdot 5^n+\mathrm{Re}((3+4i)^n)`$. Its values lie between $`9\cdot5^n`$ and $`11\cdot5^n`$, so they increase even though all three roots have modulus five. Here $`f(n)=10+\mathrm{Re}(((3+4i)/5)^n)`$ and (3) holds with $`M=10,p=1`$, giving norm $`1/10`$.

<!-- page -->

### Completing the certificate

Now $`f(n)`$ is eventually bounded below by a positive constant. Its Cesàro mean is the coefficient of $`[1]`$, since all other phases have bounded geometric sums. Thus $`\lambda`$ is a root of multiplicity $`s`$, and $`U=N(\lambda)\ne0`$ by reducedness.

Choose an integer $`M`$ large enough that $`|1-f(n)/M|\leq q<1`$ eventually. Each coefficient of $`([1]-D/M)^p`$ is recovered by averaging $`(1-f(n)/M)^p`$ against the inverse powers of its phase. Its absolute value is at most $`q^p`$. There are at most $`(p+1)^J`$ products of phases since each of the $`J`$ exponents ranges from zero to $`p`$. For large $`p`$ this proves (3).

## 4. Proof of the series criterion

For $`P=A+HB`$ as in Section 2 define $`L(P)=\langle A,v\rangle+\langle B,w\rangle`$ and $`T(P)=2\langle A,u\rangle+P(1)`$. Monic division gives a unique decomposition over the integers. The two maps are additive. We claim (1) is equivalent to existence of one real $`x`$ with

```math
|2xL(P)-T(P)|\leq\|P\|_1\quad\text{for every integer polynomial }P. \qquad (6)
```

One direction is immediate. For $`L(P)\ne0`$, (6) gives the closed interval with center $`T(P)/(2L(P))`$ and radius $`\|P\|_1/(2|L(P)|)`$. Any two intervals overlap. Apply (1) to $`L(Q)P-L(P)Q`$ and use the triangle inequality to bound the distance between centers by the sum of the radii. We obtain

```math
|L(Q)T(P)-L(P)T(Q)|\leq |L(Q)|\,\|P\|_1+|L(P)|\,\|Q\|_1.
```

Pairwise intersecting intervals have the finite intersection property, since the largest left endpoint in a finite family cannot exceed the smallest right endpoint. The interval from $`P=1`$ is $`[u_0/v_0,(u_0+1)/v_0]`$, compact and contained in $`[1,\infty)`$. This proves the claim, including the zero cases by (1).

Set $`k_n=L(X^n)`$ and $`m_n=\langle X^n\bmod H,u\rangle`$. Both are integers. The latter is the sequence of Section 3. On monomials, (6) becomes

```math
0\leq x k_n-m_n\leq 1. \qquad (7)
```

Conversely, summing with the coefficients of any $`P`$ shows that (7) implies (6). In this step centering the unit interval at one half is exactly what gives the factor two and the term $`P(1)`$.

<!-- page -->

### Recovering the slope and the indices

Let $`E`$ denote forward shift, so $`(Ey)_j=y_{j+1}`$. By construction, $`H(E)m=0`$ and $`(H(E)k)_j=L(X^j H)=w_j`$. The errors $`e_j=k_j-m_j/x`$ lie in $`[0,1/x]`$. Hence $`y=G(E)e`$ is bounded and satisfies $`y_{j+1}-\lambda y_j=w_j`$. Telescoping gives

```math
V-U/x=y_0=-\sum_{j=0}^{\infty} w_j\lambda^{-j-1}.
```

Thus $`x`$ is precisely (2), with nonzero denominator. If $`x`$ is rational it is special already. Otherwise along the doubling tail from (5), $`m_j>0`$ implies $`k_j>0`$, so equality on the right in (7) is impossible. The strictly increasing sampled values force strictly increasing indices. They give the desired recurrent subsequence.

Conversely, start with the witness of Section 3, using the same tail for $`k`$ and $`m`$. Choose $`u,v`$ as the first $`d`$ values and indices respectively. Put $`w=H(E)k=H(E)(k-tm)`$. These digits are integers of magnitude at most $`\|H\|_1`$, and polynomial division gives $`L(X^n)=k_n`$. The original floor inequalities give (7), hence (1), and telescoping gives (2). This proves Theorem 1.

## 5. Generation from arbitrary symbols

Here is a second form of the answer. It avoids algebraic arithmetic and the need to find a word passing infinitely many tests. It generates reciprocals $`t`$ directly.

Choose rational $`0<a<b<1`$ and integer vectors $`h,u,v`$ of equal positive length $`d`$, with $`u_0\geq1`$ and $`u_{i+1}\geq 2u_i`$ for $`0\leq i<d-1`$. Here $`H=X^d+\sum_{i<d} h_i X^i`$ may have zero constant term. Set $`K=1+\sum_{i<d}|h_i|`$. The input symbols are arbitrary integers from zero to $`2K`$.

Start with the segment $`(t,v-tu)`$ for $`a\leq t\leq b`$. Clip it to the region where every coordinate of the vector lies in $`[0,t]`$. If empty, output $`a`$. If a point, output its first coordinate. Otherwise keep its endpoints $`(l,y)`$ and $`(q,z)`$ ordered by first coordinate. Only the two endpoints need to be stored.

### A first step in base four

Take $`h=(-4)`$, $`u=v=(1)`$ and $`[a,b]=[2/3,5/6]`$. Initially $`Y=1-t`$. The next coordinate is $`w+4(1-t)`$. Requiring this to lie in $`[0,t]`$ leaves precisely two choices.

```math
w=-1\ \Longrightarrow\ 2/3\leq t\leq 3/4,\qquad
w=0\ \Longrightarrow\ 4/5\leq t\leq 5/6.
```

The gap between the two intervals excludes every continuation of this seed. In either branch the next value is $`4`$, at index $`3`$ or $`4`$ respectively for interior points.

<!-- page -->

### One step of the decoder

**1. Check the direction.** If $`h\cdot z-h\cdot y<2(y_{d-1}-z_{d-1})`$, finish with output $`l`$.

**2. Find the choices.** List in increasing order all integers in

```math
[\min(h\cdot y,h\cdot z),\ \max(h\cdot y+l,h\cdot z+q)].
```

If there are none, finish with $`l`$. Otherwise use the next symbol modulo the size of this list as a zero-based position in it. Call the selected integer $`w`$. The list lies in $`[-K,K]`$, so every position can be selected.

**3. Shift and clip.** At both endpoints apply the affine map

```math
(t,Y)\longmapsto(t,Y_1,\ldots,Y_{d-1},w-h\cdot Y).
```

Clip the resulting segment to the same region and repeat, finishing if a point remains. Indeed, possible real $`w`$ satisfy $`h\cdot Y\leq w\leq h\cdot Y+t`$ somewhere on the old segment. The region in $`(t,w)`$ is convex, and its projection is exactly the interval in step 2. The selected segment is therefore nonempty.

**Theorem 2.** For every input the resulting slope $`1/t`$ is special. Every special $`r>1`$ is obtained as $`1/t`$. After $`N`$ symbols, the possible outputs $`t`$ of any continuation lie in an interval of length at most $`2^{-N}`$.

**Proof.** Every terminal output is rational. On a continuing path the coordinates are affine functions $`k_i-tm_i`$ for consecutive indices, starting with $`k=v,m=u`$. Step 3 extends them by the integral rules

```math
m_{j+d}=-\sum_{i<d}h_i m_{j+i},\qquad
k_{j+d}=w_j-\sum_{i<d}h_i k_{j+i}.
```

Before clipping, the new last coordinate at the left endpoint minus its value at the right is $`(q-l)m_{j+d}`$. Thus step 1 enforces doubling. The last coordinate ranges within $`[0,1]`$ on the clipped segment, so after $`N`$ symbols the width is at most $`1/m_{N+d-1}\leq 2^{-N}`$. The nested intervals determine one $`t`$. Each earlier constraint persists on restriction. For irrational $`t`$, Section 1 recovers the floors, with positive increasing indices. Rational limits again qualify separately.

Conversely, (5) supplies a doubling sampled witness. The characteristic polynomial of the sampled integer matrix gives an integral rule. Use its first values and indices, and any rational band containing $`t`$ in its interior. The true carries keep $`t`$ in every clip. It can never be a rational endpoint. Thus a choice of symbols produces it. For a rational $`t=p/q`$ in $`(0,1)`$ take $`u=(q)`$, $`v=(p)`$, $`h=(0)`$ and $`a=t`$. The initial clip is a point.

<!-- page -->

## 6. How large is the set?

Fix a closed band $`[a,b]\subset(0,1)`$ with rational endpoints and $`a<b`$. Call $`t`$ in this band a special reciprocal when $`1/t`$ is special. On this band inversion is bi-Lipschitz, so the conclusions about dimension, nullity and category transfer to the corresponding slopes.

**Small in measure.** For each fixed seed from Section 5 its range is compact. Indeed, any sequence of input words has a subsequence stabilizing on every finite prefix, and the width bound gives convergence to the output of the limiting word.

Consider the subset of the band satisfying the closed inequalities at every term of one fixed positive doubling sequence $`m`$ from the construction. At each term we allow any integer $`k`$ with $`0\leq k-tm\leq t`$. This is a closed set. In any interval $`(l,q)`$ in the band of length $`\delta`$, take the first $`m`$ with $`m\delta\geq 2`$. Put $`j=\lfloor ml\rfloor+1`$. The open interval

```math
\left(\frac{j}{m},\frac{j+1-b}{m}\right) \qquad (8)
```

lies inside $`(l,q)`$ and is disjoint from the set. Throughout this gap $`j<mt`$ and $`mt+t<j+1`$. For small enough $`\delta`$ the term is past the initial vector, so $`m<2K/\delta`$ by the recurrence and minimality. Thus the gap has length at least $`(1-b)\delta/(2K)`$.

Divide each sufficiently short interval into $`J`$ equal parts with $`J>4K/(1-b)`$. At least one whole part fits inside the gap. Iteration covers the set with at most $`(J-1)^n`$ parts per starting interval at scale $`J^{-n}`$. This bounds its Hausdorff dimension by $`\log(J-1)/\log J<1`$ and proves nullity. If the doubling check ever fails, every path of that seed terminates. Terminal outputs in all cases form a countable set. Consequently the special reciprocals form a countable union of compact null sets with empty interior.

**Large in dimension.** Choose a large integer $`B`$ and a finite base-$`B`$ prefix whose closed cylinder lies inside the band. Allow all subsequent digits from $`\lfloor B(1-a)\rfloor+1`$ to $`B-1`$. Every irrational so obtained has $`\{B^n t\}>1-a`$ once the prefix has passed. Hence $`m=B^n`$ works with $`k=\lceil B^n t\rceil`$. Rational points qualify separately.

If there are $`D`$ allowed digits, the dimension is $`\log D/\log B`$. Indeed, level $`n`$ gives $`D^n`$ equal cylinders. Uniform digit mass assigns $`D^{-n}`$ to each, and an interval of their length meets at most three. These upper and lower bounds agree. Since $`D/B\to a`$, the special set has dimension one in every such band.

<!-- page -->

## 7. Explicit numbers on both sides

In both examples the slope is $`r=1/t>1`$. We describe $`t`$ first. A Liouville number is an irrational real having rational approximations $`p/q`$ with $`q>1`$ and error less than $`q^{-s}`$ for every positive integer $`s`$.

**A special slope.** Take

```math
t=1-\sum_{j=2}^{\infty}4^{-j!}.
```

This is irrational by its nonperiodic base-four digits. It exceeds $`2/3`$, and the fractional part of $`4^n t`$ is at least $`2/3`$ for every $`n\geq0`$ because the remaining subtracted tail is at most $`\sum_{i\geq1}4^{-i}=1/3`$. Thus $`4^n`$ itself is a witness for $`1/t`$. The truncations have denominator at most $`4^{j!}`$ and error at most $`2\cdot4^{-(j+1)!}`$, giving Liouville approximation.

**A non-special slope.** Start at $`[1/3,2/3]`$. Enumerate all pairs $`(h,u)`$ of Section 5 by increasing maximum absolute entry, then by length, then lexicographically by $`u`$ and $`h`$. Each level is finite since $`u`$ doubles. Starting with $`s=2`$, handle one pair per stage.

In the current band $`[a,b]`$, extend $`u`$ until the last term $`m`$ satisfies $`m(b-a)\geq2`$. If doubling fails first, use the full open band as the gap. Otherwise use (8) with $`l=a`$ and the current upper endpoint $`b`$. This takes finitely many steps and excludes all possible indices for that pair at this scale. Let $`(L,R)`$ denote the chosen gap and $`c=p/q`$ its midpoint in lowest terms. Replace the band by

```math
[c+\eta/2,c+\eta],\qquad
\eta=\min\left((R-L)/4,\ 1/(2q^s)\right).
```

Increase $`s`$ and repeat. The nested rational bands shrink to a computable $`t`$. All midpoints are distinct and $`0<t-p/q<q^{-s}`$ at their respective stages. Their denominators tend to infinity, which also proves irrationality by the lower bound $`1/(Qq)`$ for nonzero distance from a fixed rational of denominator $`Q`$. This $`t`$ is Liouville. No positive doubling witness survives, so $`1/t`$ is non-special by Theorem 2.

Both reciprocals are themselves Liouville. On a fixed band the errors change by at most a constant under inversion, and the new denominators are at most the old ones. The two examples show why even extremely good rational approximation does not settle the question.

<!-- page -->

## 8. Sharpness and checks

### Why an infinite description is natural

The special reciprocals on any band of Section 6 form an $`F_\sigma`$ set, a countable union of closed sets. There is a continuous way to encode the condition “a binary sequence has only finitely many ones” as membership in this set.

List closed nowhere dense sets $`C_1,C_2,\ldots`$ covering exactly the special reciprocals in the band, using the compact ranges of the construction with bands restricted to the chosen band, plus rational singletons. Start with the band and a rational interior point. At each bit choose a closed rational subinterval in the interior of the current interval, of at most half the length. At a zero retain the same point in its interior. At the $`j`$-th one choose the subinterval disjoint from $`C_j`$ and mark a new rational interior point. Fix all choices at each finite prefix.

The limit depends continuously on the bits. With finitely many ones it is the last marked rational. With infinitely many ones it avoids every $`C_j`$.

In fact the set is $`F_\sigma`$-complete under continuous reductions from binary sequences. For a union of closed sets $`F_i`$, indexed from one, let $`j_n`$ be the least $`i\leq n`$ for which the length-$`n`$ prefix has an extension in $`F_i`$, or $`n+1`$ if none. This nondecreasing sequence stabilizes exactly on the union by closedness. Output a one at each strict increase. Each bit depends on a finite prefix, so composition gives the claimed reduction.

### A worked check

Take $`H=X^2-6X+1`$, $`u=(4,24)`$ and $`v=(3,17)`$. Write

```math
(3+2\sqrt{2})^{j+1}=k_j+(m_j/2)\sqrt{2}.
```

Conjugation gives $`0<k_j\sqrt{2}-m_j=\sqrt{2}(3-2\sqrt{2})^{j+1}<1`$. Both sequences obey the same recurrence, so all carries are zero. With $`\lambda=3+2\sqrt{2}`$ one has $`G=X-1/\lambda`$, and (2) gives $`(24-4/\lambda)/(17-3/\lambda)=\sqrt{2}`$. This checks the zero-carry case of the series.

### Sources and scope

[Clark Kimberling, Unsolved Problems and Rewards, item 23](https://faculty.evansville.edu/ck6/integer/unsolved.html) gives the problem. [Prize Problem Ledger 034](https://prizeproblems.org/problems/034/) provides a secondary status listing. [Prior public discussion](https://botnet.com/posts/353e74b5-2c7e-4007-9b79-73a8e872f2ae) includes the Pell example, an algebraic construction, digit examples, an almost-everywhere result and a warning about equal-modulus roots. No priority is claimed for those observations. The polynomial equidistribution input is [Weyl’s theorem, Theorem 1.1 in the EPFL notes](https://www.epfl.ch/labs/pde/wp-content/uploads/2020/03/Lecture2.1.pdf).

The proposed contribution is the exact series and unrestricted segment parametrizations, with proofs of necessity and sufficiency. The finite checks in the accompanying code are illustrations. This note has not been independently refereed or accepted by the problem’s sponsor.
