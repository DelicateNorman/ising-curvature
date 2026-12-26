# Critical Ising magic: a growing band of modes

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
*Proposed problem and partial result for review. Equal contributions.*

## 1. Which limit?

A fourth moment of Pauli expectations measures departure from a stabilizer state. Near the critical point of the Ising chain its logarithm contains a large contribution proportional to length. Comparing two sizes at the same coupling removes that term. Can the quadratic response of this difference be obtained directly from the lowest fermion modes?

Rajabpour [1, (3.9), (3.14), Appendix D] gives a candidate value from boundary conformal perturbation theory, conditional on a sector prescription and regular expansion. The finite systems there are too small to distinguish two rather different extrapolations. Here we ask about **taking the coefficient first** at every finite size. Pointwise convergence of a crossover function would not justify this interchange.

We derive the candidate integral from lattice modes with a cutoff that goes to infinity with system size. The proof uses a circular ensemble sampled exactly at twice as many sites as particles. In this regime the roots can fold a Fourier mode back into the occupied band. In particular a product of all particle positions squared has nonzero mean. We control these effects for a growing number of modes.

The open step is to include **the entire band**. Even though each high mode has a small angle derivative, products of many minors have to be controlled together. No finite-size correction exponent for the full chain is assumed here.

The analytical result is in Sections 2–12. Section 13 gives a separate enclosure of the integral. The small rings in Section 14 serve as normalization checks, not extrapolation data.

\newpage

## 2. Observable and question

Take even $N\ge4$ with periodic boundary conditions. In the ground state of even $\prod Z_j$ parity for
$$
 H_N(\lambda)=-\sum_{j=0}^{N-1} Z_j-\lambda\sum_{j=0}^{N-1} X_jX_{j+1},
 \qquad \lambda=e^{-x/N},
$$
use the natural logarithm and put
$$
 Q_N(x)=2^{-N}\sum_{P\in\{I,X,Y,Z\}^{\otimes N}}
             |\langle P\rangle|^4,\qquad M_N(x)=-\log Q_N(x).
$$
Thus $M_N$ is the second stabilizer Rényi entropy. Write
$$
 b_N=[x^2]\log Q_N(x),\quad
 c_N=[x^2](2M_N(x)-M_{2N}(2x))=4b_{2N}-2b_N .
$$
Here $[x^2]$ is **half** the second derivative at zero. In particular the larger ring uses the same microscopic coupling.

For $0<r,t<1$, let $A=\sqrt{(1-r^2)(1-t^2)}$, $D=|1-rt e^{i\phi}|$ and use angle brackets below for the uniform average over $\phi\in[0,2\pi]$. Set
$$
 c_*=\frac{2}{\pi^2}\int_0^1\int_0^1
 \left\langle \frac3{AD}+\frac1{A(A+D)}-\frac1{D^2}
 \right\rangle dr\,dt .
$$
**Question.** Does $c_N\to c_*$ through even $N$?

**Partial theorem.** Keep the first and last $K$ angle variations in the occupied band as defined in Section 3, obtaining $b_N^{(K)}$. If
$$
 K=K(N)\longrightarrow\infty,\qquad K^{17}/N\longrightarrow0,
$$
then $b_N^{(K)}\to c_*/2$, so the corresponding step coefficient tends to $c_*$. This also holds in the iterated order $N\to\infty$ then $K\to\infty$. The power 17 is only a sufficient bound.

\newpage

## 3. From strings to a rotating determinant

We include the normalization in the free-fermion correspondence [2]. Use Majoranas $a_j,b_j$ given by $X_j,Y_j$ with all earlier $Z$'s prepended. The even-sector Hamiltonian is $i\sum a_j(b_j-\lambda b_{j-1})$ with an antiperiodic wrap. Real singular value decomposition reduces it to independent positive couplings $i\sigma a'b'$. The vacuum continues from $\lambda=0$ with no zero singular value, hence stays even. Its cross correlation $-i\langle a b^{\mathsf T}\rangle$ is the orthogonal polar factor; within either type different sites have zero contraction.

The Majorana monomials enumerate Pauli strings up to phases (the change of generators is invertible). Wick contraction gives zero unless both types occur equally often, then a minor up to phase. Transposition preserves the sum over all minors. Use the transposed polar factor $G$, with symbol
$$
 \frac{1-\lambda e^{iq_k}}{|1-\lambda e^{iq_k}|},
 \qquad q_k=2\pi(k+1/2)/N,\quad 0\le k<N.
$$
Interlace the rows of $I,G$ in that order and divide by $\sqrt2$. The maximal minors select all minors of $G$ once, by expanding on identity rows. Thus the sum of fourth powers of their moduli is $2^{-N}Q_N$.

Use normalized Fourier columns $e^{iq_k j}/\sqrt N$. Put $z_j=e^{i\pi j/N}$ on the doubled ring. Multiplying odd rows by $i$, removing $e^{i\pi j/(2N)}$ from row $j$ and a phase from each column gives
$$
 \Psi_{jk}=\frac{z_j^k}{\sqrt{2N}}
 (\cos\theta_k-i(-1)^j\sin\theta_k),\qquad
 2\theta_k=\arctan\!\left(\tanh\frac{x}{2N}\cot\frac{q_k}2\right).
$$
Indeed $i e^{-iq_k/2}$ times the symbol has phase $2\theta_k$. For $1\le K\le N/2$, freeze $\theta_k=0$ unless $k<K$ or $k\ge N-K$. Define $b_N^{(K)}$ by the log of this fourth-power sum. At $K=N/2$ it equals $b_N$.

\newpage

## 4. A finite curvature formula

Let $S$ be an $N$-subset of the $2N$ roots with probability proportional to $|\Delta(S)|^4$, where $\Delta$ is the Vandermonde. This is precisely the law weighting the minors at $x=0$. For $V=(z^k)_{z\in S,0\le k<N}$ write
$$
 L=V^{-1}\operatorname{diag}(z^N)V,\quad T=\operatorname{diag}(t_k),
 \qquad t_k=\theta'_k(0)=\frac1{4N}\cot\frac{q_k}2
$$
on retained columns, zero otherwise. With $\bar k=N-1-k$, we have $t_{\bar k}=-t_k$ and $L_{\bar k,\bar l}=\overline{L_{kl}}$: conjugating $V$ reverses columns up to row phases, and $z^N$ is real.

The determinant divided by its critical value is
$$
 R=\det(\cos\Theta-iL\sin\Theta),\qquad
 \Theta=\operatorname{diag}(\theta_k).
$$
Conjugation reverses both indices inside the determinant, so $R$ is real, and it starts at one. Each angle is odd in $x$. Expansion at zero yields
$$
 \log R=-ix\,\operatorname{tr}(LT)
 +\tfrac12 x^2[-\operatorname{tr} T^2+\operatorname{tr}((LT)^2)]+O(x^3).
$$
A common rotation by $\pi/N$ preserves the ensemble and negates the diagonal of $L$. Therefore the mean linear coefficient is zero, and expanding $\log\mathbb E R^4$ gives
$$
 b_N^{(K)}=-2\sum_k t_k^2
 -8\mathbb E[(\operatorname{tr}LT)^2]+2\mathbb E\operatorname{tr}((LT)^2).
$$
In particular the middle term is nonnegative: the trace is purely imaginary. Controlling the last two terms jointly is the major issue with large $K$.

\newpage

## 5. Generating functions at the two ends

Write $e=\prod_{z\in S}z$, $P(v)=\prod_{z\in S}(1-vz)$ and $\bar P(u)=\prod_{z\in S}(1-u/z)$. Bars on series conjugate the coefficients only. Define two arrays by
$$
 C(u,v)=\frac{\bar P(u)}{P(v)(1-uv)},\qquad
 B(u,v)=\frac{1-\bar P(u)/\bar P(v)}{u-v}.
$$
Subscripts $kl$ extract $[u^k v^l]$. For $0\le k,l<K$,
$$
 L_{kl}=(-1)^{N+1} e C_{kl},\qquad L_{k,\bar l}=B_{kl}.
$$
Indeed $L$ multiplies a polynomial by $z^N$ and interpolates the result at $S$. Put $W(u)=\prod_{z\in S}(u-z)=(-1)^Ne\bar P(u)$. The quotient on dividing $u^{N+l}$ by $W(u)$ is
$$
 \sum_{j=0}^l u^{l-j}[v^j]\,P(v)^{-1}.
$$
Summing the low coefficients of the remainder against $v^l$ gives the first formula. For the second, $z^{2N-1-l}=z^{-1-l}$ on the grid. The degree $<N$ polynomial taking values $1/(z-v)$ on $S$ is exactly $B(u,v)$.

Only pair products are required. Two entries from the same diagonal block bring in $e^2$ or its conjugate, whereas opposite diagonal blocks bring no such factor. The off-diagonal blocks enter through $B_{kl}\overline{B_{lk}}$, with the indices **exchanged**.

We next establish a quantitative comparison for the needed ratios of polynomials. It is essential that only four factors occur at a time; we do not need estimates for arbitrary observables of growing degree.

\newpage

## 6. A discrete circular ensemble estimate

Take at most four separate formal variables and set
$$
 f(z)=\prod_i(1-y_i z^{s_i})^{\epsilon_i},
 \qquad s_i,\epsilon_i\in\{-1,1\}.
$$
Allow at most two denominator and two numerator factors. Let $F=\prod_{z\in S} f(z)$. Denote by $\mathcal G F$ the expectation with the power sums $p_j=\sum z^j$ in $\log F$ replaced for $j>0$ by independent circular complex Gaussians of variance $j/2$, with $p_{-j}=\bar p_j$. Thus
$$
 \mathcal G F=\prod_{i<j:\,s_i=-s_j}(1-y_i y_j)^{-\epsilon_i\epsilon_j/2}.
$$
Work modulo total degrees above $d\ge1$. Write $\|\cdot\|$ for the sum of absolute coefficients through $d$, and for matrices use the maximum row sum of these norms. All products are submultiplicative. Write $h=d+1$. The Gaussian expression has norm $O(h^4)$, by at most four pair factors and the binomial series. Each of $f,1/f$ has norm $O(h^2)$ including the Laurent index.

**Lemma.** Uniformly for $h^{10}/N$ sufficiently small,
$$
 \|\mathbb E F-\mathcal G F\|=O(h^{14}/N),\qquad
 \|\mathbb E(e^2 F)\|=O(h^{15}/N).
$$
Conjugation also covers the opposite twist. The exponents are deliberately loose.

**Proof strategy.** First compare an untwisted finite Pfaffian with the infinite-size limit, keeping the center of its frequency interval intact. Only the two distant ends need quantitative estimates. A twist translates the interval; peeling off two rows and columns reduces the remaining calculation to the same estimates.

\newpage

## 7. The finite Pfaffian

Use $m=N$ or $N-1$ particles and let $\mu$ be normalized counting measure on the $2N$ roots or uniform circle measure. For half-integers $a,b$ in $I_m=[-m+1/2,m-1/2]$, in increasing order, put
$$
 H(f)_{ab}=(b-a)\int z^{a+b} f(z)\,d\mu(z).
$$
Then the normalized generating function is $\operatorname{Pf}H(f)/\operatorname{Pf}H(1)$. Indeed take the determinant with successive column pairs $(z_i^a,a z_i^a)$ indexed by the particles. Factoring powers and using the confluent Vandermonde gives
$$
 \prod_i z_i^{-2m+2}\prod_{i<j}(z_j-z_i)^4=|\Delta|^4.
$$
The choice of half powers cancels. Integrating pairwise gives $m!\operatorname{Pf}H(f)$ by antisymmetrization. At $f=1$ only the opposite pairs survive, with Pfaffian $(2m-1)!!$ in either measure.

Write $H(1)^{-1}H(f)=T+E$ (local notation). The contribution without folding is
$$
 T_{ab}=\widehat f(a-b),\qquad
 E^{\rm ord}_{ab}=-\frac{a-b}{2a}\widehat f(a-b),
 \quad\widehat f(j)=[z^j]f .
$$
For the grid add to $E$ terms
$$
 \frac{a+b}{2a}\widehat f(a-b\pm2N).
$$
No other translate contributes through degree $d\ll N$. Nonzero translates have $a,b$ at opposite ends, $|a+b|=O(h)$ and $|a|\asymp N$. In particular $E$ has zero constant coefficient. In the log of the normalized Pfaffian we may use
$$
 \tfrac12\log\det T+\tfrac12\operatorname{tr}\log(I+T^{-1}E),
$$
as a formal identity at the identity matrix.

\newpage

## 8. Locality in degree

In any product, movement of the row index costs at least its distance in total degree. For a folded entry use distance modulo $2N$. This follows termwise from the definition of $f$ and persists in inverse and log expansions about the identity. A path contributing through degree $d$ consequently travels at most $d$ sites, counting all its steps. Without folds this is ordinary distance.

The term $\log\det T$ stabilizes exactly through degree $d$ once the interval length exceeds $2d+2$. In the interior each diagonal entry of $\log T$ is the constant Fourier coefficient of $\log f$, which vanishes. Each boundary contribution only sees one end and is independent of where that end lies.

Moreover $\|T^{-1}\|=O(h^2)$. Away from the ends this is convolution with the coefficients of $1/f$. At an end it is the inverse on a half-line by locality. On the half-line bounded below, factor $f=f_- f_+$ by negative and positive frequencies. The corresponding Toeplitz matrices multiply in this order without error: the intermediate index is at least both outside indices. Each triangular factor inverts by taking the reciprocal symbol, with the order reversed in the inverse. The opposite end reverses the roles. The product of the two reciprocal coefficient norms is $O(h^2)$ since there are at most two numerator factors of $f$ in all.

Let $X=T^{-1}E$. In a strip of width $O(h)$ at either end, $\|E\|$ per row is $O(h^3/N)$ and $\|X\|$ per row is $O(h^5/N)$, enlarging the strip when using locality. Hence all rows within $2h$ of either end contribute $O(h^6/N)$ in total to $\operatorname{tr}\log(I+X)$. Indeed every path from these rows remains in the enlarged pair of strips, and the geometric bound there has ratio $O(h^5/N)$.

\newpage

## 9. Summing over interior rows

Through degree $d$, the interior entries of the trace are exactly the corresponding ones on the doubly infinite half-integer line. For each fixed $d$ we may compare the trace with that for a much larger **continuous** ensemble. The interior rows common to both agree. It remains to bound rows of the larger interior with $|a|\ge N-O(h)$.

For such a row, no end is seen, and paths stay at $|b|\asymp |a|$. Every factor $X$ costs $O(h^5/|a|)$ in row norm. All log terms of order at least two therefore cost $O(h^{10}/|a|^2)$ combined. For the linear term, the diagonal is
$$
 X_{aa}=\sum_b\widehat{(1/f)}(a-b)
           \frac{-(b-a)}{2b}\widehat f(b-a).
$$
Replacing $1/b$ by $1/a$ gives zero, by the constant coefficient of $z\partial_z\log f$. The error has norm $O(h^6/|a|^2)$ because $|b-a|\le d$. The sum over all the additional rows is $O(h^{10}/N)$. This avoids any estimate on the possibly large inverse entries near zero frequency.

Taking the comparison size to infinity is legitimate coefficient by coefficient. For the continuous ensemble these coefficients have Gaussian limits by Jiang and Matsumoto [3, Corollary 1(a)] at $\beta=4$, applied to each fixed polynomial in power sums. The formal logarithm also converges coefficientwise since the constant term is one. Thus the log differs from $\log\mathcal G F$ by $O(h^{10}/N)$ in the truncated norm. Although this argument takes a limit at fixed $d$, the preceding error bound has absolute constants.

Exponentiation costs at most a constant times the log error times $\|\mathcal G F\|$. This proves the untwisted estimate, also for $m=N-1$ on the $2N$-point grid.

\newpage

## 10. Two displaced indices

Multiplying by $e^2$ shifts every index of $H(f)$ for $N$ particles up one, preserving differences. The first $2N-2$ indices form $I_{N-1}$; the last two are $N-1/2,N+1/2$. Write the matrix as
$$
 \begin{pmatrix}H_c&U\\-U^{\mathsf T}&W\end{pmatrix}.
$$
By block triangular congruence with determinant one, its Pfaffian is $\operatorname{Pf}H_c$ times the upper off-diagonal entry of $W+U^{\mathsf T}H_c^{-1}U$.

Use subscripts $+,-$ for the positive and negative ends of the core. Only strips of width $O(h)$ there occur in $U$. For a column the sums of coefficient norms over the two strips are respectively $O(h^3)$ and $O(Nh^2)$: the positive end uses a folded frequency with small index difference, the negative end an ordinary frequency with difference $O(N)$. Also $\|W\|=O(h^2)$.

In the strips the inverse
$$
 H_c^{-1}=(I+X)^{-1}T^{-1}H_c(1)^{-1}
$$
has row bound $O(h^2/N)$ by Section 8 and the final weighted reversal. For entries between indices of the **same sign** the bound improves to $O(h^7/N^2)$: at least one $X$ is necessary, since the Toeplitz inverse cannot cross the interval. The argument concerns paths of total degree at most $d$, so no interior inverse bound is needed.

The negative-negative contraction is now $O(h^{11})$, the mixed ones $O(h^7)$, and the positive-positive term is smaller than $O(h^{11})$. Relative to the original normalization the core costs $1/(2N-1)$ times an untwisted generating function of norm $O(h^4)$. This proves the second estimate and the lemma. At $f=1$ the extra pair couples only to itself with entry one, giving exactly $\mathbb E e^2=1/(2N-1)$.

\newpage

## 11. The limiting quadratic form

Write $w_k=1/[2\pi(2k+1)]$. Define $S_{kl}=\mathcal G(C_{kk}\bar C_{ll})$, $J_{kl}=\mathcal G(B_{kl}\bar B_{lk})$. For $k,l<K$ apply the lemma through $d=4K+4$ to the arrays of Section 5. Two geometric prefactors in $C$ cost $O(h^2)$. The two divided differences in $B\bar B$ also cost at most $O(h^2)$: subtract values at $u=v$ and expand $(u^a-v^a)/(u-v)$ into $a$ monomials, and likewise for the other pair. Allowing two more degrees before division suffices.

Consequently in the finite curvature formula all same-block terms carrying a twist can be dropped and the other expectations replaced by their Gaussian versions with **total** error $O(h^{17}/N)$. Indeed the norm already sums absolute errors over all four indices, and we select subsets with bounded weights. For the trace squared, opposite blocks have weight $-t_k t_l$ in both orders. For the trace of the square the opposite blocks involve the exchanged indices. The Gaussian sums selected in each case are real by their real generating coefficients. Thus
$$
 \begin{aligned}
 b_N^{(K)}
   &=-4\sum_{k<K}t_k^2
     +16\sum_{k,l<K}t_k t_l S_{kl}\\
   &\hspace{12mm}-4\sum_{k,l<K}t_k t_l J_{kl}
     +O(h^{17}/N).
 \end{aligned}
$$
We have $0\le t_k\le w_k$ at the low end by $\tan y\ge y$ and $t_k\to w_k$ at each fixed $k$.

For formal variables $u,v,U,V$, set $a=\sqrt{(1-uU)(1-vV)}$, $b=\sqrt{(1-uV)(1-vU)}$, with roots starting at one. The Gaussian rule gives
$$
 \mathcal G(C(u,v)\bar C(U,V))=\frac1{a\sqrt{(1-uv)(1-UV)}},
 \qquad
 \mathcal G(B(u,v)\bar B(U,V))=\frac1{a(a+b)}.
$$
For the latter, divide $b/a-1$ by $(u-v)(U-V)=b^2-a^2$.

\newpage

## 12. Absolute summation

Let $a_j=4^{-j}\binom{2j}j$. Expanding the first kernel gives
$$
 S_{kl}=\sum_{i=0}^{\min(k,l)} a_{k-i}a_{l-i}a_i^2,\qquad
 \sum S_{kl}r^{2k}t^{2l}=\left\langle\frac1{AD}\right\rangle .
$$
For the exchanged coefficients use $(u,v,U,V)=(re^{i\phi},t,t,re^{-i\phi})$ in the second kernel and average. Each monomial has equal total degrees in the two pairs, so this imposes both required equalities. Hence
$$
 \sum J_{kl}r^{2k}t^{2l}=\left\langle\frac1{D(A+D)}\right\rangle .
$$
The series are analytic in the open unit polydisk (the divided differences have removable singularities). Switching the last two arguments gives the generating function for $\mathcal G|B_{kl}|^2$, namely $\langle 1/[A(A+D)]\rangle$. By Cauchy–Schwarz, $|J_{kl}|$ is at most half the sum of the squared norms for $kl,lk$. The norm generating function is symmetric and bounded by the one for $S$, integrable by Section 13.

Thus one can use dominated convergence in Section 11 and integrate the series, since $2\pi w_k=\int_0^1 r^{2k}dr$. The single sum uses $\langle D^{-2}\rangle=1/(1-r^2t^2)$. Twice the limiting value is
$$
 \frac{2}{\pi^2}\int_0^1\int_0^1
 \left\langle\frac4{AD}-\frac1{D(A+D)}-\frac1{D^2}\right\rangle dr\,dt
 =c_* .
$$
This proves the partial theorem. With $r,t$ the negative exponentials of the two Euclidean times in [1, (D.9)–(D.10)], the two functions there called $U,B$ equal $A^2/(rt),D^2/(rt)$ respectively. The Jacobian cancels $rt$, giving exactly the same candidate.

\newpage

## 13. Enclosing the integral

Use $z=A/D\in[0,1]$, since $D^2-A^2\ge(r-t)^2$. For integers $m\ge0$ write $J_m$ (one index) for the integral with angular average of $z^m/(AD)$. By expanding both factors of $D^{-m-1}$, keeping equal powers and integrating each radius by Euler's beta integral,
$$
 J_m=\sum_{n\ge0} u_n,\qquad u_n=\frac14
 \left[\frac{((m+1)/2)_n}{n!}\,
 \mathrm B\left(n+\tfrac12,\tfrac{m+1}2\right)\right]^2 .
$$
Here $(a)_n$ is the rising factorial. The surviving terms are nonnegative; $u_n=O_m((n+1)^{-2})$ by gamma ratios. Also $J_1=\pi^2/8$. Replace $(1+z)^{-1}$ by $\sum_{j=0}^{50}(1-z)^j/2^{j+1}$, with error at most $2^{-51}$. The middle integral in Section 2 is therefore a sum of forward differences with error at most $2^{-51}J_0$.

For each series the ratio $R(n)=u_{n+1}/u_n$ is
$$
 \left[\frac{(2n+1)(2n+m+1)}{(2n+2)(2n+m+2)}\right]^2 .
$$
The script constructs $F(n)=n\sum_{j=0}^{16}c_j n^{-j}$ to cancel successive terms of $F(n)-R(n)F(n+1)-1$. Multiplying this residual by $t(1+t)^{17}(1+(m+2)t/2)^2$, $t=1/n$, gives a polynomial $P(t)$. For $n\ge512$, bound the absolute residual by $\delta=\sum_{i\ge1}|[t^i]P|512^{1-i}$ after checking zero constant. Multiplication by $u_n$ and telescoping bounds the tail from 512 by $u_{512}F(512)/(1\pm\delta)$, since $u_nF(n)\to0$.

Exact rational residuals and 192-bit balls in **curvature.py** give
$$
 |c_*-1.832613677537327|<7\cdot10^{-16}.
$$

\newpage

## 14. Small systems and the unresolved tail

For a single pair, $C_{00}=1$, $B_{00}=p_{-1}$. We have
$$
 \mathbb E|p_1|^2=\frac{N}{2N-1},\qquad
 b_N^{(1)}=t_0^2\left(12-\frac{12+4N}{2N-1}\right).
$$
Indeed in the weighted moment the largest absolute frequency in any one position is at most $2N-1$, so grid and circle give the same answer. On the circle integrate the sum of derivatives in the particle angles of $z_j p_{-1}|\Delta|^4$. After division by $i$, the first two derivatives give $|p_1|^2-N$ and the density gives $2(N-1)|p_1|^2$ by pairing $j,k$. Now use Section 10 and the finite curvature formula.

Direct spin perturbation and a Walsh transform over Pauli strings give the full coefficients below. A separate calculation enumerates the critical minors. Both use double precision.

$$
\begin{array}{c|cc}
 N & \text{spin} & \text{minors}\\\hline
 4&0.201423761301&0.201423761301\\
 6&0.276167588169&0.276167588169\\
 8&0.329029881566&0.329029881566\\
10&\text{--}&0.369194360595\\
12&\text{--}&0.401187587547
\end{array}
$$

For example $4b_{12}-2b_6\simeq1.052415$. The estimates of Sections 8–10 break down when the degree is comparable with $N$. Neither the small rings nor convergence of the Gaussian sums bounds the omitted finite-size contribution.

\newpage

## 15. Scope and sources

For any admissible growing $K$, write $R_N=b_N-b_N^{(K(N))}$. The question is exactly whether
$$
 4R_{2N}-2R_N\longrightarrow0.
$$
A stronger sufficient condition is $R_N\to0$. If we iterate $R_{2N}=\tfrac12 R_N+o(1)$ forward **only along a fixed doubling chain** then decay follows along that chain, but the starting odd parts need not stay bounded. To obtain a statement for all even sizes one would need control across chains. We ask directly about the step, so such control is not assumed.

The lattice question here was motivated by [1]. It concerns an order of operations, and a proof would not by itself justify differentiating a limiting continuum function. Nor does the argument derive a general boundary sector prescription. The critical correspondence and the continuum trace moments are prior results. The growing-cutoff comparison, its application to the quadratic coefficient and the interval calculation are offered for review.

1. M. A. Rajabpour, [Quantum Magic in Integrable Quantum Field Theories](https://arxiv.org/abs/2612.35971v1), 21 Dec 2026. See Sections 2–3 and Appendix D for the step, numerical data, hypotheses and candidate integral.

2. E. A. Ramirez Trino and M. A. Rajabpour, [Equivalence of Stabilizer and Shannon Rényi Entropies: Exact Results for Quantum Critical Chains](https://arxiv.org/abs/2509.10700v4), Theorems 1–2 and supplement. See in particular the free-fermion minor construction and critical Ising/XX correspondence.

3. T. Jiang and S. Matsumoto, [Moments of traces of circular beta-ensembles](https://arxiv.org/abs/1102.4123v2), Corollary 1(a). Only the limit of each fixed joint moment for the continuous circle is used.

The companion README gives the computational scope, commands, software and attribution.
