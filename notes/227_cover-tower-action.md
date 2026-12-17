# How does a permuted common cover act on the full pairing towers?

Keep the [cover swap](206_cover-swap.md) and carry the second-line marks
with their curves. Consider the two full multiplicative groups

$$U=\mathbb F_{p^k}^{\times},\qquad V=\mathbb F_{q^\ell}^{\times},
\qquad n=p^k-1,\quad m=q^\ell-1.$$

Here $k=\operatorname{ord}_q(p)$ and $\ell=\operatorname{ord}_p(q)$.
The projected common cover occupies $\mu_q\times\mu_p$ inside
$U\times V$. This distinction matters for both permutation and mixing.

## Transport the action

With fixed pairing marks, a local matrix $M=\left(\begin{smallmatrix}
a&b\\c&d\end{smallmatrix}\right)$ on a column of points goes to

$$M\cdot(X,Y)=(X^aY^b,X^cY^d).$$

Thus all six actions in [AUTOS.md](../AUTOS.md#columns-and-the-six-products)
carry over to the pairing images. Conjugating the address and exchanging
the marks gives the block swap $S:U^2\times V^2\to V^2\times U^2$.
It intertwines $(M_q,M_p)$ with $(M_p,M_q)$. This reorders entire
fields with their own Frobenius maps. It requires no isomorphism between
fields of different characteristics.

On $U^2$ we need an exponent matrix modulo $n$, with determinant a
unit modulo $n$. The 79/97 mixed matrix from AUTOS,

$$K=\begin{pmatrix}3494&7275\\2134&3494\end{pmatrix},$$

has $\gcd(\det K,n)=\gcd(\det K,m)=2$. It permutes the cover and
**fails to permute either full tower**.

When $n=qh$ with $q\nmid h$, the following choice acts trivially on
the cofactor subgroup. Put $e=h(h^{-1}\bmod q)$ and lift by

$$L_U(M_q)=eM_q+(1-e)I\pmod n.$$

The reductions are $M_q$ modulo $q$ and $I$ modulo $h$, so lifting
preserves composition and inverses. The same construction works for
$V$ with $p,m$. The lift commutes with Frobenius and travels with the
column under the swap. It is unique under the identity-on-cofactor
condition. Other cofactor actions are possible. Both coprimality
conditions hold for 79/97 and BN254. They need checking on other toys:
$13^2\mid19^{12}-1$ for BN-19.

## Which operations can actually mix the towers?

For one row, a cross term is a homomorphism $f:U\to V$. There are
$D=\gcd(n,m)$ such maps, since the image of a generator can be any
element of $V$ of order dividing $D$. For example a map gives the
invertible shear $(x,y)\mapsto(x,yf(x))$. Its inverse uses $f(x)^{-1}$.
To commute with simultaneous Frobenius requires

$$f(x^p)=f(x)^q\quad\Longleftrightarrow\quad f(x)^{p-q}=1.$$

Thus the compatible Hom group is cyclic of order
$D_F=\gcd(n,m,p-q)$. The same holds in reverse. For two rows the
four entries of each cross block are maps of this type.
This counts group homomorphisms, without selecting compatible generators.

| Ordered fields | $D$ | $D_F$ | $\gcd(p-1,q-1)$ |
|---|---:|---:|---:|
| 7, 13 | 24 | 6 | 6 |
| 79, 97 | 96 | 6 | 6 |
| BN254, swapped BN254 | 95,817,401,741,353,212,007,776 | 89,381,904,609,471,279,858 | 29,793,968,203,157,093,286 |

**Every cross term vanishes on the pairing image.** Indeed
$q\nmid q^\ell-1$, so $f(\mu_q)=1$. In reverse $p\nmid p^k-1$.
Even a large compatible Hom group can only mix the remaining factors.
This also applies to compositions of multiplicative group maps.
It does not constrain arbitrary nonlinear maps or extra supplied data.

## A BN identity

For seed $s$ let $a=6|s|$. The BN polynomials give
$p-q=6s^2=a|s|$ and $p\equiv q\equiv1+6s\pmod{6s^2}$.
Consequently $p^i-1\equiv q^i-1\equiv6si\pmod{6s^2}$ by the
binomial theorem. Substituting into the gcd gives

$$\boxed{D_F=6|s|\gcd(|s|,12,\ell)}.$$

At the BN254 seed this is $18s$. Both Frobenius actions on the
compatible cyclic subgroup are multiplication of exponents by $1+6s$
modulo $18s$, an element of order three. Its fixed subgroup has size
$6s$. The index-three quotient is fixed too: the action changes a
representative by a cube root of unity. This is a statement about
the ambient multiplicative groups, separate from the order-three CM
action on the source points.

[Reproduce the checks](227_code/towers.py) with
`python3 -Werror -m notes.227_code.towers`. The BN254 calculation uses
$\gcd(n,q^\ell-1)=\gcd(n,(q^\ell\bmod n)-1)$, so it needs no reverse
extension field. The 79/97 tests use actual reduced Tate pairing values,
cover conjugation, the worked mixed matrix and non-pairing field units.
