# The torus's biquadratic decomposition, and the shared real axis

> **Verified identities; the interpretation resolved (two further expert rounds).**
> Supports `torus.py` (and `frame.py`). Grounds the torus of
> [03_torus-connections-answers.md](03_torus-connections-answers.md) in the parent project
> `sbt-cycles` (HYPEROPS.md, §3/§8/§10) and connects it to the faithful frame
> ([04_faithful-frame-resolution.md](04_faithful-frame-resolution.md),
> [05_torus-frame-unification.md](05_torus-frame-unification.md)).

## Setup

$K=\mathbb Q(\zeta_{12})=\mathbb Q(\omega)\cdot\mathbb Q(i)$ is **biquadratic**, with three
quadratic subfields and $\mathrm{Gal}(K/\mathbb Q)=\{\sigma_1,\sigma_5,\sigma_7,\sigma_{11}\}\cong
C_2\times C_2$ fixing them pairwise. The automorphism of the torus is multiplication by the
fundamental unit $U=1+\zeta$, with Galois conjugate $U'=1+\zeta^5$:
$$U+U'=2+i\in\mathbb Z[i],\qquad UU'=i,\qquad U\bar U=2+\sqrt3\ (\text{fundamental unit of }\mathbb Z[\sqrt3]).$$
**Galois is Frobenius:** $\sigma_{p\bmod 12}(x)\equiv x^p\pmod p$.

## Verified identities (against `torus.py`)

- **Gaussian count (through $\mathbb Q(i)$).** With $V_0=2,\ V_1=2+i,\ V_{n+2}=(2+i)V_{n+1}-iV_n$,
  $$\#\mathrm{Fix}(U^n)=N(1-U^n)=\bigl|1+i^n-V_n\bigr|^2,$$
  a sum of two squares. (Matches `fix_order` $=1,13,52,169,661,2704,10333,38025$.)
- **Pell action (through $\mathbb Q(\sqrt3)$).** On the pair $(p+q,\,D)$ (trace, signed area),
  multiplication by $U$ is $(p+q,D)\mapsto(2(p+q)-3D,\ 2D-(p+q))$, i.e. multiplication by
  $2+\sqrt3$; $(p+q,-D)$ runs the solutions of $x^2-3y^2=1$: $(2,1),(7,4),(26,15),(97,56),\dots$
- **Quadratic power law.** $U^2=(2+i)U-i$, so every power is two terms with $\mathbb Z[i]$
  coefficients.

## The decomposition

Each quadratic subfield carries one reading, and the representations sort onto them:

| subfield | Galois | reading | representation |
|---|---|---|---|
| $\mathbb Q(\omega)$ (Eisenstein) | $\sigma_7$ | direction / the Euclidean CF tree | the **frame** / navigation |
| $\mathbb Q(i)$ (Gaussian) | $\sigma_5$ | fixed-point counts as sums of two squares | the **counting** ($V_n$) |
| $\mathbb Q(\sqrt3)$ (real) | $\sigma_{11}$ | relative norm / Pell; the unit $2+\sqrt3$ | the **signed area** $D$ |

## Content, signed area, and the real-quadratic coordinate

Two determinants are in play, and they are **not** the same object:

- the forest **content** $s\in R$ — the Eisenstein scalar of the faithful descent, generating
  $(u,v)$ ([04_faithful-frame-resolution.md](04_faithful-frame-resolution.md));
- the **signed area** $D=ad-bc\in\mathbb Z$ — the arrows $u=a+b\omega,\ v=c+d\omega$ read as
  columns of an *integer* $2\times2$ matrix.

They are related, but content enters only as a **norm factor**: if $(u,v)=s\,(u_0,v_0)$ with
$(u_0,v_0)$ $R$-primitive then
$$D(u,v)=N_{R/\mathbb Z}(s)\,D(u_0,v_0)\qquad(\text{verified}),$$
since multiplication by $s$ has integer determinant $N(s)$. The primitive pair contributes its
own area $D_0$, which varies even when the content ideal is $(1)$. The decisive witness is the
pure-$U$ orbit: the content ideal stays $(1)$ throughout (HYPEROPS §11.2), yet $-D$ runs
$1,4,15,56,\dots$ **So $D$ is not the content; $D=N(s)\,D_0$, and they agree only up to that
norm factor.** (An earlier draft of this note said "$D=$ content $s$"; that was wrong.)

What the frame and the unit dynamics genuinely share is the real **relative norm**. For a
representative $z\in K$ and $X=p+q$,
$$N_{K/k_+}(z)=z\bar z=X-D\sqrt3,\qquad N_{K/k_+}(Uz)=(2+\sqrt3)\,N_{K/k_+}(z),$$
giving the Pell update $(X,D)\mapsto(2X-3D,\ 2D-X)$; the level $X^2-3D^2=N_{K/\mathbb Q}(z)$ is
$1$ on the unit orbit. But this is a quadratic map on **representatives** in $K$: it is *not* a
function on the quotient $\mathcal O/(\alpha)$ ($0$ and $\alpha$ are the same class with
different relative norms), and not an additive decomposition. So the link is precise but
representative-level — *content scales area by $N(s)$; area is the $\sqrt3$-coefficient of the
relative norm; $U$ scales the whole by $2+\sqrt3$* — not a shared coordinate on the scalar
quotient itself.

## The perfect pairing (resolved)

The canonical perfect pairing is the **trace / codifferent** pairing, and its value field is
*not* a choice of quadratic subfield. With $\mathcal O^\vee=\{y\in K:\mathrm{Tr}_{K/\mathbb Q}(y\mathcal O)\subseteq\mathbb Z\}$ (the trace-dual / codifferent),
$$\mathcal O/\alpha\mathcal O\ \times\ \mathcal O^\vee/\alpha\mathcal O^\vee\longrightarrow\mathbb Q/\mathbb Z,\qquad(x,y)\mapsto\mathrm{Tr}_{K/\mathbb Q}(xy/\alpha)\bmod\mathbb Z,$$
landing (after exponentiation) in $\mu_e$, $e$ the additive exponent of $\mathcal O/(\alpha)$;
pairing two copies of the quotient means identifying the second factor through $\mathcal O^\vee$.

Correcting the earlier guesses:

- The pairing uses the **absolute** trace $\mathrm{Tr}_{K/\mathbb Q}$ and the trace-dual lattice
  — not $\sigma_5$ or any single subfield. $\mathbb Q(i)$'s role is confined to the **counting**
  recurrence (because $U+\sigma_5(U)=2+i$, $U\sigma_5(U)=i$); it does not select a
  character-value field. Witness: $\mathcal O=\mathbb Z[\zeta_{12}]$, $\alpha=5$ gives
  $(\mathbb Z/5)^4$, whose perfect pairing needs primitive fifth roots — which even
  $K=\mathbb Q(\zeta_{12})$ lacks; the trace factors through *any* of the three subfields equally.
- So **"(navigation field, pairing field)" is not an invariant refining the embedding degree.**
  For character values over $\mathbb F_q$ ($\gcd(e,q)=1$) the relevant degree is the least $k$
  with $e\mid q^k-1$ — exactly the (classical) embedding degree. A *local Tate* pairing would
  need more (a local field and a Galois module with its Tate dual); the finite quotient alone
  gives only the additive character pairing above.
- **Localization is by the primes dividing $(\alpha)$**: $\mathcal O/(\alpha)$ and its dual split
  into local factors indexed by $\mathfrak p\mid(\alpha)$, each pairing with its dual factor. The
  three quadratic subfields are three ways to factor traces and norms — a different structure,
  not the localization.
- Frobenius at $p\nmid12$ is $\sigma_{p\bmod12}$ (so $p=5$ genuinely singles out $\sigma_5$
  *locally*), but this still puts no new roots of unity in a subfield. The unit-twisted opening
  involutions $\sigma_1,\sigma_2,\sigma_3$ are *not* field automorphisms. The $p$-adic tower
  limit (an element of $\mathbb Z_3$) is a different inverse-limit object from the local ring,
  and $3\mid12$ so the unramified Frobenius formula does not apply there; its interaction with
  cyclotomic Frobenius is open (HYPEROPS open Q4).

**The bridge, precisely.** Forest content scales signed area by $N(s)$; signed area is the
$\sqrt3$-coefficient of the real relative norm; $U$ multiplies that relative norm by $2+\sqrt3$;
the Gaussian relative norm independently computes the fixed-point count; and the character
pairing uses the absolute trace and the trace-dual lattice. No "pairing subfield" and no
invariant finer than the embedding degree fall out — those were over-reaches.

## Provenance

The Gaussian recurrence, the Pell action, the three-subfield / Galois-is-Frobenius structure,
and the split-quaternion reading of a move are from the parent project `sbt-cycles`
(`HYPEROPS.md`, §3 trace regimes, §4 Galois=Frobenius, §8–§10 the unit / Gaussian / Pell,
§9 the signed-area couplings). The identification with `torus.py`'s `fix_order` and with the
frame's determinant is the part specific here.
