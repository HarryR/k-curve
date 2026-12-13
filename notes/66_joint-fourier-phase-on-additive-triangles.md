# Joint Fourier phase on additive triangles

The one-point phase moments in [Note 62](62_cf-fold-spectrum-and-hecke-moments.md)
leave open a three-point observable. On a toy prime-order point group, index the points by
$P_j=[j]G$ and take the additive Fourier transform $\widehat f$ of
a point feature $f$. Three features on the relation $P+Q=R$
have the moment

$$
\mathbb E_{P,Q} f(P)g(Q)\overline{h(P+Q)}
=\sum_k \widehat f(k)\widehat g(k)\overline{\widehat h(k)}.
$$

This is a diagonal three-factor Fourier moment selected by the
sum relation. A full bispectrum of translation-lag correlations
allows two independent frequencies. Here the two uniformly
sampled inputs force the same frequency in all three factors.
The test asks whether their phases reinforce each other, using
complete enumeration of small groups as a diagnostic.

The geometric reference is $a(P)=X/|X|$, where $X$ is the exact
Eisenstein lift of the abscissa. It is even under negation and has
cubic weight one. Set $h=a^2$. For the CF channel, take the
parity of the real coefficient of the first fold column after one
digit, on words with at least one further digit, then project
onto the even cubic weight-one component. The angular control
uses $f=g=a$. The residual control removes the linear projection
of the CF channel onto $a$ before testing it.

The null draws one uniform phase per frequency orbit under
$\langle-1,\lambda\rangle$ and multiplies the Fourier coefficients of
all participating channels by that same phase. It preserves the
individual power spectra, their cross-spectra, and their CM and
negation laws. The triangle statistic changes because the
surrogate phase occurs twice and its conjugate occurs once.

## An odd observable for translated triangles

Replace one even input with the odd cubic weight-one channel
obtained by projecting the real sign of that same prefix
coefficient. Then form

$$
J(H)=\mathbb E_{P,Q} f(P)g(Q)\overline{h(P+Q+H)}.
$$

The cubic weights give $J(\psi H)=J(H)$. The odd input gives
$J(-H)=-J(H)$, so this information vanishes at $H=O$. The code
computes all offsets by one Fourier transform of the three-factor
spectrum. It compares the largest magnitude over all offsets to
the same maximum on each surrogate. The geometric odd control
uses $a(P)Y/|Y|$ with $Y$ the lifted ordinate. The test compares
maxima on the whole offset set rather than selecting one offset
after looking at the data.

| Field | Group order | CF triangle | Angular triangle | CF residual triangle | CF odd offset maximum |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 103 | 97 | 0.536 | 0.065 | 0.539 | 0.926 |
| 199 | 211 | 0.996 | 0.146 | 0.672 | 0.506 |
| 1,009 | 967 | 0.368 | 0.00049 | 0.432 | 0.711 |
| 4,003 | 4,111 | 0.653 | 0.790 | 0.616 | 0.645 |
| 16,069 | 15,823 | 0.616 | 0.00049 | 0.609 | 0.684 |

Entries are upper-tail fractions with the finite-simulation
correction. The angular triangle exceeded every surrogate on
two curves. The first-prefix and residual channels yielded no
comparable evidence in these cohorts. The exact odd law
establishes which kind of joint phase a zero-offset test misses;
the offset experiment did not detect coherence in the selected CF
channel.

The measured quantities are conditional phase-scramble scores
for these particular channels. They do not test every slice of a
bispectrum or the full complex CF transfer operator. A point's
index in the toy enumeration is used to compute the spectrum.
The test supplies no mapping from a public point to its unknown
scalar.

## Reproduction

Run from the repository root.

```sh
python3 notes/66_code/joint_frequency.py
```

[Experiment script](66_code/joint_frequency.py)
