# Cyclotomic filters and the last-byte search

For the binary-polynomial test in Rick Mark-Penwell’s post, see [note 215](215_binary-filter-reply.md).

**How much does the filter explain once we know where the scan starts?**

Fix all but the last byte of the abscissa of the unique half $H$ of
each public generator. On the two curves with $b=7$, [note 213](213_cyclotomic-tower.md)
tests $v=\Phi_9(x)$ for exact order $(p-1)/7$, then tests
$(1+vj)/(1-vj)$ for exact order $(p+1)/2$ with $j^2=7$.

| Candidates among 256 low bytes | secp160k1 | secp256k1 |
|---|---:|---:|
| Valid abscissae | 136 | 119 |
| Exact split index 7 | 6 | 6 |
| Both indices $(7,2)$ | 2 | 3 |
| Surviving bytes in hex | **62**, bb | 0e, **63**, a5 |

The bold bytes belong to the observed halves. Across the whole byte,
the two filters leave alternatives on both curves. Now start at
`0x62`, as in [note 211](211_half-generator-search.md), and accept
the first valid abscissa. On secp160k1, `0x62` already lifts. On
secp256k1 it fails and `0x63` lifts. **Adding the cyclotomic tests
changes neither choice.** The simpler scan also cannot explain all
four curves, since secp224k1 would stop one byte early.

The counts measure selectivity within fitted templates. The templates,
starting byte and index tests were chosen after inspecting the marks.
To distinguish the rules, we would need an independently specified
template and start where their first accepted candidates differ,
along with an independently known outcome.
