# Panel Identifiability

Exact integer diagnostics for a binary panel with unobserved cells. Each observed
cell imposes the equation u[i] + v[j] + hit[i][j] * (a + b*x[i]) = 0. The
unknowns u and v are nuisance offsets. Decide whether a,b must vanish or
construct a nonzero pair and offsets explaining all observations.

    >>> from panel_identifiability import analyze, first_failure
    >>> a = [[True,False],[False,True],[True,False]]
    >>> analyze(a).rank
    2
    >>> analyze(a, [(0,0)]).rank
    1
    >>> first_failure(a, 1)[0]
    ((0, 0),)

The coordinates x[i] default to the row indices and can be replaced by any
integer coordinates. Internally, cells are edges of a bipartite graph and the
edge label is the two-dimensional vector (1,x[i]) or zero. A traversal assigns
vector potentials along a spanning forest. Each non-tree edge gives the sum
around its fundamental cycle. The rank is the dimension of the span of these
sums, since any parameter vector orthogonal to all cycle sums makes the
induced scalar edge labels conservative. A failed test supplies explicit
integer offsets and a nonzero parameter pair.

Analysis is linear in the vertices plus cells, with exact integer arithmetic.
The exhaustive erasure-budget helper is exponential and for small panels
only. Python 3.10+; no dependencies. Run python -B -m unittest and
python -B -m doctest README.md. MIT licensed.
