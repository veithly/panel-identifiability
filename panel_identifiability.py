"""Exact nuisance-adjusted identifiability for binary rectangular panels."""

from collections import deque
from dataclasses import dataclass
from itertools import combinations


@dataclass(frozen=True)
class PanelResult:
    """Constraint rank and, if rank < 2, ambiguous (a,b) and offsets u,v."""

    constraints: tuple
    witness: tuple | None

    @property
    def rank(self):
        return len(self.constraints)


def _shape(mask, coordinates):
    panel = tuple(tuple(row) for row in mask)
    cols = len(panel[0]) if panel else 0
    if any(len(row) != cols or any(type(h) is not bool for h in row) for row in panel):
        raise TypeError("mask must be rectangular with Boolean entries")
    coords = tuple(range(len(panel))) if coordinates is None else tuple(coordinates)
    if len(coords) != len(panel) or any(type(c) is not int for c in coords):
        raise TypeError("coordinates must be one integer per row")
    return panel, coords, cols


def analyze(mask, erased=(), coordinates=None):
    """Find which of the two effects survive arbitrary row/column offsets.

    An observed equation is u[i] + v[j] + mask[i][j]*(a + b*coordinates[i])=0.
    No observed equation is imposed at indices listed in erased.
    """
    panel, coord, cols = _shape(mask, coordinates)
    nr = len(panel)
    excluded = frozenset(erased)
    if any(type(i) is not int or type(j) is not int or
           not 0 <= i < nr or not 0 <= j < cols for i, j in excluded):
        raise ValueError("out-of-range erased cell")
    adj = [[] for _ in range(nr+cols)]
    for i, row in enumerate(panel):
        for j, val in enumerate(row):
            if (i, j) not in excluded:
                a, b = (1, coord[i]) if val else (0, 0)
                adj[i].append((nr+j, a, b))
                adj[nr+j].append((i, -a, -b))

    pot = [None] * len(adj)
    first = None
    for root in range(len(adj)):
        if pot[root] is not None:
            continue
        pot[root] = (0, 0)
        todo = deque([root])
        while todo:
            x = todo.popleft()
            px, py = pot[x]
            for y, a, b in adj[x]:
                target = px+a, py+b
                if pot[y] is None:
                    pot[y] = target
                    todo.append(y)
                else:
                    residual = pot[y][0]-target[0], pot[y][1]-target[1]
                    if residual == (0, 0):
                        continue
                    if first is None:
                        first = residual
                    elif first[0]*residual[1] != first[1]*residual[0]:
                        return PanelResult((first, residual), None)
    a, b = (1, 0) if first is None else (first[1], -first[0])
    offsets = tuple(a*x+b*y for x, y in pot)
    return PanelResult(() if first is None else (first,),
                       (a, b, offsets[:nr], tuple(-x for x in offsets[nr:])))


def first_failure(mask, budget, coordinates=None):
    """Return (erased cells, ambiguity witness), or None when all cuts pass.

    Exhaustive over exactly min(budget, number of cells) erasures. If a lower
    budget fails, extending that erased set retains the same ambiguity.
    """
    panel, coord, cols = _shape(mask, coordinates)
    if type(budget) is not int or budget < 0:
        raise ValueError("budget must be a nonnegative integer")
    cells = tuple((i,j) for i in range(len(panel)) for j in range(cols))
    for erased in combinations(cells, min(budget, len(cells))):
        result = analyze(panel, erased, coord)
        if result.witness is not None:
            return erased, result.witness
    return None
