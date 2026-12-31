"""Stress of a solved field at chosen points, one-sided, from the cell that holds the point."""
from dataclasses import dataclass
from fractions import Fraction
import numpy as np
from scipy.spatial import cKDTree
from .mesh import _immutable

_BATCH = 8192  # points handled at a time (memory)


class PointOutsideSolid(ValueError):
    """At least one sampling point lies in no cell. ``rows`` names them."""

    def __init__(self, rows):
        self.rows = tuple(int(i) for i in rows)
        super().__init__(f'{len(self.rows)} sampling points lie outside the solid; first row {self.rows[0]}')

    def __reduce__(self):  # the message is made from the rows: another process gets the same error
        return type(self), (self.rows,)


@dataclass(frozen=True, eq=False)
class PointStress:
    """Cauchy stress in Pa, ``(N,3,3)`` or ``(K,N,3,3)`` for K fields, and the cell of each point."""
    stress: np.ndarray
    cell_ids: np.ndarray
    sampling: str = 'containing_cell'
    tensor_convention: str = 'physical_tensor'


def _plain(value, name):
    """Refuse everything but NumPy arrays and lists of real numbers without missing entries.

    ``np.asarray`` drops the masks inside a list and what another array type knows about missing values.
    """
    if isinstance(value, np.ma.MaskedArray):
        raise ValueError(f'{name} are masked arrays, which may have missing entries or units; give plain arrays')
    if type(value) in (np.ndarray, np.memmap):  # exactly: another array type may carry units
        if value.dtype.kind not in 'fiu':  # complex, text, boolean or mixed objects: a cast could drop something
            raise ValueError(f'{name} must be real numbers, not {value.dtype}')
    elif type(value) in (list, tuple):
        for v in value:
            _plain(v, name)
    elif type(value) not in (int, float) and not (isinstance(value, np.generic) and value.dtype.kind in 'fiu'):
        raise ValueError(f'{name} must be NumPy arrays or lists of real numbers, not {type(value).__name__}')


def _real(value, name):
    try:
        _plain(value, name)
    except RecursionError:
        raise ValueError(f'{name} are nested too deeply') from None
    try:
        return np.asarray(value, dtype=float)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f'{name} must be real numbers ({exc})') from None


_FACES = ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1))  # opposite corner i; positive determinant towards corner i


def _determinants(corners, points):
    """``det(a-x, b-x, c-x)`` for the four faces ``(n,4)`` and a bound on its rounding (Shewchuk's static filter).

    Each is the barycentric coordinate of the opposite corner times the (positive) determinant of the cell.
    """
    with np.errstate(over='ignore', invalid='ignore', under='ignore'):
        v = corners[:, _FACES] - points[:, None, None]  # (n, face, corner, xyz)
        a, b, c = v[:, :, 0], v[:, :, 1], v[:, :, 2]
        value = permanent = 0.0
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            plus, minus = b[..., i] * c[..., j], b[..., j] * c[..., i]
            value = value + a[..., k] * (plus - minus)
            permanent = permanent + np.abs(a[..., k]) * (np.abs(plus) + np.abs(minus))
        return value, 1e-15 * permanent + 1e-290


def _exact_determinant(a, b, c, x):
    (a0, a1, a2), (b0, b1, b2), (c0, c1, c2) = ([Fraction(float(p)) - q for p, q in zip(v, x)] for v in (a, b, c))
    return a2 * (b0 * c1 - b1 * c0) + a0 * (b1 * c2 - b2 * c1) + a1 * (b2 * c0 - b0 * c2)


def _meets_box(corners, half):
    """A triangle and the box ``|x| <= half`` have a point in common: exact, by the 13 separating directions."""
    def cross(p, q):
        return [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]]

    unit = [[int(i == k) for i in range(3)] for k in range(3)]
    edges = [[q - p for p, q in zip(corners[i], corners[i - 2])] for i in range(3)]
    for axis in [*unit, cross(edges[0], edges[1]), *(cross(u, e) for u in unit for e in edges)]:
        along = [sum(a * v for a, v in zip(axis, corner)) for corner in corners]
        size = sum(abs(a) * h for a, h in zip(axis, half))
        if min(along) > size or max(along) < -size:
            return False
    return True


def _nearest_on_triangle(corners, x):
    """The point of a triangle nearest to ``x``, exact: squared distance and weights of the corners."""
    a, b, c = ([Fraction(float(v)) for v in p] for p in corners)

    def minus(p, q):
        return [u - v for u, v in zip(p, q)]

    def dot(p, q):
        return sum(u * v for u, v in zip(p, q))

    def measured(weights):
        on = [sum(w * v for w, v in zip(weights, column)) for column in zip(a, b, c)]
        offset = minus(x, on)
        return dot(offset, offset), weights

    ab, ac, ax = minus(b, a), minus(c, a), minus(x, a)
    d00, d01, d11, d20, d21 = dot(ab, ab), dot(ab, ac), dot(ac, ac), dot(ax, ab), dot(ax, ac)
    area = d00 * d11 - d01 * d01
    v, w = d11 * d20 - d01 * d21, d00 * d21 - d01 * d20
    if area > 0 and v >= 0 and w >= 0 and v + w <= area:  # straight above the triangle
        return measured([1 - (v + w) / area, v / area, w / area])
    edges = []
    for i, k in ((0, 1), (1, 2), (2, 0)):
        p, q = (a, b, c)[i], (a, b, c)[k]
        along = minus(q, p)
        length = dot(along, along)
        t = min(max(dot(minus(x, p), along) / length, Fraction(0)), Fraction(1)) if length else Fraction(0)
        weights = [Fraction(0)] * 3
        weights[i], weights[k] = 1 - t, t
        edges.append(measured(weights))
    return min(edges)


class _Cells:
    """Point location. Whether a cell holds a point is decided exactly on the stored coordinates."""

    def __init__(self, mesh):
        self.corners = mesh.coordinates[mesh.cells]
        if np.max(np.abs(self.corners)) > 1e90:
            raise ValueError('the coordinates of the mesh are too large to evaluate')
        self.low, self.high = self.corners.min(axis=1), self.corners.max(axis=1)
        # on the surface: within 1e-10 of the cell's extent once the rounding of each coordinate is taken off
        self.rounding = 8 * np.finfo(float).eps * np.max(np.abs(self.corners), axis=1)
        self.reach = 1e-10 * np.max(self.high - self.low, axis=1)
        self.slack = self.reach + self.rounding.max(axis=1)  # at most
        faces = np.sort(mesh.cells[:, _FACES], axis=2).reshape(-1, 3)
        _, first, count = np.unique(faces, axis=0, return_index=True, return_counts=True)
        self.outer = np.zeros(len(faces), dtype=bool)  # face i of cell c, at 4c + i, belongs to no other cell
        self.outer[first[count == 1]] = True
        # one tree per box size (a factor 2 along each axis), in units of that size: a box that holds a point has
        # its centre within 1 of it along every axis, and few other boxes have, also among long thin cells
        half = (self.high - self.low) / 2 + 2 * self.slack[:, None]
        size, group = np.unique(np.frexp(half)[1], axis=0, return_inverse=True)
        self.trees = []
        for k, exponent in enumerate(size):
            members, scale = np.flatnonzero(group.ravel() == k), np.ldexp(1.0, exponent)
            self.trees.append((members, cKDTree((self.low + self.high)[members] / 2 / scale), scale))
        self.limit = 200_000  # pairs of a point and a candidate handled at a time (memory)

    def _pairs(self, points):
        """Rows and cells of every pair of a point and a cell whose box, grown by its slack, holds it."""
        rows, cells = [], []
        for members, tree, scale in self.trees:
            hits = tree.query_ball_point(points / scale, 1.001, p=np.inf)
            count = np.fromiter(map(len, hits), dtype=np.int64, count=len(hits))
            row = np.repeat(np.arange(len(points)), count)
            cell = members[np.fromiter((c for hit in hits for c in hit), dtype=np.int64, count=count.sum())]
            slack = self.slack[cell][:, None]
            keep = np.all((points[row] >= self.low[cell] - slack) & (points[row] <= self.high[cell] + slack), axis=1)
            rows.append(row[keep])
            cells.append(cell[keep])
        return np.concatenate(rows), np.concatenate(cells)

    def _parts(self, points):
        """Consecutive slices of the points with at most ``limit`` candidates each, or one point."""
        count = sum(tree.query_ball_point(points / scale, 1.001, p=np.inf, return_length=True)
                    for _, tree, scale in self.trees)
        start, total = 0, 0
        for i, n in enumerate(count.tolist()):
            if i > start and total + n > self.limit:
                yield slice(start, i)
                start, total = i, 0
            total += n
        yield slice(start, len(points))

    def _weights(self, cell, point):
        """The barycentric coordinates of a point in the closed cell, or None: exact, then rounded once."""
        x = [Fraction(float(p)) for p in point]
        weights = [_exact_determinant(*self.corners[cell][list(face)], x) for face in _FACES]
        return None if min(weights) < 0 else np.array([float(w / sum(weights)) for w in weights])

    def _reaches(self, cell, face, x, squared):
        """The face is within reach of the point, or of some point that may have been rounded to it."""
        reach = self.reach[cell]
        if squared <= Fraction(float(reach)) ** 2:
            return True
        # a box of all such points, larger by what is within reach in every direction
        half = [Fraction(float(r + reach / 1.7321)) for r in self.rounding[cell]]
        return _meets_box([[Fraction(float(p)) - q for p, q in zip(corner, x)] for corner in face], half)

    def _nearest_surface(self, cells, value, bound, point):
        """The cell with the nearest outer face within its slack of a point outside all cells, or -1, and the
        barycentric coordinates of the nearest point in that cell."""
        x = [Fraction(float(p)) for p in point]
        best = (np.inf, -1, None)
        for cell, v, e in zip(cells, value, bound):
            corners, slack = self.corners[cell], self.slack[cell]
            size = np.linalg.norm(self.high[cell] - self.low[cell])
            if np.any(-v - e > 2 * slack * size * size):  # farther than that outside one face plane
                continue
            for i, face in enumerate(_FACES):
                if self.outer[4 * cell + i]:
                    squared, weights = _nearest_on_triangle(corners[list(face)], x)
                    if squared >= best[0]:
                        continue
                    if self._reaches(cell, corners[list(face)], x, squared):
                        full = np.zeros(4)
                        full[list(face)] = [float(w) for w in weights]
                        best = (squared, cell, full)
        return best[1:]

    def locate(self, points):
        """Cell of each point, or -1; and ``{row: barycentric coordinates}`` of the points on or moved to a face."""
        found, moved = np.full(len(points), -1, dtype=np.int64), {}
        pad = self.slack.max()
        near = np.flatnonzero(np.all((points >= self.low.min(axis=0) - pad)
                                     & (points <= self.high.max(axis=0) + pad), axis=1))
        if not len(near):
            return found, moved
        for part in self._parts(points[near]):
            self._locate(near[part], points, found, moved)
        return found, moved

    def _locate(self, near, points, found, moved):
        rows, cells = self._pairs(points[near])
        rows = near[rows]
        value, bound = _determinants(self.corners[cells], points[rows])
        inside = np.all(value > bound, axis=1)
        found[rows[inside]] = cells[inside]
        for k in np.flatnonzero(~inside & ~np.any(value < -bound, axis=1) & (found[rows] < 0)):
            if found[rows[k]] < 0:
                weights = self._weights(cells[k], points[rows[k]])
                if weights is not None:
                    found[rows[k]], moved[rows[k]] = cells[k], weights
        left = np.flatnonzero(found[rows] < 0)
        left = left[np.argsort(rows[left], kind='stable')]
        for part in np.split(left, np.flatnonzero(np.diff(rows[left])) + 1) if len(left) else ():
            row = rows[part[0]]
            cell, weights = self._nearest_surface(cells[part], value[part], bound[part], points[row])
            if cell >= 0:
                found[row], moved[row] = cell, weights


def _evaluate(prepared, fields, cells, points, moved):
    basis = prepared._basis
    reference = basis.mapping.invF(points.T[:, :, None], tind=cells)
    for row, weights in moved.items():
        # the backend may hold the corners of a cell in another order
        order = [int(np.flatnonzero(prepared.mesh.cells[cells[row]] == node)[0]) for node in basis.mesh.t[:, cells[row]]]
        reference[:, row, 0] = weights[order[1:]]
    dofs = basis.element_dofs[:, cells]
    gradient = np.zeros((len(fields), 3, 3, len(points)))
    for k in range(basis.Nbfun):
        shape = basis.elem.gbasis(basis.mapping, reference, k, tind=cells)[0].grad[:, :, :, 0]
        for row, field in zip(gradient, fields):
            row += field[dofs[k]][None, None, :] * shape
    strain = 0.5 * (gradient + np.transpose(gradient, (0, 2, 1, 3)))
    trace = strain[:, 0, 0] + strain[:, 1, 1] + strain[:, 2, 2]
    stress = 2.0 * prepared._mu * strain + prepared._lam * trace[:, None, None, :] * np.eye(3)[None, :, :, None]
    return np.moveaxis(stress, -1, 1)


def stress_at_points(prepared, coefficients, points):
    """Stress of one ``(ndof,)`` or several ``(K,ndof)`` real fields of a prepared solid at points ``(N,3)`` in metres.

    Gives a :class:`PointStress`: stress ``(N,3,3)`` or ``(K,N,3,3)`` and the external id of the cell of each
    point ``(N,)``. The gradient of the P1/P2 field is evaluated at the point itself in the one cell that holds
    it: nothing is averaged, smoothed or extrapolated, so the value is that of the discrete field. The stress
    jumps between cells. A point on a shared face, edge or vertex gets the value of one of its cells; move it
    into a cell to choose the side. Which cell holds a point is decided exactly. A point up to 1e-10 of the
    cell's size outside the surface, plus the rounding of its coordinates (8 eps), counts as on it and gets the
    value at the surface. Cells hundreds of times longer than thick and askew to the axes are found slowly.
    """
    a, x = _real(coefficients, 'coefficients'), _real(points, 'sampling points')
    if a.ndim not in (1, 2) or a.shape[-1] != prepared.ndof or not np.isfinite(a).all():
        raise ValueError(f'coefficients must be finite ({prepared.ndof},) or (K,{prepared.ndof})')
    if x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all():
        raise ValueError('sampling points must be finite (N,3)')
    fields = np.atleast_2d(a)
    batches = [slice(i, i + _BATCH) for i in range(0, len(x), _BATCH)]
    cells, moved = np.zeros(len(x), dtype=np.int64), []
    if batches:
        index = _Cells(prepared.mesh)
        for batch in batches:
            cells[batch], on_surface = index.locate(x[batch])
            moved.append(on_surface)
    outside = np.flatnonzero(cells < 0)
    if len(outside):
        raise PointOutsideSolid(outside)
    stress = np.zeros((len(fields), len(x), 3, 3))
    for batch, on_surface in zip(batches, moved):
        stress[:, batch] = _evaluate(prepared, fields, cells[batch], x[batch], on_surface)
    if not np.isfinite(stress).all():
        raise ValueError('the stress is too large to represent')
    return PointStress(_immutable(stress if a.ndim == 2 else stress[0]), _immutable(prepared.mesh.cell_ids[cells]))
