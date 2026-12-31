"""Stress of a solved field at chosen points, one-sided, from the cell that holds the point."""
from dataclasses import dataclass
from fractions import Fraction
import numpy as np
from scipy.spatial import cKDTree
from .mesh import _immutable

_NEAR = 16  # cells tried by centroid distance before the search over all bounding boxes
_BATCH = 8192  # points handled at a time (memory)


class PointOutsideSolid(ValueError):
    """At least one sampling point lies in no cell. ``rows`` names them."""

    def __init__(self, rows):
        self.rows = tuple(int(i) for i in rows)
        super().__init__(f'{len(self.rows)} sampling points lie outside the solid; first row {self.rows[0]}')


@dataclass(frozen=True, eq=False)
class PointStress:
    """Cauchy stress in Pa, ``(N,3,3)`` or ``(K,N,3,3)`` for K fields, and the cell of each point."""
    stress: np.ndarray
    cell_ids: np.ndarray
    sampling: str = 'containing_cell'
    tensor_convention: str = 'physical_tensor'


def _masked(value):
    return np.ma.is_masked(value) or isinstance(value, (list, tuple)) and any(_masked(v) for v in value)


def _real(value, name):
    if _masked(value):
        raise ValueError(f'{name} have masked (missing) entries')
    try:
        a = np.asarray(value)
        if a.dtype.kind not in 'fiu':  # complex, text, boolean or mixed objects: a cast could drop something
            raise TypeError(f'not {a.dtype}')
        return a.astype(float)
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


def _nearest_on_triangle(corners, point):
    """The point of a triangle nearest to ``point``: exact, then rounded once."""
    a, b, c, x = ([Fraction(float(v)) for v in p] for p in (*corners, point))

    def minus(p, q):
        return [u - v for u, v in zip(p, q)]

    def dot(p, q):
        return sum(u * v for u, v in zip(p, q))

    ab, ac, ax = minus(b, a), minus(c, a), minus(x, a)
    d00, d01, d11, d20, d21 = dot(ab, ab), dot(ab, ac), dot(ac, ac), dot(ax, ab), dot(ax, ac)
    area = d00 * d11 - d01 * d01
    v, w = d11 * d20 - d01 * d21, d00 * d21 - d01 * d20
    if area > 0 and v >= 0 and w >= 0 and v + w <= area:  # straight above the triangle
        return np.array([float(p + (v * q + w * r) / area) for p, q, r in zip(a, ab, ac)])
    best = None
    for p, q in ((a, b), (b, c), (c, a)):
        along, length = minus(q, p), dot(minus(q, p), minus(q, p))
        t = min(max(dot(minus(x, p), along) / length, Fraction(0)), Fraction(1)) if length else Fraction(0)
        on = [u + t * v for u, v in zip(p, along)]
        squared = dot(minus(x, on), minus(x, on))
        if best is None or squared < best[0]:
            best = (squared, on)
    return np.array([float(u) for u in best[1]])


class _Cells:
    """Point location. Whether a cell holds a point is decided exactly on the stored coordinates."""

    def __init__(self, mesh):
        self.corners = mesh.coordinates[mesh.cells]
        self.low, self.high = self.corners.min(axis=1), self.corners.max(axis=1)
        # on the surface: within 1e-10 of the cell's extent, or the rounding of its coordinates
        self.slack = (1e-10 * np.max(self.high - self.low, axis=1)
                      + 8 * np.finfo(float).eps * np.max(np.abs(self.corners), axis=(1, 2)))
        self.tree = cKDTree(self.corners.mean(axis=1))
        self.near = min(_NEAR, len(self.corners))

    def _holds(self, cell, point, value, bound):
        """The point lies in the closed cell; ``value`` and ``bound`` are its determinants."""
        x = [Fraction(float(p)) for p in point]
        return all(value[i] > bound[i] or not value[i] < -bound[i]
                   and _exact_determinant(*self.corners[cell][list(_FACES[i])], x) >= 0 for i in range(4))

    def _nearest_surface(self, cells, value, bound, point):
        """The nearest cell within its slack of a point outside all of them, and the nearest point of its surface."""
        best = (np.inf, -1, None)
        for cell, v, e in zip(cells, value, bound):
            corners = self.corners[cell]
            size = np.linalg.norm(self.high[cell] - self.low[cell])
            if np.any(-v - e > 2 * self.slack[cell] * size * size):  # farther than that outside one face plane
                continue
            for face in _FACES:
                on = _nearest_on_triangle(corners[list(face)], point)
                distance = np.linalg.norm(on - point)
                if distance <= self.slack[cell] and distance < best[0]:
                    best = (distance, cell, on)
        return best[1:]

    def locate(self, points):
        """Cell of each point, or -1, and the point to evaluate: itself, or the nearest one in the cell."""
        found, at = np.full(len(points), -1, dtype=np.int64), points.copy()
        pad = self.slack.max()
        rows = np.flatnonzero(np.all((points >= self.low.min(axis=0) - pad)
                                     & (points <= self.high.max(axis=0) + pad), axis=1))
        if not len(rows):
            return found, at
        near = self.tree.query(points[rows], self.near)[1].reshape(len(rows), -1)  # k=1 gives a vector
        near = np.minimum(near, len(self.corners) - 1)  # the tree's mark for "none", at overflowing distances
        for candidate in near.T:
            value, bound = _determinants(self.corners[candidate], points[rows])
            inside = np.all(value > bound, axis=1)
            open_ = found[rows] < 0
            found[rows[inside & open_]] = candidate[inside & open_]
            for i in np.flatnonzero(open_ & ~inside & ~np.any(value < -bound, axis=1)):
                if self._holds(candidate[i], points[rows[i]], value[i], bound[i]):
                    found[rows[i]] = candidate[i]
        for row in rows[found[rows] < 0]:  # every cell whose box reaches the point
            x = points[row]
            cells = np.flatnonzero(np.all((x >= self.low - self.slack[:, None])
                                          & (x <= self.high + self.slack[:, None]), axis=1))
            value, bound = _determinants(self.corners[cells], np.broadcast_to(x, (len(cells), 3)))
            for k in np.flatnonzero(~np.any(value < -bound, axis=1)):
                if self._holds(cells[k], x, value[k], bound[k]):
                    found[row] = cells[k]
                    break
            else:
                cell, on = self._nearest_surface(cells, value, bound, x)
                if cell >= 0:
                    found[row], at[row] = cell, on
        return found, at


def _evaluate(prepared, fields, cells, points):
    basis = prepared._basis
    reference = basis.mapping.invF(points.T[:, :, None], tind=cells)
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
    cell's size outside the surface counts as on it and gets the value at the surface.
    """
    a, x = _real(coefficients, 'coefficients'), _real(points, 'sampling points')
    if a.ndim not in (1, 2) or a.shape[-1] != prepared.ndof or not np.isfinite(a).all():
        raise ValueError(f'coefficients must be finite ({prepared.ndof},) or (K,{prepared.ndof})')
    if x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all():
        raise ValueError('sampling points must be finite (N,3)')
    fields = np.atleast_2d(a)
    batches = [slice(i, i + _BATCH) for i in range(0, len(x), _BATCH)]
    cells, at = np.zeros(len(x), dtype=np.int64), x
    if batches:
        index, at = _Cells(prepared.mesh), x.copy()
        for batch in batches:
            cells[batch], at[batch] = index.locate(x[batch])
    outside = np.flatnonzero(cells < 0)
    if len(outside):
        raise PointOutsideSolid(outside)
    stress = np.zeros((len(fields), len(x), 3, 3))
    for batch in batches:
        stress[:, batch] = _evaluate(prepared, fields, cells[batch], at[batch])
    return PointStress(_immutable(stress if a.ndim == 2 else stress[0]), _immutable(prepared.mesh.cell_ids[cells]))
