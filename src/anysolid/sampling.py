"""Stress of a solved field at chosen points, one-sided, from the cell that holds the point."""
from dataclasses import dataclass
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


def _real(value, name):
    if np.ma.is_masked(value):
        raise ValueError(f'{name} have masked (missing) entries')
    try:
        a = np.asarray(value)
        if a.dtype.kind not in 'fiuO':
            raise TypeError(f'not {a.dtype}')
        return a.astype(float)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f'{name} must be real numbers ({exc})') from None


class _Cells:
    """Point location by signed distance (metres) to the four face planes of a cell, positive inside.

    A distance keeps its meaning in a flat cell, where barycentric coordinates magnify rounding.
    """

    def __init__(self, mesh):
        self.corners = mesh.coordinates[mesh.cells]
        normals = []
        for i in range(4):  # the face opposite corner i, seen from its first corner
            first, second, third = (self.corners[:, (i + k) % 4] for k in (1, 2, 3))
            normal = np.cross(second - first, third - first)
            normal /= np.linalg.norm(normal, axis=1)[:, None]
            side = np.einsum('ij,ij->i', normal, self.corners[:, i] - first)
            normals.append(normal * np.where(side < 0, -1.0, 1.0)[:, None])
        self.normals = np.stack(normals, axis=1)
        self.low, self.high = self.corners.min(axis=1), self.corners.max(axis=1)
        # on the surface: within 1e-10 of the cell's extent, or the rounding of its coordinates
        self.slack = (1e-10 * np.max(self.high - self.low, axis=1)
                      + 8 * np.finfo(float).eps * np.max(np.abs(self.corners), axis=(1, 2)))
        self.tree = cKDTree(self.corners.mean(axis=1))
        self.near = min(_NEAR, len(self.corners))

    def depth(self, cells, points):
        from_corner = points[:, None] - self.corners[cells][:, (1, 2, 3, 0)]
        return np.einsum('nij,nij->ni', self.normals[cells], from_corner).min(axis=1)

    def locate(self, points):
        """Cell of each point, or -1. A point strictly inside a cell gets that cell; else the least outside one."""
        found = np.full(len(points), -1, dtype=np.int64)
        pad = self.slack.max()
        rows = np.flatnonzero(np.all((points >= self.low.min(axis=0) - pad)
                                     & (points <= self.high.max(axis=0) + pad), axis=1))
        if not len(rows):
            return found
        x = points[rows]
        near = self.tree.query(x, self.near)[1].reshape(len(x), -1)  # k=1 gives a vector
        best, depth = near[:, 0].astype(np.int64), np.full(len(x), -np.inf)
        for candidate in near.T:
            inside = self.depth(candidate, x)
            better = inside > depth
            best[better], depth[better] = candidate[better], inside[better]
        for i in np.flatnonzero(~(depth > 0)):  # not strictly inside any of them: every cell that can hold it
            cells = np.flatnonzero(np.all((x[i] >= self.low - self.slack[:, None])
                                          & (x[i] <= self.high + self.slack[:, None]), axis=1))
            if not len(cells):
                continue
            inside = self.depth(cells, np.broadcast_to(x[i], (len(cells), 3)))
            k = np.argmax(inside)
            if inside[k] >= -self.slack[cells[k]]:
                found[rows[i]] = cells[k]
        inner = depth > 0
        found[rows[inner]] = best[inner]
        return found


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
    into a cell to choose the side. A point counts as on the surface up to 1e-10 of the cell's size outside it.
    """
    a, x = _real(coefficients, 'coefficients'), _real(points, 'sampling points')
    if a.ndim not in (1, 2) or a.shape[-1] != prepared.ndof or not np.isfinite(a).all():
        raise ValueError(f'coefficients must be finite ({prepared.ndof},) or (K,{prepared.ndof})')
    if x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all():
        raise ValueError('sampling points must be finite (N,3)')
    fields = np.atleast_2d(a)
    batches = [slice(i, i + _BATCH) for i in range(0, len(x), _BATCH)]
    cells = np.zeros(len(x), dtype=np.int64)
    if batches:
        index = _Cells(prepared.mesh)
        for batch in batches:
            cells[batch] = index.locate(x[batch])
    outside = np.flatnonzero(cells < 0)
    if len(outside):
        raise PointOutsideSolid(outside)
    stress = np.zeros((len(fields), len(x), 3, 3))
    for batch in batches:
        stress[:, batch] = _evaluate(prepared, fields, cells[batch], x[batch])
    return PointStress(_immutable(stress if a.ndim == 2 else stress[0]), _immutable(prepared.mesh.cell_ids[cells]))
