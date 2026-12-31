"""Stress of a solved field at chosen points, one-sided, from the cell that holds the point."""
from dataclasses import dataclass
import numpy as np
from scipy.spatial import cKDTree
from .mesh import _immutable

_INSIDE = -1e-10  # smallest barycentric coordinate that still counts as inside (rounding)
_NEAR = 64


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


def _barycentric(corners, points):
    edges = np.transpose(corners[:, 1:] - corners[:, :1], (0, 2, 1))
    local = np.linalg.solve(edges, (points - corners[:, 0])[:, :, None])[:, :, 0]
    return np.column_stack([1.0 - local.sum(axis=1), local]).min(axis=1)


def _locate(mesh, points):
    """Row of the cell in which each point lies deepest among the nearest cells; exhaustive before refusing."""
    corners = mesh.coordinates[mesh.cells]
    _, near = cKDTree(corners.mean(axis=1)).query(points, min(_NEAR, len(corners)))
    near = np.asarray(near).reshape(len(points), -1)  # k=1 gives a vector
    found, depth = near[:, 0].astype(np.int64), np.full(len(points), -np.inf)
    for candidate in near.T:
        inside = _barycentric(corners[candidate], points)
        better = inside > depth
        found[better], depth[better] = candidate[better], inside[better]
    for i in np.flatnonzero(depth < _INSIDE):
        inside = _barycentric(corners, np.broadcast_to(points[i], (len(corners), 3)))
        found[i] = np.argmax(inside)
        depth[i] = inside[found[i]]
    outside = np.flatnonzero(~(depth >= _INSIDE))
    if len(outside):
        raise PointOutsideSolid(outside)
    return found


def stress_at_points(prepared, coefficients, points):
    """Stress of one ``(ndof,)`` or several ``(K,ndof)`` fields of a prepared solid at points ``(N,3)`` in metres.

    The gradient of the P1/P2 field is evaluated at the point itself in the one
    cell that holds it: nothing is averaged, smoothed or extrapolated, so the
    value is that of the discrete field. The stress jumps between cells. A point
    on a shared face, edge or vertex gets the value of one of its cells, and
    ``cell_ids`` says which; move the point into a cell to choose the side.
    """
    a = np.asarray(coefficients, dtype=float)
    if a.ndim not in (1, 2) or a.shape[-1] != prepared.ndof or not np.isfinite(a).all():
        raise ValueError(f'coefficients must be finite ({prepared.ndof},) or (K,{prepared.ndof})')
    x = np.asarray(points, dtype=float)
    if x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all():
        raise ValueError('sampling points must be finite (N,3)')
    fields = np.atleast_2d(a)
    if len(x):
        cells = _locate(prepared.mesh, x)
        basis = prepared._basis
        reference = basis.mapping.invF(x.T[:, :, None], tind=cells)
        dofs = basis.element_dofs[:, cells]
        gradient = np.zeros((len(fields), 3, 3, len(x)))
        for k in range(basis.Nbfun):
            shape = basis.elem.gbasis(basis.mapping, reference, k, tind=cells)[0].grad[:, :, :, 0]
            for row, field in zip(gradient, fields):
                row += field[dofs[k]][None, None, :] * shape
        strain = 0.5 * (gradient + np.transpose(gradient, (0, 2, 1, 3)))
        trace = strain[:, 0, 0] + strain[:, 1, 1] + strain[:, 2, 2]
        stress = 2.0 * prepared._mu * strain + prepared._lam * trace[:, None, None, :] * np.eye(3)[None, :, :, None]
        stress = np.moveaxis(stress, -1, 1)
    else:
        cells, stress = np.zeros(0, dtype=np.int64), np.zeros((len(fields), 0, 3, 3))
    return PointStress(_immutable(stress if a.ndim == 2 else stress[0]), _immutable(prepared.mesh.cell_ids[cells]))
