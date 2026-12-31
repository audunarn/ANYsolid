"""Stress at chosen points: exact for fields the elements hold, one-sided, typed refusals."""
import subprocess
import sys
import numpy as np
import pytest
from skfem import MeshTet
from anysolid import SolidMesh, prepare
from anysolid.sampling import PointOutsideSolid, stress_at_points

E, NU = 210e9, .3
MU, LAM = E / (2 * (1 + NU)), E * NU / ((1 + NU) * (1 - 2 * NU))


def box(order, refine=2, **kwargs):
    m = MeshTet().refined(refine)
    t = m.t.T.copy()
    d = m.p.T[t[:, 1:]] - m.p.T[t[:, :1]]
    flip = np.linalg.det(d) < 0
    t[flip, 2:] = t[flip, :1:-1]
    return prepare(SolidMesh(m.p.T, t, **kwargs), dict(elastic_modulus=E, poisson_ratio=NU), order=order)


def coefficients(p, field):
    return field(p.coefficient_coordinates)[np.arange(p.ndof), p.coefficient_components]


def hooke(gradient):
    strain = (gradient + np.swapaxes(gradient, -1, -2)) / 2
    return 2 * MU * strain + LAM * np.trace(strain, axis1=-2, axis2=-1)[..., None, None] * np.eye(3)


def close(got, want):
    np.testing.assert_allclose(got, want, rtol=0, atol=1e-10 * np.max(np.abs(want)))


@pytest.mark.parametrize('order', [1, 2])
def test_affine_field_is_exact_anywhere(order):
    rng = np.random.default_rng(1)
    p, g = box(order), rng.normal(size=(3, 3)) * 1e-3
    x = np.vstack([rng.random((200, 3)), [[0, 0, 0], [1, 1, 1], [.5, .5, .5], [1, .25, .5]]])
    got = stress_at_points(p, coefficients(p, lambda c: c @ g.T + .1), x)
    close(got.stress, np.broadcast_to(hooke(g), (len(x), 3, 3)))


def test_quadratic_field_is_exact_with_p2():
    rng = np.random.default_rng(2)
    p, h = box(2, 1), rng.normal(size=(3, 3, 3)) * 1e-3  # u_i = h_ijk x_j x_k
    x = rng.random((200, 3))
    gradient = np.einsum('ijk,nk->nij', h + np.swapaxes(h, 1, 2), x)
    close(stress_at_points(p, coefficients(p, lambda c: np.einsum('ijk,nj,nk->ni', h, c, c)), x).stress, hooke(gradient))


@pytest.mark.parametrize('order', [1, 2])
def test_agrees_with_recover_at_its_own_points_for_any_field(order):
    p = box(order, 1, cell_ids=np.arange(40) * 7 + 3)
    a = np.random.default_rng(3).normal(size=p.ndof)
    r = p.recover(a)
    got = stress_at_points(p, a, r.coordinates.reshape(-1, 3))
    close(got.stress, r.stress.reshape(-1, 3, 3))
    np.testing.assert_array_equal(got.cell_ids, np.repeat(r.cell_ids, r.coordinates.shape[1]))
    assert got.tensor_convention == r.tensor_convention


def test_several_fields_at_once_give_the_same_bits_as_one_by_one():
    rng = np.random.default_rng(4)
    p, x = box(2, 1), rng.random((20, 3))
    fields = rng.normal(size=(3, p.ndof))
    got = stress_at_points(p, fields, x)
    assert got.stress.shape == (3, 20, 3, 3)
    for one, field in zip(got.stress, fields):
        np.testing.assert_array_equal(one, stress_at_points(p, field, x).stress)


def test_value_is_one_sided_and_names_its_cell():
    # two cells over the face x+y+z=1; only the far corner moves, so the near cell carries no stress
    x = np.array([[0., 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]])
    p = prepare(SolidMesh(x, [[0, 1, 2, 3], [1, 2, 3, 4]] if np.linalg.det(x[[2, 3, 4]] - x[1]) > 0
                          else [[0, 1, 2, 3], [1, 3, 2, 4]], cell_ids=[5, 9]),
                dict(elastic_modulus=E, poisson_ratio=NU), order=1)
    a = coefficients(p, lambda c: np.where(np.all(c == 1, axis=1)[:, None], 1e-3, 0.) * np.ones(3))
    face = np.full(3, 1 / 3)
    near, far, on = (stress_at_points(p, a, [face + s]) for s in (-1e-6, 1e-6, 0.))
    assert (near.cell_ids[0], far.cell_ids[0]) == (5, 9)
    assert not near.stress.any() and np.abs(far.stress).max() > 1e6
    np.testing.assert_array_equal(on.stress, near.stress if on.cell_ids[0] == 5 else far.stress)


def test_the_holding_cell_is_found_when_its_centroid_is_far():
    # a fan of 200 thin cells whose centroids are nearer to the point than that of the one large cell holding it
    n = 200
    s = np.linspace(0, 1, n + 1)
    fan = np.column_stack([.01 * s, np.zeros(n + 1), np.full(n + 1, -1e-3)])
    x = np.vstack([[[-50, -50, 0], [50, -50, 0], [0, 50, 0], [0, 0, 50]], fan, [[0, .01, -1e-3], [0, 0, -2e-3]]])
    cells = [[0, 1, 2, 3]] + [[4 + i, 5 + i, 5 + n, 6 + n] for i in range(n)]
    cells = [c if np.linalg.det(x[c[1:]] - x[c[0]]) > 0 else [c[0], c[2], c[1], c[3]] for c in cells]
    p = prepare(SolidMesh(x, cells), dict(elastic_modulus=E, poisson_ratio=NU), order=1)
    g = np.diag([1e-3, 0, 0])
    got = stress_at_points(p, coefficients(p, lambda c: c @ g), [[0., 0., 1e-4]])
    assert got.cell_ids[0] == 0
    close(got.stress[0], hooke(g))


def test_points_outside_are_refused_and_named():
    p = box(1, 1)
    with pytest.raises(PointOutsideSolid, match='2 sampling points') as error:
        stress_at_points(p, np.zeros(p.ndof), [[.5, .5, .5], [1.001, .5, .5], [.2, .2, .2], [-3, 0, 0]])
    assert error.value.rows == (1, 3)


@pytest.mark.parametrize('a,x', [
    (np.zeros(5), [[.1, .1, .1]]), (np.zeros((1, 1, 24)), [[.1, .1, .1]]), (np.full(24, np.nan), [[.1, .1, .1]]),
    (np.zeros(24), [.1, .1, .1]), (np.zeros(24), [[.1, .1]]), (np.zeros(24), [[.1, np.nan, .1]])])
def test_bad_input_is_refused(a, x):
    p = box(1, 0)
    assert p.ndof == 24
    with pytest.raises(ValueError):
        stress_at_points(p, a, x)


def test_no_points_and_no_fields_give_empty_results():
    p = box(1, 0)
    got = stress_at_points(p, np.zeros(p.ndof), np.zeros((0, 3)))
    assert got.stress.shape == (0, 3, 3) and got.cell_ids.shape == (0,)
    assert stress_at_points(p, np.zeros((0, p.ndof)), [[.5, .5, .5]]).stress.shape == (0, 1, 3, 3)


def test_results_are_read_only_and_importing_anysolid_stays_light():
    p = box(1, 0)
    got = stress_at_points(p, np.zeros(p.ndof), [[.5, .5, .5]])
    assert not got.stress.flags.writeable and not got.cell_ids.flags.writeable
    code = 'import sys, anysolid; assert not {"skfem", "anysolid.sampling"} & set(sys.modules)'
    subprocess.run([sys.executable, '-c', code], check=True)
