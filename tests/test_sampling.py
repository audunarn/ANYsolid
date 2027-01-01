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


def solid(x, cells, **kwargs):
    x = np.asarray(x, dtype=float)
    cells = [c if np.linalg.det(x[c[1:]] - x[c[0]]) > 0 else [c[0], c[2], c[1], c[3]] for c in cells]
    return prepare(SolidMesh(x, cells, **kwargs), dict(elastic_modulus=E, poisson_ratio=NU), order=1)


def test_a_near_miss_among_the_nearest_cells_does_not_hide_the_holding_cell():
    # the holding cell is tall, so 65 cells below the face have nearer centroids; the point is one rounding
    # step above the face, and the cell below misses it by less than any tolerance
    z, n = 1e6, 64
    s = np.linspace(0, 1, n + 1)
    fan = np.column_stack([500000.3 + .4 * s, np.full(n + 1, .3), np.full(n + 1, z - 1)])
    x = np.vstack([[[499999, -1, z], [500002, -1, z], [500000.5, 2, z], [500000.5, .5, z + 100], [500000.5, .5, z - 2]],
                   fan, [[500000.5, .6, z - 1], [500000.5, .5, z - 1.1]]])
    cells = [[0, 1, 2, 3], [0, 1, 2, 4]] + [[5 + i, 6 + i, 6 + n, 7 + n] for i in range(n)]
    p = solid(x, cells, cell_ids=np.arange(len(cells)) + 100)
    point = [500000.5, .5, np.nextafter(z, np.inf)]
    assert stress_at_points(p, np.zeros(p.ndof), [point]).cell_ids[0] == 100


def test_a_point_on_the_face_of_a_very_flat_cell_is_inside():
    a, b = np.array([.625, -.5625, -.75]), np.array([.9375, -.4375, .6875])
    p = solid([[0, 0, 0], a, b, (a + b) / 2 + [0, 0, 2.**-20]], [[0, 1, 2, 3]])
    assert stress_at_points(p, np.zeros(p.ndof), [(a + b) / 4]).cell_ids[0] == 0


def test_how_far_outside_still_counts_as_on_the_surface():
    p = box(1, 1)
    assert stress_at_points(p, np.zeros(p.ndof), [[.25, .3, -1e-11]]).stress.shape == (1, 3, 3)
    with pytest.raises(PointOutsideSolid):
        stress_at_points(p, np.zeros(p.ndof), [[.25, .3, -1e-9]])


@pytest.mark.parametrize('point', [[1e155, 0, 0], [0, -1e300, 1e300]])
def test_a_point_at_an_enormous_distance_is_outside(point):
    p = box(1, 0)
    with pytest.raises(PointOutsideSolid):
        stress_at_points(p, np.zeros(p.ndof), [point])


@pytest.mark.parametrize('make', [
    lambda a, x: (a + 1j, x), lambda a, x: (a, np.asarray(x) + 0j), lambda a, x: (a.astype(str), x),
    lambda a, x: ([None] * len(a), x), lambda a, x: (a.astype(bool), x), lambda a, x: ([10**400] * len(a), x),
    lambda a, x: (np.ma.masked_equal(a, 0), x), lambda a, x: (a, np.ma.masked_equal(x, .5))])
def test_values_that_are_not_real_numbers_are_refused(make):
    p = box(1, 0)
    with pytest.raises(ValueError):
        stress_at_points(p, *make(np.zeros(p.ndof), [[.5, .5, .5]]))


@pytest.mark.parametrize('order', [1, 2])
def test_several_points_in_a_mesh_of_one_cell(order):
    p = prepare(SolidMesh(np.vstack([np.zeros(3), np.eye(3)]), [[0, 1, 2, 3]]),
                dict(elastic_modulus=E, poisson_ratio=NU), order=order)
    g = np.random.default_rng(11).normal(size=(3, 3)) * 1e-4
    got = stress_at_points(p, coefficients(p, lambda c: c @ g.T), [[.1, .1, .1], [.2, .3, .1], [.05, .6, .2]])
    np.testing.assert_array_equal(got.cell_ids, [0, 0, 0])
    close(got.stress, np.broadcast_to(hooke(g), (3, 3, 3)))


def test_a_large_batch_gives_the_same_bits_as_its_parts_and_names_the_right_rows():
    from anysolid import sampling
    rng = np.random.default_rng(12)
    p, n = box(2, 1), 2 * sampling._BATCH + 5
    a, x = rng.normal(size=(2, p.ndof)), rng.random((n, 3))
    got = stress_at_points(p, a, x)
    part = stress_at_points(p, a, x[-20:])
    np.testing.assert_array_equal(got.stress[:, -20:], part.stress)
    np.testing.assert_array_equal(got.cell_ids[-20:], part.cell_ids)
    x[[3, n - 1]] = 2.
    with pytest.raises(PointOutsideSolid) as error:
        stress_at_points(p, a, x)
    assert error.value.rows == (3, n - 1)


# -- review round 2: decisions without rounding -------------------------------------------------
def test_the_side_of_a_slanted_face_is_decided_exactly():
    face = np.array([[0, 0, 0], [-2, -2, -2], [1, -1, 2.]])
    p = solid(np.vstack([face, [[-1, 0, 0], [1, 0, 0]]]), [[0, 1, 2, 3], [0, 1, 2, 4]], cell_ids=[10, 20])
    for towards, cell in ((-np.inf, 10), (np.inf, 20)):
        got = stress_at_points(p, np.zeros(p.ndof), [[np.nextafter(-.25, towards), -.75, 0]])
        assert got.cell_ids[0] == cell


def test_random_points_one_rounding_step_from_a_shared_face_get_the_right_side():
    from fractions import Fraction
    rng = np.random.default_rng(21)
    checked = 0
    for _ in range(60):
        shift = rng.choice([0., 1e3, 1e6])
        x = rng.random((5, 3)) + shift
        normal = np.cross(x[1] - x[0], x[2] - x[0])
        side = (x[3:] - x[0]) @ normal
        if side[0] * side[1] >= 0 or min(abs(side)) < 1e-2:
            continue
        p = solid(x, [[0, 1, 2, 3], [0, 1, 2, 4]])
        for point in rng.dirichlet((3, 3, 3), 10) @ x[:3]:
            rows = [[Fraction(float(b)) - Fraction(float(a)) for a, b in zip(x[0], q)] for q in (x[1], x[2], point)]
            (a, b, c), (d, e, f), (g, h, i) = rows
            exact = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
            if exact == 0:
                continue
            checked += 1
            got = stress_at_points(p, np.zeros(p.ndof), [point]).cell_ids[0]
            assert got == (0 if (exact > 0) == (side[0] > 0) else 1)
    assert checked > 100


def test_a_point_on_the_face_of_a_needle_triangle_is_inside():
    a = np.array([0.5705062280777611, 0.5717187150523841, 0.9382720350456566])
    b = np.array([0.2852531169092458, 0.28585935678086116, 0.46913601430310337])
    p = solid([[0, 0, 0], a, b, [0, 0, 1]], [[0, 1, 2, 3]])
    assert stress_at_points(p, np.zeros(p.ndof), [(a + b) / 4]).cell_ids[0] == 0


def test_a_point_taken_as_on_the_surface_gets_the_value_at_the_surface():
    x = [[0, 0, 0], [100, 0, 0], [0, 100, 0], [0, 0, 1e-9]]
    p = prepare(SolidMesh(x, [[0, 1, 2, 3]]), dict(elastic_modulus=E, poisson_ratio=NU), order=2)
    a = coefficients(p, lambda c: np.stack([1e-12 * (c[:, 2] / 1e-9) ** 2, 0 * c[:, 0], 0 * c[:, 0]], axis=1))
    got = stress_at_points(p, a, [[25, 25, 0], [25, 25, -5e-9]]).stress
    assert np.abs(got[0]).max() < 1e-3
    np.testing.assert_allclose(got[1], got[0], atol=1e-3)


def test_complex_values_inside_object_arrays_and_masks_inside_lists_are_refused():
    p = box(1, 0)
    a = np.zeros(p.ndof, dtype=object)
    a[3] = np.complex128(1e-3j)
    with pytest.raises(ValueError):
        stress_at_points(p, a, [[.5, .5, .5]])
    with pytest.raises(ValueError):
        stress_at_points(p, [np.ma.masked_equal(np.zeros(p.ndof), 0)], [[.5, .5, .5]])


def test_an_enormous_mesh_is_no_index_error():
    p = solid(np.vstack([np.zeros(3), np.eye(3)]) * 1e80, [[0, 1, 2, 3]])
    with pytest.raises(PointOutsideSolid):
        stress_at_points(p, np.zeros(p.ndof), [[1e80, 1e80, 1e80]])


def test_many_points_on_the_surface_are_quick():
    import time
    p = box(1, 4)
    assert len(p.mesh.cells) > 20000
    x = np.random.default_rng(5).random((1000, 3))
    x[:, 2] = 0
    start = time.perf_counter()
    stress_at_points(p, np.zeros(p.ndof), x)
    assert time.perf_counter() - start < 5


def test_points_rounded_off_a_slanted_surface_are_found_quickly_at_the_nearest_surface_point():
    import time
    from anysolid import sampling
    p0 = box(1, 3)
    c, k = np.cos(.7), np.sin(.7)
    turn = np.array([[c, -k, 0], [k, c, 0], [0, 0, 1]]) @ np.array([[1, 0, 0], [0, c, -k], [0, k, c]])
    p = prepare(SolidMesh(p0.mesh.coordinates @ turn.T, p0.mesh.cells), dict(elastic_modulus=E, poisson_ratio=NU), order=1)
    x = np.random.default_rng(6).random((1000, 3))
    x[:, 2] = 0
    x = x @ turn.T
    start = time.perf_counter()
    found, moved = sampling._Cells(p.mesh).locate(x)
    assert time.perf_counter() - start < 10
    assert (found >= 0).all() and moved  # some really were outside by rounding
    for row, weights in moved.items():
        assert np.linalg.norm(weights @ p.mesh.coordinates[p.mesh.cells[found[row]]] - x[row]) < 1e-15


# -- review round 3 -----------------------------------------------------------------------------
def test_a_point_rounded_off_a_translated_flat_cell_is_not_extrapolated():
    t = 500000.
    u = np.spacing(t)
    h = 512 * u
    x = np.array([[0, 0, u], [1, 0, -1 + u], [0, 1, u], [0, 0, u + h]]) + t
    p = prepare(SolidMesh(x, [[0, 1, 2, 3]]), dict(elastic_modulus=E, poisson_ratio=NU), order=2)

    def field(c):
        apex = ((c[:, 2] - t - u) + (c[:, 0] - t)) / h
        return np.stack([1e-3 * h * apex ** 2, 0 * apex, 0 * apex], axis=1)

    got = stress_at_points(p, coefficients(p, field), [np.array([.25, .25, -.25]) + t]).stress
    assert np.abs(got).max() < 1


def test_the_surface_tolerance_does_not_apply_to_internal_faces():
    x = [[0, 0, 0], [0, 1, 0], [0, 0, 1], [-8, 0, 0], [1, 0, 1]]
    p = solid(x, [[0, 1, 2, 3], [0, 1, 2, 4]], cell_ids=[10, 20])
    with pytest.raises(PointOutsideSolid):
        stress_at_points(p, np.zeros(p.ndof), [[7.95e-10, .25, 3e-10]])
    assert stress_at_points(p, np.zeros(p.ndof), [[7.95e-10, .25, 9e-10]]).cell_ids[0] == 20


def test_rounded_surface_points_and_meshes_of_mixed_size_are_quick():
    import time
    fine = box(1, 4).mesh
    n = len(fine.coordinates)
    x = np.vstack([fine.coordinates, [[-20, -20, 1], [40, -20, 1], [-20, 40, 1], [0, 0, 11]]])
    cells = np.vstack([fine.cells, [[n, n + 1, n + 2, n + 3]]])
    p = solid(x, cells.tolist())
    points = np.random.default_rng(8).random((1000, 3))
    points[:500, 2] = -1e-16
    points[500:, :2] += 2  # on the base of the large cell, whose centre is far away
    points[500:, 2] = 1
    start = time.perf_counter()
    got = stress_at_points(p, np.zeros(p.ndof), points)
    assert time.perf_counter() - start < 5
    assert (got.cell_ids[500:] == len(cells) - 1).all()


def test_a_mesh_of_impossible_size_is_refused_not_answered_with_nan():
    p = solid(np.vstack([np.zeros(3), np.eye(3)]) * 1e155, [[0, 1, 2, 3]])
    with pytest.raises(ValueError):
        stress_at_points(p, np.zeros(p.ndof), [[2.5e154] * 3])


def test_masks_in_any_container_are_refused():
    from collections import UserList, deque
    p = box(1, 0)
    row = np.ma.masked_equal([.5, .5, 0.], 0)
    for kind in (list, tuple, deque, UserList):
        with pytest.raises(ValueError, match='masked|not deque|not UserList'):
            stress_at_points(p, np.zeros(p.ndof), kind([row]))


# -- review round 4 -----------------------------------------------------------------------------
def test_a_point_on_the_face_of_a_flat_cell_is_evaluated_on_that_face():
    b, c, h = np.array([9, 9, 2.]) / 16, np.array([5, 15, 14.]) / 16, 2.**-36
    q = (b + c) / 4
    p = prepare(SolidMesh([[0, 0, 0], b, c, q + [0, 0, h]], [[0, 1, 2, 3] if np.linalg.det([b, c, q + [0, 0, h]]) > 0
                                                             else [0, 2, 1, 3]]),
                dict(elastic_modulus=E, poisson_ratio=NU), order=2)
    normal = np.cross(b, c)

    def field(x):
        apex = x @ normal / (h * normal[2])
        return np.stack([1e-3 * h * apex ** 2, 0 * apex, 0 * apex], axis=1)

    assert np.abs(stress_at_points(p, coefficients(p, field), [q]).stress).max() < 1e-3


def test_long_thin_cells_do_not_make_every_cell_a_candidate():
    from anysolid import sampling
    base = box(1, 5).mesh
    x = base.coordinates * [32, 1, 1]
    cells = sampling._Cells(SolidMesh(x, base.cells))
    points = np.random.default_rng(9).random((500, 3)) * [32, 1, 1]
    tried = sum(tree.query_ball_point(points / scale, 1.001, p=np.inf, return_length=True).sum()
                for _members, tree, scale in cells.trees)
    assert tried < 500 * len(points) and len(base.cells) > 100000
    whole = cells.locate(points)[0]
    small = sampling._Cells(SolidMesh(x, base.cells))
    small.limit = 200  # the same in many small parts
    np.testing.assert_array_equal(whole, small.locate(points)[0])
    assert (whole >= 0).all()


class Lazy:
    """Like a dask or xarray array: gives plain values to NumPy and forgets what was missing."""

    def __array__(self, dtype=None, copy=None):
        return np.full(3, .2)


def test_only_numpy_arrays_and_lists_of_numbers_are_read():
    p = box(1, 0)
    a = np.zeros(p.ndof)
    assert stress_at_points(p, a.tolist(), [(.2, .2, np.float32(.2))]).stress.shape == (1, 3, 3)
    for points in (Lazy(), [Lazy()], memoryview(np.ma.masked_equal([[.2, .2, 0]], 0)), [[.2, .2, True]], '222'):
        with pytest.raises(ValueError, match='sampling points'):
            stress_at_points(p, a, points)


# -- review round 5 -----------------------------------------------------------------------------
@pytest.mark.parametrize('shift', [[1e6, 0, 0], [0, 1e6, 0], [1e6, 1e6, 0]])
def test_a_large_coordinate_along_a_face_does_not_widen_the_tolerance_across_it(shift):
    x = np.vstack([np.zeros(3), np.eye(3)]) * 1e-3 + shift
    p = solid(x, [[0, 1, 2, 3]])
    for depth, inside in ((-1e-9, False), (-1e-14, True)):
        point = np.array([.25e-3, .25e-3, depth]) + shift
        if inside:
            assert stress_at_points(p, np.zeros(p.ndof), [point]).cell_ids[0] == 0
        else:
            with pytest.raises(PointOutsideSolid):
                stress_at_points(p, np.zeros(p.ndof), [point])


# -- review round 6 -----------------------------------------------------------------------------
def test_a_point_rounded_off_a_sloped_face_is_on_the_surface():
    t, s, d = 1e6, 2.**-10, 2.**-35
    x = [[t, 0, 0], [t, s, 0], [t + s, 0, -s], [t, 0, -s]]
    p = solid(x, [[0, 1, 2, 3]])
    point = [t + (s / 4 - d), s / 4, -s / 4 + d]
    assert stress_at_points(p, np.zeros(p.ndof), [point]).cell_ids[0] == 0


def test_the_search_reaches_a_point_at_the_tolerance_on_either_side_of_a_flat_cell():
    p = solid([[0, 0, 0], [5e-10, 0, 0], [0, 1, 0], [0, 0, 1]], [[0, 1, 2, 3]])
    assert stress_at_points(p, np.zeros(p.ndof), [[-9e-11, .25, .25], [2.5e-10 + 9e-11, .25, .25]]).cell_ids.sum() == 0
    t = 1e6
    x = np.array([[0, 0, 0], [1.9e-6, 0, 0], [0, 5e-5, 0], [0, 0, 5e-5]]) + [t, 0, 0]
    p = solid(x, [[0, 1, 2, 3]])
    assert stress_at_points(p, np.zeros(p.ndof), [[t - 1.4e-9, 1e-5, 1e-5]]).cell_ids[0] == 0


# -- review round 7 -----------------------------------------------------------------------------
@pytest.mark.parametrize('axis', [0, 1, 2])
def test_rounding_along_one_axis_does_not_excuse_a_distance_along_another(axis):
    shift = np.eye(3)[axis] * 1e6
    p = solid(np.vstack([np.zeros(3), np.eye(3)]) + shift, [[0, 1, 2, 3]])
    point = np.full(3, .25)
    point[axis] = 1e6 - 2 * np.spacing(1e6)
    assert stress_at_points(p, np.zeros(p.ndof), [point]).cell_ids[0] == 0  # rounding explains this much
    point[(axis + 1) % 3] = -5e-10
    with pytest.raises(PointOutsideSolid):
        stress_at_points(p, np.zeros(p.ndof), [point])


class Millimetres(np.ndarray):
    unit = 'mm'


def test_array_types_that_carry_more_than_numbers_are_refused(tmp_path):
    p = box(1, 0)
    x = np.array([[.25, .25, .25]])
    with pytest.raises(ValueError, match='Millimetres'):
        stress_at_points(p, np.zeros(p.ndof), x.view(Millimetres))
    nested = []
    nested.append(nested)
    with pytest.raises(ValueError, match='nested'):
        stress_at_points(p, np.zeros(p.ndof), nested)
    stored = np.memmap(tmp_path / 'x', dtype=float, mode='w+', shape=(1, 3))
    stored[:] = x
    assert stress_at_points(p, np.zeros(p.ndof), stored).stress.shape == (1, 3, 3)
    del stored


# -- review round 8 -----------------------------------------------------------------------------
def test_points_rounded_off_faces_in_any_direction_far_from_the_origin_are_on_the_surface():
    t, s, d = 1e6, 2.**-10, 2.**-35
    p = solid([[t, 0, 0], [t + s, s / 32, 0], [t, s, 0], [t, 0, s]], [[0, 1, 2, 3]])
    point = [t + (s / 4 - d), (s / 4 - d) / 32, s / 4]
    assert stress_at_points(p, np.zeros(p.ndof), [point]).cell_ids[0] == 0
    rng = np.random.default_rng(31)
    for _ in range(40):
        x = rng.random((4, 3)) * 1e-3 + rng.choice([0, 1e3, 1e6], 3)
        if abs(np.linalg.det(x[1:] - x[0])) < 1e-11:
            continue
        p = solid(x, [[0, 1, 2, 3]])
        weights = rng.dirichlet((1, 1, 1), 12)
        origin = x[0]  # the products are formed near zero, the sum is rounded once
        points = origin + weights @ (x[:3] - origin)
        assert (stress_at_points(p, np.zeros(p.ndof), points).cell_ids == 0).all()


def test_masked_wrappers_and_number_types_with_units_are_refused():
    class Metre(float):
        unit = 'mm'

    class Millimetre(np.float64):
        unit = 'mm'

    class Lengths(list):
        unit = 'mm'

    p = box(1, 0)
    x = np.array([[.25, .25, .25]])
    for points in (np.ma.array(x.view(Millimetres)), np.ma.array(x), [[Metre(.2)] * 3], [[Millimetre(.2)] * 3], Lengths(x.tolist())):
        with pytest.raises(ValueError, match='sampling points'):
            stress_at_points(p, np.zeros(p.ndof), points)


def test_the_refusal_survives_the_way_to_another_process():
    import pickle
    error = pickle.loads(pickle.dumps(PointOutsideSolid((0, 2))))
    assert type(error) is PointOutsideSolid and error.rows == (0, 2) and '2 sampling points' in str(error)


def test_the_two_reasons_to_count_as_on_the_surface():
    # within 1e-10 of the cell's size, or explained by rounding (8 eps of the coordinate); not the sum of both
    p = solid(np.vstack([np.zeros(3), np.eye(3)]) + [1e6, 0, 0], [[0, 1, 2, 3]])
    step = np.spacing(1e6 - 1)
    allowed = 8 * np.finfo(float).eps * (1e6 + 1)
    for n in range(1, 40):
        point = [[1e6 - n * step, .25, .25]]
        if n * step <= allowed:
            assert stress_at_points(p, np.zeros(p.ndof), point).cell_ids[0] == 0
        else:
            with pytest.raises(PointOutsideSolid):
                stress_at_points(p, np.zeros(p.ndof), point)
