"""Regression tests for defects that produced wrong results, crashes or hangs."""

import numpy as np
import pytest

import pyswmp

pytestmark = pytest.mark.slow


def global_model(velocity=4.0):
    """Constant-velocity model covering the whole sphere."""
    return pyswmp.create_constant_velocity_model(
        nx=90, ny=45, x0=-180.0, y0=-90.0, dx=4.0, dy=4.0, velocity=velocity, cushion_nodes=3
    )


def regional_model(x0=110.0):
    """Constant-velocity regional model."""
    return pyswmp.create_constant_velocity_model(
        nx=50, ny=40, x0=x0, y0=-45.0, dx=0.5, dy=0.5, velocity=3.5
    )


def run(model, source, receivers, **options):
    """Run a single source with test defaults."""
    settings = {"max_iterations": 250, "ode_solver": 1, **options}
    tracker = pyswmp.WaveFrontTracker(model, pyswmp.TrackerOptions(**settings))
    return tracker.forward(np.array([source], float), np.array(receivers, float))


def great_circle(p, q, radius=6371.0):
    """Great circle distance in km between two (lon, lat) points."""
    (lon1, lat1), (lon2, lat2) = np.radians(p), np.radians(q)
    a = (
        np.sin((lat2 - lat1) / 2) ** 2
        + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2
    )
    return 2 * radius * np.arcsin(np.sqrt(a))


def bearing(p, q):
    """Initial great circle bearing from p to q, degrees clockwise from north."""
    (lon1, lat1), (lon2, lat2) = np.radians(p), np.radians(q)
    y = np.sin(lon2 - lon1) * np.cos(lat2)
    x = np.cos(lat1) * np.sin(lat2) - np.sin(lat1) * np.cos(lat2) * np.cos(lon2 - lon1)
    return np.degrees(np.arctan2(y, x)) % 360


@pytest.mark.parametrize("source", [(0.0, 0.0), (0.0, -10.0), (3.0, 10.0)])
def test_rays_cross_the_equator(source):
    receivers = [(x, y) for x in (-30, -10, 10, 30) for y in (-25, -5, 5, 25)]
    result = run(global_model(), source, receivers, max_iterations=350)
    assert sorted(result.receiver_ids) == list(range(1, 17))
    exact = [great_circle(source, receivers[i - 1]) / 4.0 for i in result.receiver_ids]
    np.testing.assert_allclose(result.travel_times, exact, rtol=3e-3)


def test_heterogeneous_model_crossing_the_equator_is_reciprocal():
    x, y = np.meshgrid(np.arange(61), np.arange(61), indexing="ij")
    velocities = (3.5 + 0.2 * np.sin(x / 9) + 0.2 * np.cos(y / 7)).astype(np.float32)
    model = pyswmp.VelocityModel2D(velocities, 100.0, -30.0, 1.0, 1.0)
    a, b = (118.0, -17.0), (139.0, 14.0)
    there = run(model, a, [b]).travel_times[0]
    back = run(model, b, [a]).travel_times[0]
    assert there == pytest.approx(back, rel=2e-3)


@pytest.mark.parametrize("lat", [-30.0, 0.0, 30.0])
def test_azimuth_is_propagation_direction_clockwise_from_north(lat):
    source = (0.0, lat)
    receivers = [
        (0.5, lat + 14),
        (12, lat + 9),
        (14, lat),
        (0.5, lat - 14),
        (-14, lat),
        (-11, lat + 8),
    ]
    result = run(global_model(), source, receivers)
    assert len(result.azimuths) == len(receivers)
    for i, azimuth in zip(result.receiver_ids, result.azimuths, strict=True):
        expected = (bearing(receivers[i - 1], source) + 180) % 360
        assert abs((azimuth - expected + 180) % 360 - 180) < 1.0


@pytest.mark.parametrize("iterations", [(50, 400), (400, 50, 300)])
def test_max_iterations_can_change_within_a_process(iterations):
    counts = [
        len(run(global_model(), (0, -10), [(5, -20)], max_iterations=n).travel_times)
        for n in iterations
    ]
    assert counts == [int(n >= 300) for n in iterations]


def test_forward_without_options():
    tracker = pyswmp.WaveFrontTracker(regional_model())
    result = tracker.forward(np.array([[125.0, -35.0]]), np.array([[120.0, -30.0]]))
    assert len(result.travel_times) == 1


@pytest.mark.parametrize("source", [(0.0, 0.0), (10.0, 60.0), (-20.0, -80.0)])
def test_wavefront_reaching_the_poles_terminates(source):
    receivers = [(source[0] + 20, 0.9 * source[1])]
    result = run(global_model(), source, receivers, max_iterations=1000)
    exact = great_circle(source, receivers[0]) / 4.0
    assert result.travel_times[0] == pytest.approx(exact, rel=5e-3)


def test_travel_time_is_independent_of_model_origin():
    # nx * dx is 25: x0 = 25 used to hang, other origins changed the node spacing
    times = [
        run(regional_model(x0), (x0 + 12, -35.0), [(x0 + 8, -30.0)]).travel_times[0]
        for x0 in (0.0, 25.0, 110.0)
    ]
    np.testing.assert_allclose(times, times[0], rtol=1e-5)
    assert times[0] == pytest.approx(great_circle((12, -35), (8, -30)) / 3.5, rel=1e-3)


def test_cartesian_coordinates():
    model = pyswmp.create_constant_velocity_model(
        nx=60, ny=60, x0=0.0, y0=0.0, dx=10.0, dy=10.0, velocity=3.0
    )
    result = run(model, (300, 300), [(420, 390), (300, 150)], coordinate_system=1, dt=1.0)
    np.testing.assert_allclose(result.travel_times, [50.0, 50.0], rtol=2e-3)
    np.testing.assert_allclose(result.azimuths, [53.13, 180.0], atol=1.0)


def test_cartesian_velocity_gradient():
    v0, g = 3.0, 0.004
    velocities = np.tile(v0 + g * 10.0 * np.arange(60, dtype=np.float32), (60, 1))
    model = pyswmp.VelocityModel2D(velocities, 0.0, 0.0, 10.0, 10.0)
    p, q = np.array([150.0, 200.0]), np.array([400.0, 200.0])
    vp = v0 + g * p[1]
    exact = np.arccosh(1 + g**2 * np.sum((p - q) ** 2) / (2 * vp * vp)) / g
    result = run(model, p, [q], coordinate_system=1, dt=1.0)
    assert result.travel_times[0] == pytest.approx(exact, rel=1e-3)


def test_earth_radius_scales_travel_time():
    args = regional_model(), (125, -35), [(120, -30)]
    full = run(*args).travel_times[0]
    half = run(*args, earth_radius=6371.0 / 2).travel_times[0]
    assert half == pytest.approx(full / 2, rel=2e-3)


@pytest.mark.parametrize("ode_solver", [1, 2, 3])
def test_all_solvers_agree_with_great_circle(ode_solver):
    source, receiver = (0.0, -40.0), (30.0, -35.0)
    result = run(global_model(), source, [receiver], ode_solver=ode_solver, dt=20.0)
    exact = great_circle(source, receiver) / 4.0
    assert result.travel_times[0] == pytest.approx(exact, rel=2e-3)


@pytest.mark.parametrize("interpolator", [1, 2])
def test_spreading_in_uniform_medium(interpolator):
    source, receivers = (125, -35), [(120, -30), (128, -33), (125.3, -29), (117, -36)]
    result = run(
        regional_model(),
        source,
        receivers,
        computation_mode=2,
        interpolator=interpolator,
        max_iterations=100,
    )
    assert len(result.spreading_factors) == len(receivers)
    # on a uniform sphere the spreading is proportional to sin(distance)
    delta = [great_circle(source, receivers[i - 1]) / 6371.0 for i in result.receiver_ids]
    # and equals the ray tube width for evenly spaced rays
    width = 6371.0 * np.sin(delta) * 2 * np.pi / 75
    np.testing.assert_allclose(result.spreading_factors, width, rtol=0.1)


@pytest.mark.parametrize("interpolator", [1, 2])
def test_spreading_does_not_drift_when_nodes_are_inserted(interpolator):
    source = (0.0, -45.0)
    receivers = [(x, y) for x in range(-50, 51, 10) for y in range(-85, -4, 8) if x or y != -45]
    result = run(
        global_model(),
        source,
        receivers,
        computation_mode=2,
        interpolator=interpolator,
        max_iterations=280,
    )
    first = result.arrival_numbers == 1
    assert first.sum() > 80
    ids = result.receiver_ids[first]
    delta = np.array([great_circle(source, receivers[i - 1]) / 6371.0 for i in ids])
    width = 6371.0 * np.sin(delta) * 2 * np.pi / 75
    np.testing.assert_allclose(result.spreading_factors[first], width, rtol=0.05)


def test_jacobian_matches_finite_differences():
    rng = np.random.default_rng(1)
    x, y = np.meshgrid(np.arange(20), np.arange(20), indexing="ij")
    velocities = (3.5 + 0.1 * np.sin(x / 3) * np.cos(y / 4)).astype(np.float32)
    direction = rng.standard_normal((20, 20)).astype(np.float32)
    source, receivers = (104.3, -38.2), [(114.1, -27.7), (113.2, -36.9), (105.8, -26.4)]
    cushion = 3
    # the step must be large against, and the sampling fine enough for, the numerical noise
    eps = 0.05
    settings = {"dt": 1.0, "max_iterations": 700, "n_bichar_nodes": 400}

    def model(eps):
        return pyswmp.VelocityModel2D(
            velocities + eps * direction, 100.0, -42.0, 1.0, 1.0, cushion_nodes=cushion
        )

    base = run(model(0.0), source, receivers, extract_frechet=True, **settings)
    predicted = base.to_sparse_jacobian() @ np.pad(direction, cushion, mode="edge").ravel()
    plus, minus = (run(model(e), source, receivers, **settings).travel_times for e in (eps, -eps))
    np.testing.assert_allclose(predicted, (plus - minus) / (2 * eps), rtol=0.03, atol=0.4)


def test_wavefront_extraction():
    source = (0.0, 0.0)
    result = run(
        global_model(),
        source,
        [(5, 5)],
        extract_wavefronts=True,
        wavefront_interval=40,
        max_iterations=200,
    )
    wavefronts = result.wavefronts[1]
    times = result.wavefront_times[1]
    np.testing.assert_allclose(times, [(40 * k - 1) * 5.0 for k in range(1, 6)])
    assert len(wavefronts) == len(times)
    for time, wavefront in zip(times, wavefronts, strict=True):
        distances = [great_circle(source, p) for p in wavefront]
        np.testing.assert_allclose(distances, 4.0 * time, rtol=1e-2)
        np.testing.assert_array_equal(wavefront[0], wavefront[-1])


def test_wavefronts_are_split_at_the_model_boundary():
    result = run(
        regional_model(),
        (125, -35),
        [(120, -30)],
        extract_wavefronts=True,
        wavefront_interval=50,
    )
    wavefronts = result.wavefronts[1]
    # the first wavefront is complete, the later ones have left the model in places
    np.testing.assert_array_equal(wavefronts[0][0], wavefronts[0][-1])
    times = result.wavefront_times[1]
    assert len(wavefronts) == len(times) > len(np.unique(times))
    assert all(np.any(w[0] != w[-1]) for w in wavefronts[1:])
    # no segment may jump across the model
    assert max(np.abs(np.diff(w, axis=0)).max() for w in wavefronts) < 3.0


def test_plane_wave_sources_are_rejected():
    tracker = pyswmp.WaveFrontTracker(regional_model())
    source = pyswmp.Sources(np.array([[125.0, -35.0]]), source_type=2)
    with pytest.raises(NotImplementedError):
        tracker.forward(source, np.array([[120.0, -30.0]]))
