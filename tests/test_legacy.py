"""End-to-end tests of the file-based workflow and the legacy wrapper."""

import numpy as np
import pytest

import pyswmp
from pyswmp import _pyswmp as legacy

pytestmark = pytest.mark.slow

RECEIVERS = np.array([[120.0, -30.0], [130.0, -38.0], [121.0, -39.0]])
SOURCES = np.array([[125.0, -35.0], [127.0, -33.0]])


@pytest.fixture
def workflow(tmp_path, monkeypatch):
    """Write input files and return the model, options and config file name."""
    monkeypatch.chdir(tmp_path)
    model = pyswmp.create_gradient_velocity_model(
        nx=50, ny=40, x0=110.0, y0=-45.0, dx=0.5, dy=0.5, v0=3.0, gradient_x=0.01
    )
    options = pyswmp.TrackerOptions(
        max_iterations=150,
        extract_raypaths=True,
        extract_frechet=True,
        raypath_storage=3,
        wavefront_interval=20,
    )
    pyswmp.write_velocity_model_file(model, "model.vel")
    pyswmp.write_sources_file(pyswmp.Sources(SOURCES, source_type=1), "sources.dat")
    pyswmp.write_receivers_file(pyswmp.Receivers(RECEIVERS), "receivers.dat")
    pyswmp.write_config_file(
        "rat.in", "model.vel", "sources.dat", "receivers.dat", "output", options
    )
    return model, options, "rat.in"


def test_config_file_matches_file_free_results(workflow):
    model, options, config = workflow
    expected = pyswmp.WaveFrontTracker(model, options).forward(SOURCES, RECEIVERS)
    with pytest.warns(DeprecationWarning):
        result = pyswmp.WaveFrontTracker(config).forward()
    np.testing.assert_allclose(result.travel_times, expected.travel_times, rtol=1e-5)


def test_legacy_tracker(workflow):
    model, options, config = workflow
    expected = pyswmp.WaveFrontTracker(model, options).forward(SOURCES, RECEIVERS)

    tracker = legacy.Visualisation()
    tracker.read_configuration(config)
    assert tracker.get_velint() == 2
    tracker.forward()
    predictions = tracker.get_predictions()
    np.testing.assert_allclose(predictions[:, 3], expected.travel_times, rtol=1e-5)
    np.testing.assert_allclose(predictions[:, 4], expected.azimuths, atol=1e-2)

    tracker.read_jacobian()
    jacobian = tracker.get_jacobian()
    reference = expected.to_sparse_jacobian()
    assert jacobian.shape == reference.shape
    np.testing.assert_allclose(jacobian.toarray(), reference.toarray(), atol=1e-3)

    # only some of the arrivals have been observed
    observed = [1, 2, 4]
    with open("observed.dat", "w") as f:
        f.write(f"{len(observed)}\n")
        for source, receiver, arrival, time, azimuth in predictions[observed, :5]:
            f.write(f"{source:.0f} {receiver:.0f} {arrival:.0f} {time} {azimuth} 0.1\n")
    tracker.read_observations("observed.dat")
    tracker.join_observations_and_predictions()
    joint = tracker.get_joint_jacobian()
    np.testing.assert_allclose(joint.toarray(), jacobian.toarray()[observed])

    tracker.read_raypaths()
    tracker.read_wavefronts()
    assert tracker.rp and tracker.wf


def test_legacy_model_vector_round_trip(workflow):
    model, _, config = workflow
    tracker = legacy.WaveFrontTracker()
    tracker.read_configuration(config)
    vector = tracker.get_model_vector()
    c = model.cushion_nodes
    np.testing.assert_allclose(vector, np.pad(model.velocities, c, mode="edge").ravel(), rtol=1e-6)
    tracker.set_model_vector(vector.astype(np.float64) * 1.1)
    np.testing.assert_allclose(tracker.get_model_vector(), vector * 1.1, rtol=1e-6)
    with pytest.raises(ValueError):
        tracker.set_model_vector(vector[:-1])


def test_legacy_figures(workflow):
    import matplotlib

    matplotlib.use("Agg")
    tracker = legacy.Visualisation()
    tracker.read_configuration(workflow[2])
    assert tracker.get_model_figure(2, 3) is not None
    assert (tracker.resamod.nx, tracker.resamod.ny) == (2 * 49 + 1, 3 * 39 + 1)
    matplotlib.pyplot.close("all")


@pytest.mark.parametrize("cls", [pyswmp.VelocityModelGenerator, pyswmp.ObservationGenerator])
def test_legacy_generators_load_the_library(cls):
    assert cls().swmp is not None
