import numpy as np

import mcdc
import mcdc.numba_types as type_
from mcdc.constant import HISTORY_FIELDS
from mcdc.transport.particle import copy
from mcdc.transport.particle_bank import activate_particle
from mcdc.transport.simulation import step_particle


def test_copy_particle_data_to_active_particle():
    source = np.zeros(1, dtype=type_.particle_data)
    target = np.zeros(1, dtype=type_.particle)

    values = {
        "x": 1.0,
        "y": 2.0,
        "z": 3.0,
        "t": 4.0,
        "ux": 0.1,
        "uy": 0.2,
        "uz": 0.3,
        "E": 8.0,
        "w": 9.0,
        "particle_type": 10,
        "rng_seed": 11,
        "history_ID": 12,
    }
    for field, value in values.items():
        source[0][field] = value

    copy(target, source)

    for field, value in values.items():
        assert target[0][field] == value


def test_history_loss_reasons(prepare_simulation):
    # One source is outside the model. The other has no finite event ahead.
    material = mcdc.Material.multigroup(capture=np.array([1e-20]), speed=np.ones(1))
    cell = mcdc.Cell(region=+mcdc.Surface.PlaneX(x=0.0), fill=material)

    def configure(sim):
        sim.settings.history_diagnostics = True
        sim.settings.N_particle = 2

    container, data = prepare_simulation(
        cells=[cell], sources=[mcdc.Source(energy=0)], configure=configure
    )
    simulation = container[0]
    for i, x in enumerate([-1.0, 1.0]):
        particle = np.zeros(1, dtype=type_.particle)
        activate_particle(particle)
        particle["x"] = x
        particle["ux"] = 1.0
        particle["rng_seed"] = 1
        particle["history_ID"] = i
        step_particle(particle, simulation, data)
        assert not particle[0]["alive"]

    start = simulation["history_counts_offset"]
    counts = data[start : start + simulation["history_counts_length"]].reshape(2, -1)
    np.testing.assert_array_equal(
        counts[:, HISTORY_FIELDS.index("lost_geometry")], [1, 0]
    )
    np.testing.assert_array_equal(
        counts[:, HISTORY_FIELDS.index("lost_no_event")], [0, 1]
    )
    assert counts.sum() == 2
