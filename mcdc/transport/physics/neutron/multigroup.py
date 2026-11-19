import math

from numba import njit

####

import mcdc.mcdc_get as mcdc_get
import mcdc.numba_types as type_
import mcdc.transport.geometry.motion as motion
import mcdc.transport.particle as particle_module
import mcdc.transport.particle_bank as particle_bank_module
import mcdc.transport.rng as rng
import mcdc.transport.util as util

from mcdc.constant import (
    COINCIDENCE_TOLERANCE_TIME,
    EVENT_TIME_CENSUS,
    PI,
    NEUTRON_MULTIGROUP_ENERGY_MIDPOINT,
    NEUTRON_MULTIGROUP_ENERGY_MIDPOINT_LOG,
    NEUTRON_MULTIGROUP_ENERGY_UNIFORM,
    NEUTRON_MULTIGROUP_ENERGY_UNIFORM_LOG,
    NEUTRON_REACTION_TOTAL,
    NEUTRON_REACTION_CAPTURE,
    NEUTRON_REACTION_ELASTIC_SCATTERING,
    NEUTRON_REACTION_FISSION,
    NEUTRON_REACTION_FISSION_DELAYED,
    NEUTRON_REACTION_FISSION_PROMPT,
)
from mcdc.transport.physics.util import scatter_direction
from mcdc.transport.distribution import sample_isotropic_direction

# ======================================================================================
# Applicability
# ======================================================================================


@njit
def applicable(particle_container, simulation, data):
    particle = particle_container[0]
    material = simulation["materials"][particle["material_ID"]]

    if not material["has_neutron_multigroup"]:
        return False

    if simulation["settings"]["neutron_multigroup"]["hybrid"]:
        mgxs_ID = material["neutron_multigroup_ID"]
        mgxs = simulation["neutron_multigroup_data"][mgxs_ID]

        E = particle["E"]
        E_min = mcdc_get.neutron_multigroup_data.energy_grid(0, mgxs, data)
        E_max = mcdc_get.neutron_multigroup_data.energy_grid_last(mgxs, data)

        if E < E_min or E >= E_max:
            return False

    return True


# ======================================================================================
# Particle attributes
# ======================================================================================


@njit
def particle_speed(particle_container, simulation, data):
    particle = particle_container[0]
    material = simulation["materials"][particle["material_ID"]]

    mgxs_ID = material["neutron_multigroup_ID"]
    mgxs = simulation["neutron_multigroup_data"][mgxs_ID]

    group = _get_energy_group(particle["E"], mgxs, simulation, data)

    return mcdc_get.neutron_multigroup_data.speed(group, mgxs, data)


# ======================================================================================
# Material properties
# ======================================================================================


@njit
def macro_xs(reaction_type, particle_container, simulation, data):
    particle = particle_container[0]
    material = simulation["materials"][particle["material_ID"]]

    mgxs_ID = material["neutron_multigroup_ID"]
    mgxs = simulation["neutron_multigroup_data"][mgxs_ID]

    group = _get_energy_group(particle["E"], mgxs, simulation, data)

    if reaction_type == NEUTRON_REACTION_TOTAL:
        return mcdc_get.neutron_multigroup_data.total(group, mgxs, data)
    elif reaction_type == NEUTRON_REACTION_CAPTURE:
        return mcdc_get.neutron_multigroup_data.capture(group, mgxs, data)
    elif reaction_type == NEUTRON_REACTION_ELASTIC_SCATTERING:
        return mcdc_get.neutron_multigroup_data.scatter(group, mgxs, data)
    elif reaction_type == NEUTRON_REACTION_FISSION:
        return mcdc_get.neutron_multigroup_data.fission(group, mgxs, data)
    return 0.0


@njit
def neutron_production_xs(reaction_type, particle_container, simulation, data):
    particle = particle_container[0]
    material = simulation["materials"][particle["material_ID"]]

    mgxs_ID = material["neutron_multigroup_ID"]
    mgxs = simulation["neutron_multigroup_data"][mgxs_ID]

    group = _get_energy_group(particle["E"], mgxs, simulation, data)

    # Total production
    if reaction_type == NEUTRON_REACTION_TOTAL:
        total = 0.0

        # Scattering production
        nu = mcdc_get.neutron_multigroup_data.nu_s(group, mgxs, data)
        xs = mcdc_get.neutron_multigroup_data.scatter(group, mgxs, data)
        total += nu * xs

        # Fission production
        nu, _, _ = _fission_multiplicities(particle["t"], group, mgxs, data)
        xs = mcdc_get.neutron_multigroup_data.fission(group, mgxs, data)
        total += nu * xs
        return total

    # Capture production (none)
    elif reaction_type == NEUTRON_REACTION_CAPTURE:
        return 0.0

    # Scattering production
    elif reaction_type == NEUTRON_REACTION_ELASTIC_SCATTERING:
        nu = mcdc_get.neutron_multigroup_data.nu_s(group, mgxs, data)
        xs = mcdc_get.neutron_multigroup_data.scatter(group, mgxs, data)
        return nu * xs

    # Fission production
    elif reaction_type == NEUTRON_REACTION_FISSION:
        nu, _, _ = _fission_multiplicities(particle["t"], group, mgxs, data)
        xs = mcdc_get.neutron_multigroup_data.fission(group, mgxs, data)
        return nu * xs

    # Prompt fission production
    elif reaction_type == NEUTRON_REACTION_FISSION_PROMPT:
        _, nu, _ = _fission_multiplicities(particle["t"], group, mgxs, data)
        xs = mcdc_get.neutron_multigroup_data.fission(group, mgxs, data)
        return nu * xs

    # Delayed neutron production
    elif reaction_type == NEUTRON_REACTION_FISSION_DELAYED:
        _, _, nu = _fission_multiplicities(particle["t"], group, mgxs, data)
        xs = mcdc_get.neutron_multigroup_data.fission(group, mgxs, data)
        return nu * xs

    # Unsupported default
    return 0.0


# ======================================================================================
# Collision
# ======================================================================================


@njit
def collision(
    particle_container,
    flight_data_container,
    interaction_data_container,
    program,
    data,
):
    simulation = util.access_simulation(program)
    particle = particle_container[0]

    # Implicit collision
    if simulation["technique"]["implicit_collision"]["active"]:
        implicit_collision(particle_container, flight_data_container, program, data)
        return

    # Get the reaction cross-sections
    SigmaT = macro_xs(NEUTRON_REACTION_TOTAL, particle_container, simulation, data)
    SigmaS = macro_xs(
        NEUTRON_REACTION_ELASTIC_SCATTERING, particle_container, simulation, data
    )
    SigmaF = macro_xs(NEUTRON_REACTION_FISSION, particle_container, simulation, data)

    # Implicit capture
    if simulation["technique"]["implicit_capture"]["active"]:
        SigmaC = macro_xs(
            NEUTRON_REACTION_CAPTURE, particle_container, simulation, data
        )
        particle["w"] *= (SigmaT - SigmaC) / SigmaT
        SigmaT -= SigmaC

    # Sample reaction type and perform the reaction
    xi = rng.lcg(particle_container) * SigmaT
    total = SigmaS
    if total > xi:
        scattering(particle_container, program, data)
    else:
        total += SigmaF
        if total > xi:
            fission(particle_container, program, data)
        else:
            particle["alive"] = False


@njit
def implicit_collision(particle_container, flight_data_container, program, data):
    simulation = util.access_simulation(program)
    settings = simulation["settings"]
    particle = particle_container[0]
    particle["alive"] = False
    if particle["w"] == 0.0:
        return

    # Expected neutron production from each reaction
    nuSigmaS = neutron_production_xs(
        NEUTRON_REACTION_ELASTIC_SCATTERING, particle_container, simulation, data
    )
    nuSigmaF = (
        neutron_production_xs(
            NEUTRON_REACTION_FISSION, particle_container, simulation, data
        )
        / simulation["k_eff"]
    )
    production = nuSigmaS + nuSigmaF
    if production == 0.0:
        return

    # Sample the product count and distribute the expected outgoing weight.
    SigmaT = macro_xs(NEUTRON_REACTION_TOTAL, particle_container, simulation, data)
    config = simulation["technique"]["implicit_collision"]
    fixed_multiplicity = config["relative_density_length"] == 0

    if fixed_multiplicity:
        multiplicity = config["multiplicity"]
        weight_product = particle["w"] * production / (SigmaT * multiplicity)

    else:
        initial = flight_data_container[0]["initial_particle"]
        times = mcdc_get.implicit_collision.time_grid_all(config, data)

        density = mcdc_get.implicit_collision.relative_density_all(config, data)
        density_start = _get_density(initial["t"], times, density)
        density_end = _get_density(particle["t"], times, density)

        target = initial["w"] * (density_end / density_start)

        multiplicity = particle["w"] * (production / SigmaT) / target
        weight_product = math.copysign(target, particle["w"])

    N = 1
    if multiplicity != 1.0:
        N = int(math.floor(multiplicity + rng.lcg(particle_container)))

    material = simulation["materials"][particle["material_ID"]]
    mgxs = simulation["neutron_multigroup_data"][material["neutron_multigroup_ID"]]
    group = _get_energy_group(particle["E"], mgxs, simulation, data)
    particle_container_new = util.local_array(1, type_.particle_data)
    particle_new = particle_container_new[0]

    # Each product samples its own reaction.
    for n in range(N):
        scatter = nuSigmaF == 0.0 or rng.lcg(particle_container) * production < nuSigmaS
        particle_module.copy_as_child(particle_container_new, particle_container)
        particle_new["w"] = weight_product

        if scatter:
            sample_scattering_neutron(
                particle_container_new, group, mgxs, simulation, data
            )
            prompt = True
        else:
            prompt = sample_fission_neutron(
                particle_container_new, group, mgxs, simulation, data
            )

        if not scatter and settings["neutron_eigenvalue_mode"]:
            particle_bank_module.bank_census_particle(particle_container_new, program)
            continue

        if prompt:
            if particle["event"] & EVENT_TIME_CENSUS:
                particle_bank_module.bank_census_particle(
                    particle_container_new, program
                )
                continue
        else:
            t = particle_new["t"]
            if t > settings["time_boundary"] - COINCIDENCE_TOLERANCE_TIME:
                continue
            motion.move_product(
                particle_container_new, particle_container, simulation, data
            )

            if settings["N_census"] > 1:
                idx = simulation["idx_census"]
                if (
                    t
                    > mcdc_get.settings.census_time(idx, settings, data)
                    - COINCIDENCE_TOLERANCE_TIME
                ):
                    if (
                        t
                        > mcdc_get.settings.census_time(idx + 1, settings, data)
                        - COINCIDENCE_TOLERANCE_TIME
                    ):
                        particle_bank_module.bank_future_particle(
                            particle_container_new, program
                        )
                    else:
                        particle_bank_module.bank_census_particle(
                            particle_container_new, program
                        )
                    continue

        if n < N - 1:
            particle_bank_module.bank_active_particle(particle_container_new, program)
            continue

        particle["alive"] = True
        particle["ux"] = particle_new["ux"]
        particle["uy"] = particle_new["uy"]
        particle["uz"] = particle_new["uz"]
        particle["E"] = particle_new["E"]
        particle["w"] = particle_new["w"]
        if not prompt:
            # Relocate the retained delayed neutron at its emission state.
            particle["t"] = particle_new["t"]
            particle["x"] = particle_new["x"]
            particle["y"] = particle_new["y"]
            particle["z"] = particle_new["z"]
            particle["cell_ID"] = -1
            particle["material_ID"] = -1
            particle["surface_ID"] = -1


# ======================================================================================
# Reactions
# ======================================================================================


@njit
def scattering(particle_container, program, data):
    simulation = util.access_simulation(program)
    particle = particle_container[0]
    material = simulation["materials"][particle["material_ID"]]

    # Material attributes
    mgxs_ID = material["neutron_multigroup_ID"]
    mgxs = simulation["neutron_multigroup_data"][mgxs_ID]

    # Particle attributes
    group = _get_energy_group(particle["E"], mgxs, simulation, data)

    # Kill the current particle
    particle["alive"] = False

    # Adjust production and product weights if weighted emission
    weight_production = 1.0
    weight_product = particle["w"]
    if simulation["technique"]["weighted_emission"]["active"]:
        weight_target = simulation["technique"]["weighted_emission"]["weight_target"]
        weight_production = particle["w"] / weight_target
        weight_product = weight_target

    # Get number of secondaries
    nu_s = mcdc_get.neutron_multigroup_data.nu_s(group, mgxs, data)
    N = int(math.floor(weight_production * nu_s + rng.lcg(particle_container)))

    # Set up secondary particle container
    particle_container_new = util.local_array(1, type_.particle_data)
    particle_new = particle_container_new[0]

    # Create the secondaries
    for n in range(N):
        # Set default attributes
        particle_module.copy_as_child(particle_container_new, particle_container)

        # Set weight
        particle_new["w"] = weight_product

        sample_scattering_neutron(particle_container_new, group, mgxs, simulation, data)

        # Census takes precedence over retaining the last product.
        if particle["event"] & EVENT_TIME_CENSUS:
            particle_bank_module.bank_census_particle(particle_container_new, program)
        elif n == N - 1:
            particle["alive"] = True
            particle["ux"] = particle_new["ux"]
            particle["uy"] = particle_new["uy"]
            particle["uz"] = particle_new["uz"]
            particle["E"] = particle_new["E"]
            particle["w"] = particle_new["w"]
        else:
            particle_bank_module.bank_active_particle(particle_container_new, program)


@njit
def fission(particle_container, program, data):
    simulation = util.access_simulation(program)
    particle = particle_container[0]
    material = simulation["materials"][particle["material_ID"]]
    settings = simulation["settings"]

    # Material attributes
    mgxs_ID = material["neutron_multigroup_ID"]
    mgxs = simulation["neutron_multigroup_data"][mgxs_ID]

    # Particle attributes
    group = _get_energy_group(particle["E"], mgxs, simulation, data)

    # Kill the current particle
    particle["alive"] = False

    # Adjust production and product weights if weighted emission
    weight_production = 1.0
    weight_product = particle["w"]
    if simulation["technique"]["weighted_emission"]["active"]:
        weight_target = simulation["technique"]["weighted_emission"]["weight_target"]
        weight_production = particle["w"] / weight_target
        weight_product = weight_target

    # Fission yields
    nu, _, _ = _fission_multiplicities(particle["t"], group, mgxs, data)

    # Get number of secondaries
    N = int(
        math.floor(
            weight_production * nu / simulation["k_eff"] + rng.lcg(particle_container)
        )
    )

    # Set up secondary particle container
    particle_container_new = util.local_array(1, type_.particle_data)
    particle_new = particle_container_new[0]

    # Create the secondaries
    for n in range(N):
        # Set default attributes
        particle_module.copy_as_child(particle_container_new, particle_container)

        # Set weight
        particle_new["w"] = weight_product

        prompt = sample_fission_neutron(
            particle_container_new, group, mgxs, simulation, data
        )

        # Eigenvalue mode: bank right away
        if settings["neutron_eigenvalue_mode"]:
            particle_bank_module.bank_census_particle(particle_container_new, program)
            continue
        # Below is only relevant for fixed-source problem

        # Prompt-neutron banking
        if prompt:
            # To census bank
            if particle["event"] & EVENT_TIME_CENSUS:
                particle_bank_module.bank_census_particle(
                    particle_container_new, program
                )

            # To active bank
            elif n < N - 1:
                particle_bank_module.bank_active_particle(
                    particle_container_new, program
                )

            # Replace current particle
            else:
                particle["alive"] = True
                particle["ux"] = particle_new["ux"]
                particle["uy"] = particle_new["uy"]
                particle["uz"] = particle_new["uz"]
                particle["t"] = particle_new["t"]
                particle["E"] = particle_new["E"]
                particle["w"] = particle_new["w"]

        # Delayed-neutron banking
        else:
            # Skip if beyond time boundary
            if (
                particle_new["t"]
                > settings["time_boundary"] - COINCIDENCE_TOLERANCE_TIME
            ):
                continue

            # Move the precursor from the fission time to the emission time.
            motion.move_product(
                particle_container_new, particle_container, simulation, data
            )

            # Check if go to census or future bank
            hit_current_census = False
            hit_future_census = False
            idx_census = simulation["idx_census"]
            if settings["N_census"] > 1:
                if particle_new["t"] > (
                    mcdc_get.settings.census_time(idx_census, settings, data)
                    - COINCIDENCE_TOLERANCE_TIME
                ):
                    hit_current_census = True
                    if particle_new["t"] > (
                        mcdc_get.settings.census_time(idx_census + 1, settings, data)
                        - COINCIDENCE_TOLERANCE_TIME
                    ):
                        hit_future_census = True

            # Not hitting census --> add to active bank
            if not hit_current_census:
                # Keep it if it is the last particle
                if n == N - 1:
                    particle["alive"] = True
                    particle["x"] = particle_new["x"]
                    particle["y"] = particle_new["y"]
                    particle["z"] = particle_new["z"]
                    particle["ux"] = particle_new["ux"]
                    particle["uy"] = particle_new["uy"]
                    particle["uz"] = particle_new["uz"]
                    particle["t"] = particle_new["t"]
                    particle["E"] = particle_new["E"]
                    particle["w"] = particle_new["w"]
                    # Relocate the retained delayed child at its emission state.
                    particle["cell_ID"] = -1
                    particle["material_ID"] = -1
                    particle["surface_ID"] = -1
                else:
                    particle_bank_module.bank_active_particle(
                        particle_container_new, program
                    )

            # Hit future census --> add to future bank
            elif hit_future_census:
                # Particle will participate in the future
                particle_bank_module.bank_future_particle(
                    particle_container_new, program
                )

            # Hit current census --> add to census bank
            else:
                # Particle will participate after the current census is completed
                particle_bank_module.bank_census_particle(
                    particle_container_new, program
                )


# ======================================================================================
# Reaction products
# ======================================================================================


@njit
def sample_scattering_neutron(particle_container_new, group, mgxs, simulation, data):
    """Sample one scattered neutron from its incident direction and energy group."""
    particle = particle_container_new[0]
    mu0 = 2.0 * rng.lcg(particle_container_new) - 1.0
    azi = 2.0 * PI * rng.lcg(particle_container_new)
    ux, uy, uz = scatter_direction(
        particle["ux"], particle["uy"], particle["uz"], mu0, azi
    )
    particle["ux"] = ux
    particle["uy"] = uy
    particle["uz"] = uz

    spectrum = mcdc_get.neutron_multigroup_data.chi_s_vector(group, mgxs, data)

    # Sample outgoing energy
    xi = rng.lcg(particle_container_new)
    total = 0.0
    for group_out in range(mgxs["G"]):
        total += spectrum[group_out]
        if total > xi:
            break
    particle["E"] = _get_group_energy(
        group_out, particle_container_new, mgxs, simulation, data
    )


@njit
def sample_fission_neutron(particle_container_new, group, mgxs, simulation, data):
    """Sample one fission neutron and return whether its emission is prompt."""
    particle = particle_container_new[0]
    ux, uy, uz = sample_isotropic_direction(particle_container_new)
    particle["ux"] = ux
    particle["uy"] = uy
    particle["uz"] = uz

    nu, total, _ = _fission_multiplicities(particle["t"], group, mgxs, data)
    xi = rng.lcg(particle_container_new) * nu
    prompt = xi < total or mgxs["J"] == 0
    if prompt:
        spectrum = mcdc_get.neutron_multigroup_data.chi_p_vector(group, mgxs, data)
    else:
        # The pulse uses one effective precursor with the data in row zero.
        j = 0
        if math.isnan(mgxs["rho_max"]):
            nu_d = mcdc_get.neutron_multigroup_data.nu_d_vector(group, mgxs, data)
            for j in range(mgxs["J"]):
                total += nu_d[j]
                if xi < total:
                    break
        spectrum = mcdc_get.neutron_multigroup_data.chi_d_vector(j, mgxs, data)
        decay = mcdc_get.neutron_multigroup_data.decay_rate(j, mgxs, data)

    # Sample outgoing energy
    xi = rng.lcg(particle_container_new)
    total = 0.0
    for group_out in range(mgxs["G"]):
        total += spectrum[group_out]
        if total > xi:
            break
    particle["E"] = _get_group_energy(
        group_out, particle_container_new, mgxs, simulation, data
    )
    if not prompt:
        particle["t"] -= math.log(rng.lcg(particle_container_new)) / decay
    return prompt


# ======================================================================================
# Helpers
# ======================================================================================


@njit
def _get_density(t, times, density):
    if t <= times[0]:
        return density[0]
    if t >= times[-1]:
        return density[-1]
    i = util.find_bin(t, times)
    return util.linear_interpolation(
        t, times[i], times[i + 1], density[i], density[i + 1]
    )


@njit
def _get_energy_group(E, mgxs, simulation, data):
    if simulation["settings"]["neutron_multigroup"]["hybrid"]:
        offset = mgxs["energy_grid_offset"]
        length = mgxs["energy_grid_length"]
        E_grid = data[offset : offset + length]
        group = util.find_bin_with_rules(E, E_grid, 0.0, False)

    else:
        group = int(E)

    return group


@njit
def _get_group_energy(group, rng_state, mgxs, simulation, data):
    if simulation["settings"]["neutron_multigroup"]["hybrid"]:
        E_low = mcdc_get.neutron_multigroup_data.energy_grid(group, mgxs, data)
        E_high = mcdc_get.neutron_multigroup_data.energy_grid(group + 1, mgxs, data)
        representation = mgxs["energy_representation"]

        if representation == NEUTRON_MULTIGROUP_ENERGY_MIDPOINT:
            energy = 0.5 * (E_low + E_high)
        elif representation == NEUTRON_MULTIGROUP_ENERGY_MIDPOINT_LOG:
            energy = math.sqrt(E_low * E_high)
        elif representation == NEUTRON_MULTIGROUP_ENERGY_UNIFORM:
            xi = rng.lcg(rng_state)
            energy = E_low + xi * (E_high - E_low)
        elif representation == NEUTRON_MULTIGROUP_ENERGY_UNIFORM_LOG:
            xi = rng.lcg(rng_state)
            log_E_low = math.log(E_low)
            energy = math.exp(log_E_low + xi * (math.log(E_high) - log_E_low))
        else:
            # Unreachable
            energy = -1.0

    else:
        energy = float(group)

    return energy


@njit
def _fission_multiplicities(t, group, mgxs, data):
    """Return total, prompt, and delayed yields at the incident neutron's time."""
    if not math.isnan(mgxs["rho_max"]):
        nu, nu_d = pulse_multiplicity(t, mgxs)
        return nu, nu - nu_d, nu_d

    return (
        mcdc_get.neutron_multigroup_data.nu_f(group, mgxs, data),
        mcdc_get.neutron_multigroup_data.nu_p(group, mgxs, data),
        mcdc_get.neutron_multigroup_data.nu_d_total(group, mgxs, data),
    )


@njit
def pulse_multiplicity(t, mgxs):
    """Return (nu_total, nu_delayed) at time t in seconds."""
    rho_max = mgxs["rho_max"]  # Peak reactivity in dollars
    beta = 0.008
    rho_base = -4 * rho_max
    nu_base = 1.0 / (1.0 - beta * rho_base)

    # Illustrative pulse timing in seconds
    t_start_1, dt_1 = 0.015, 0.040
    t_start_2, dt_2 = 0.115, 0.040

    if not 0.0 <= rho_max < 1.0 / beta:
        raise ValueError("rho_max must be set and satisfy 0 <= beta * rho_max < 1.")

    if t_start_1 < t < t_start_1 + dt_1:
        phase = (t - t_start_1) / dt_1
    elif t_start_2 < t < t_start_2 + dt_2:
        phase = (t - t_start_2) / dt_2
    else:
        return nu_base, nu_base * beta

    nu_max = 1.0 / (1.0 - beta * rho_max)
    nu_total = nu_base + (nu_max - nu_base) * math.sin(math.pi * phase) ** 2
    nu_delayed = nu_total * beta
    return nu_total, nu_delayed
