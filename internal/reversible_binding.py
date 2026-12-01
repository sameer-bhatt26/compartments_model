"""Conservative compartment transport with reversible, first-order binding.

The state contains free and bound mass fractions, plus released mass fraction.
Time and parameters must use one consistent unit system. Radius is normalized
internally, and initial loading is defined at time zero.
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import lil_matrix


def binding_rates(bound_fraction, k_off):
    """Return effective first-order (k_on, k_off) at initial equilibrium."""
    if not np.isfinite(bound_fraction) or not 0 <= bound_fraction <= 1:
        raise ValueError('Initially bound drug must be between 0 and 100 percent.')
    if not np.isfinite(k_off) or k_off < 0:
        raise ValueError('k_off must be finite and nonnegative.')
    if k_off == 0:
        return 0.0, 0.0
    if bound_fraction == 1:
        raise ValueError('Positive k_off requires less than 100% initially bound drug.')
    return bound_fraction / (1 - bound_fraction) * k_off, k_off


def simulate_release(times, *, geometry, radius, compartments, diffusion, erosion,
                     total_mass, bound_fraction=0.1388, k_off=0.0,
                     height=1.0, slab_area=1.0, tolerance=0.01,
                     rtol=1e-7, atol=1e-10):
    """Simulate one slab, fibre or particle under sink conditions.

    Returns mass and concentration histories with one column per original
    shell. Disappeared shells contain zeros. Flux is per current surface area;
    release_rate is mass/time for the whole object. Shrinking-shell geometry
    is integrated up to each exact erosion time, independently of output times.

    `tolerance` caps the surface permeability as in the published code.
    A separate 1e-6 relative shell-volume floor regularizes the vanishing
    volume at each boundary; its residual mass is transferred to released mass.
    """
    times = np.asarray(times, dtype=float)
    if times.ndim != 1 or not len(times) or not np.all(np.isfinite(times)):
        raise ValueError('Supply a nonempty finite time vector.')
    if times[0] < 0 or np.any(np.diff(times) <= 0):
        raise ValueError('Times must be nonnegative and strictly increasing.')
    if geometry not in ('slab', 'cylinder', 'sphere'):
        raise ValueError('Geometry must be slab, cylinder or sphere.')
    if int(compartments) != compartments or compartments < 1:
        raise ValueError('Number of compartments must be a positive integer.')
    for name, value in [('radius', radius), ('total_mass', total_mass),
                        ('tolerance', tolerance), ('rtol', rtol), ('atol', atol)]:
        if not np.isfinite(value) or value <= 0:
            raise ValueError(name + ' must be finite and positive.')
    for name, value in [('diffusion', diffusion), ('erosion', erosion)]:
        if not np.isfinite(value) or value < 0:
            raise ValueError(name + ' must be finite and nonnegative.')
    power = {'slab': 1, 'cylinder': 2, 'sphere': 3}[geometry]
    scale = {'slab': slab_area, 'cylinder': np.pi * height,
             'sphere': 4 * np.pi / 3}[geometry]
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError('The slab area or cylinder height must be positive.')
    k_on, k_off = binding_rates(bound_fraction, k_off)
    n_initial = int(compartments)
    edges = np.linspace(0, 1, n_initial + 1)
    initial_volumes = np.diff(edges**power)
    physical_volume = scale * radius**power
    d = diffusion / radius**2
    speed = erosion / radius
    dr = 1 / n_initial
    y = np.r_[initial_volumes * (1 - bound_fraction),
              initial_volumes * bound_fraction, 0.0]
    free = np.zeros((len(times), n_initial))
    bound = np.zeros_like(free)
    free_concentration = np.zeros_like(free)
    bound_concentration = np.zeros_like(free)
    centers = np.zeros_like(free)
    volumes_out = np.zeros_like(free)
    released = np.zeros(len(times))
    release_rate = np.zeros(len(times))
    surface_area = np.zeros(len(times))

    start = 0.0
    for n in range(n_initial, 0, -1):
        erosion_time = (1 - edges[n - 1]) / speed if speed else np.inf
        end = min(times[-1], erosion_time)

        def geometry_at(t):
            outer = np.clip(1 - speed * t, edges[n - 1], edges[n])
            current_edges = np.r_[edges[:n], outer]
            volumes = np.diff(current_edges**power)
            # Only the shrinking shell can approach zero volume.
            # A smaller floor makes the terminal shell's relaxation time
            # shorter than floating-point time resolution at large N.
            volumes[-1] = max(volumes[-1], 1e-6 * initial_volumes[n - 1])
            mids = (current_edges[1:] + current_edges[:-1]) / 2
            area = power * outer**(power - 1)
            permeability = 2 * d / max(outer - edges[n - 1], tolerance * dr)
            return volumes, mids, area, permeability

        def rhs(t, state):
            volumes, mids, area, permeability = geometry_at(t)
            f, b = state[:n], state[n:2*n]
            cf, cb = f / volumes, b / volumes
            exchange = k_on * f - k_off * b
            df, db = -exchange, exchange.copy()
            if n > 1:
                flow = d * power * edges[1:n]**(power - 1) * (cf[:-1] - cf[1:]) / np.diff(mids)
                df[:-1] -= flow
                df[1:] += flow
            free_out = area * (permeability + speed) * cf[-1]
            bound_out = area * speed * cb[-1]
            df[-1] -= free_out
            db[-1] -= bound_out
            return np.r_[df, db, free_out + bound_out]

        indices = np.flatnonzero((times >= start) & (times <= end))
        if end > start:
            # Each shell exchanges only with its neighbours and its own bound
            # pool. Sparse differencing makes the published N=100 practical.
            sparsity = lil_matrix((2*n + 1, 2*n + 1), dtype=bool)
            for i in range(n):
                sparsity[i, max(0, i-1):min(n, i+2)] = True
                sparsity[i, n+i] = True
                sparsity[n+i, i] = True
                sparsity[n+i, n+i] = True
            sparsity[-1, n-1] = sparsity[-1, 2*n-1] = True
            solution = solve_ivp(rhs, (start, end), y, method='BDF',
                                 rtol=rtol, atol=atol, dense_output=True,
                                 jac_sparsity=sparsity.tocsc())
            if not solution.success:
                raise RuntimeError('Release integration failed: ' + solution.message)
            samples = (solution.sol(times[indices]).T if len(indices)
                       else np.empty((0, len(y))))
            y = solution.y[:, -1]
        else:
            samples = np.repeat(y[None, :], len(indices), axis=0)
        for index, state in zip(indices, samples):
            volumes, mids, area, permeability = geometry_at(times[index])
            free[index, :n], bound[index, :n] = state[:n], state[n:2*n]
            volumes_out[index, :n] = volumes * physical_volume
            centers[index, :n] = mids * radius
            free_concentration[index, :n] = state[:n] * total_mass / volumes_out[index, :n]
            bound_concentration[index, :n] = state[n:2*n] * total_mass / volumes_out[index, :n]
            released[index] = state[-1]
            release_rate[index] = rhs(times[index], state)[-1] * total_mass
            surface_area[index] = area * physical_volume / radius
        if end < erosion_time:
            break
        # Transfer the last shell's residual inventory exactly once, then keep
        # both populations in the surviving shells at the same event time.
        released_after = y[-1] + y[n - 1] + y[2*n - 1]
        y = np.r_[y[:n - 1], y[n:2*n - 1], released_after]
        at_event = np.flatnonzero(times == end)
        for index in at_event:
            free[index, n - 1] = bound[index, n - 1] = 0
            free_concentration[index, n - 1] = bound_concentration[index, n - 1] = 0
            volumes_out[index, n - 1] = centers[index, n - 1] = 0
            released[index] = released_after
        start = end
        if n == 1:
            after = times >= end
            free[after] = bound[after] = 0
            free_concentration[after] = bound_concentration[after] = 0
            volumes_out[after] = centers[after] = 0
            released[after] = released_after
            release_rate[after] = surface_area[after] = 0
            break

    return dict(time=times, free_mass=free * total_mass, bound_mass=bound * total_mass,
                released_mass=released * total_mass, release_rate=release_rate,
                flux=np.divide(release_rate, surface_area, out=np.zeros(len(times)),
                               where=surface_area > 0),
                free_concentration=free_concentration, bound_concentration=bound_concentration,
                centers=centers, volumes=volumes_out, k_on=k_on, k_off=k_off)
