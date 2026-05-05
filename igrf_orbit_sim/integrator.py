"""
integrator.py
=============
Equations of motion and 4th-order Runge-Kutta numerical integrator.

State vector convention:  [x, y, z, vx, vy, vz]  (ECI, km / km s⁻¹)
"""

from .gravity import gravity_eci
from .drag    import drag_accel


def eom(state: list, drag_params: tuple | None) -> list:
    """
    Time derivative of the ECI state vector.

    Parameters
    ----------
    state : list[float]
        [x, y, z, vx, vy, vz] in ECI (km, km s⁻¹).
    drag_params : tuple or None
        (CD, area_m2, mass_kg) to enable drag, or None to skip it.

    Returns
    -------
    list[float]
        [vx, vy, vz, ax, ay, az] — the state derivative.
    """
    x, y, z, vx, vy, vz = state
    ax, ay, az = gravity_eci(x, y, z)

    if drag_params is not None:
        CD, A, m = drag_params
        dx, dy, dz = drag_accel(x, y, z, vx, vy, vz, CD, A, m)
        ax += dx
        ay += dy
        az += dz

    return [vx, vy, vz, ax, ay, az]


def rk4_step(state: list, dt: float, drag_params: tuple | None) -> list:
    """
    Advance the state vector by one fixed-step RK4 integration step.

    Parameters
    ----------
    state : list[float]
        Current state [x, y, z, vx, vy, vz].
    dt : float
        Timestep (seconds).
    drag_params : tuple or None
        Drag parameters passed through to eom().

    Returns
    -------
    list[float]
        Updated state after one dt step.
    """
    k1 = eom(state, drag_params)
    k2 = eom([state[i] + 0.5*dt*k1[i] for i in range(6)], drag_params)
    k3 = eom([state[i] + 0.5*dt*k2[i] for i in range(6)], drag_params)
    k4 = eom([state[i] +     dt*k3[i] for i in range(6)], drag_params)

    return [
        state[i] + (dt / 6.0) * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i])
        for i in range(6)
    ]
