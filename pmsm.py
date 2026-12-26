"""PMSM with constant inductances (no saturation): where to put the current arrow (id, iq).
Invented motor, simulation only.

"eq. n" is the equation number in docs/derivations.md. Amplitude-invariant dq, peak values, motor convention.
w  = electrical speed in rad/s,  wm = w / p = mechanical speed in rad/s.
rs = False: resistance left out of the voltage limit (closed formulas, graphs of the limits).
rs = True : resistance counted (what the simulated drive does). The caller always says which one.
"""
from dataclasses import dataclass, replace
from math import cos, hypot, pi, sin, sqrt
import numpy as np


@dataclass(frozen=True)
class Motor:
    p: int = 3             # pole pairs
    psi: float = 0.060     # magnet flux, Wb (peak)
    Ld: float = 0.50e-3    # H
    Lq: float = 1.00e-3    # H
    Rs: float = 0.020      # ohm
    Imax: float = 160.0    # A (peak)
    Vdc: float = 350.0     # V
    J: float = 0.030       # kg.m2
    Tload: float = 10.0    # N.m
    B: float = 0.002       # N.m.s/rad

    @property
    def D(self): return self.Lq - self.Ld          # saliency, H

    @property
    def Vmax(self): return self.Vdc / sqrt(3)      # highest phase voltage, V (peak)


SALIENT = Motor()
ROUND = Motor(Lq=0.50e-3)
TAU = 1e-3                     # time constant of the current loop, s
RISE = 0.020                   # pedal time from 0 to 100 %, s
AHEAD = 2 * TAU                # the drive plans for the speed it will have in 2 ms, s
FADE = 20.0                    # the brake fades below this mechanical speed, rad/s
LIMITER = (15000.0, 15500.0)   # driving torque goes from 100 % to 0 between these speeds, rpm


def w_from_rpm(m, rpm): return rpm * pi / 30 * m.p
def rpm_from_w(m, w): return w / m.p * 30 / pi


# ---------------------------------------------------------------- the physics
def torque(m, i_d, i_q):
    return 1.5 * m.p * (m.psi * i_q - m.D * i_d * i_q)                             # eq. 2


def voltage(m, i_d, i_q, w, rs):
    """Steady-state (vd, vq)."""
    R = m.Rs if rs else 0.0
    return R * i_d - w * m.Lq * i_q, R * i_q + w * (m.Ld * i_d + m.psi)            # eq. 1, di/dt = 0


def power_battery(m, i_d, i_q, w):
    """> 0: the battery gives. < 0: the battery receives. Steady state."""
    return torque(m, i_d, i_q) * w / m.p + 1.5 * m.Rs * (i_d**2 + i_q**2)          # eq. 9


def load_torque(m, wm):
    return m.Tload * np.tanh(wm / 10)                                              # load of this example


# ---------------------------------------------------------------- the curves
def _touch(flux, D, radius):
    """Point of a circle (0, 0, radius) that touches a line y (flux - D x) = constant."""
    x = -2 * D * radius**2 / (flux + (flux**2 + 8 * D**2 * radius**2) ** 0.5)      # eq. 5 and 8
    return x, (radius**2 - x**2) ** 0.5


def mtpa(m, I):
    """Most torque for a current I (number or array). Returns id, iq."""
    return _touch(m.psi, m.D, I)                                                   # eq. 5


def mtpa_for_torque(m, T):
    """Smallest current that gives T, no voltage limit."""
    I_high = abs(T) / (1.5 * m.p * m.psi)                      # current needed with id = 0: never less
    I = _bisect(lambda x: torque(m, *mtpa(m, x)) - abs(T), I_high, 0.0)            # eq. 2 and 5
    i_d, i_q = mtpa(m, I)
    return i_d, i_q if T >= 0 else -i_q                                            # eq. 11


def mtpv(m, w, rs, sign=1):
    """Most torque for the voltage. With rs = True: only above base speed."""
    if rs:                                     # turn the voltage arrow until the torque stops growing
        def slope(a):
            i_d, i_q, dd, dq = _current_on_limit(m, w, sign * a)
            return dq * (m.psi - m.D * i_d) - m.D * i_q * dd                       # derivative of eq. 2
        return _current_on_limit(m, w, sign * _bisect(slope, pi / 3, pi))[:2]
    flux_d, flux_q = _touch(m.Lq * m.psi, m.D, m.Vmax / w)                         # eq. 8
    return (flux_d - m.psi) / m.Ld, sign * flux_q / m.Lq


def voltage_limit(m, w, rs, n=181):
    """The voltage ellipse at speed w: arrays id, iq to plot."""
    m = m if rs else replace(m, Rs=0.0)
    return tuple(np.array([_current_on_limit(m, w, a)[:2] for a in np.linspace(-pi, pi, n)]).T)   # eq. 4


def base_speed(m, rs, sign=1):
    """Highest w that still allows the full MTPA torque."""
    i_d, i_q = mtpa(m, m.Imax)
    w = m.Vmax / hypot(m.Lq * i_q, m.psi + m.Ld * i_d)                             # eq. 6
    return _bisect(lambda x: _over(m, i_d, sign * i_q, x, rs), 2 * w, 0.0) if rs else w


def diode_threshold_speed(m):
    """Above this w the magnet voltage alone is higher than the battery voltage."""
    return m.Vdc / (sqrt(3) * m.psi)                                               # eq. 12


# ---------------------------------------------------------------- where to put the arrow
def max_torque(m, w, rs, sign=1):
    """Highest torque at speed w (sign = -1: hardest braking). Returns id, iq, region."""
    i_d, i_q = mtpa(m, m.Imax)
    if _over(m, i_d, sign * i_q, w, rs) <= 0:                                      # eq. 4
        return i_d, sign * i_q, "MTPA"
    if m.psi / m.Ld < m.Imax:                                                      # eq. 8
        v_d, v_q = mtpv(m, w, rs, sign)
        if hypot(v_d, v_q) <= m.Imax:                                              # eq. 3
            return v_d, v_q, "MTPV"
    if _over(m, -m.Imax, 0.0, w, rs) > 0:
        return -m.Imax, 0.0, "OVERSPEED"                       # even full negative id is not enough
    circle = lambda x: sign * sqrt(m.Imax**2 - x**2)                               # eq. 3
    i_d = _bisect(lambda x: _over(m, x, circle(x), w, rs), i_d, -m.Imax)           # eq. 7
    return i_d, circle(i_d), "FW"


def reference(m, T_wanted, w, rs):
    """Smallest current that gives the torque inside both limits. Returns id, iq, region."""
    top = max_torque(m, w, rs, 1 if T_wanted >= 0 else -1)
    if abs(T_wanted) >= abs(torque(m, *top[:2])):
        return top                                             # too much asked: the highest torque
    i_d, i_q = mtpa_for_torque(m, T_wanted)
    if _over(m, i_d, i_q, w, rs) <= 0:
        return i_d, i_q, "MTPA"
    line = lambda x: T_wanted / (1.5 * m.p * (m.psi - m.D * x))                    # eq. 2 solved for iq
    i_d = _bisect(lambda x: _over(m, x, line(x), w, rs), i_d, top[0])              # eq. 7, part torque
    return i_d, line(i_d), "FW"


# ---------------------------------------------------------------- the drive in time
def foot(p, b, p_want, b_want, dt):
    """One foot: a pedal rises only when the other one is at 0. The brake wins."""
    p_goal = p_want if b == 0 and b_want == 0 else 0.0
    b_goal = b_want if p == 0 else 0.0
    move = lambda x, goal: min(goal, x + dt / RISE) if goal > x else max(goal, x - dt / RISE)
    return move(p, p_goal), move(b, b_goal)


def step(m, s, p_want, b_want, dt):
    """One time step (dt <= 0.2 ms). s = (wm, id, iq, pedal, brake). Returns new s and a record."""
    wm, i_d, i_q, p, b = s
    w = m.p * wm
    T, load = torque(m, i_d, i_q), float(load_torque(m, wm))
    # 1. wanted torque = pedal x highest torque. The arrow needs time to move, so look a little ahead.
    w_plan = w + AHEAD * m.p * max((T - load - m.B * wm) / m.J, 0.0)               # eq. 10
    if b > 0:
        T_want = b * _clip01(wm / FADE) * torque(m, *max_torque(m, w_plan, True, -1)[:2])
    else:
        limiter = _clip01((LIMITER[1] - rpm_from_w(m, w)) / (LIMITER[1] - LIMITER[0]))
        T_want = p * limiter * torque(m, *max_torque(m, w_plan, True)[:2])
    # 2. where to put the arrow
    ref_d, ref_q, region = reference(m, T_want, w_plan, True)
    # 3. the arrow follows with a lag, on a straight line: circle and ellipse have no hollow side,
    #    so a line between two allowed points stays allowed. (Left out: the short L di/dt voltage.)
    new_d = i_d + dt / TAU * (ref_d - i_d)
    new_q = i_q + dt / TAU * (ref_q - i_q)
    # 4. the rotor
    T_mean = (T + torque(m, new_d, new_q)) / 2
    new_wm = wm + dt * (T_mean - load - m.B * wm) / m.J                            # eq. 10
    record = dict(pedal=p, brake=b, wm=wm, rpm=rpm_from_w(m, w), torque=T, torque_wanted=T_want,
                  load=load, friction=m.B * wm, id=i_d, iq=i_q, id_ref=ref_d, iq_ref=ref_q,
                  v=hypot(*voltage(m, i_d, i_q, w, True)), p_battery=power_battery(m, i_d, i_q, w),
                  region=region)
    return (new_wm, new_d, new_q, *foot(p, b, p_want, b_want, dt)), record


def simulate(m, pedal, brake, t, s=(0.0, 0.0, 0.0, 0.0, 0.0)):
    """pedal, brake: what the driver wants (0 to 1), arrays like t. Returns a dict of arrays."""
    t = np.asarray(t, float)
    pedal, brake = np.broadcast_to(pedal, t.shape), np.broadcast_to(brake, t.shape)
    dt, rows = float(t[1] - t[0]), []
    for p_want, b_want in zip(pedal.tolist(), brake.tolist()):
        s, record = step(m, s, p_want, b_want, dt)
        rows.append(record)
    return {"t": t, **{key: np.array([r[key] for r in rows]) for key in rows[0]}}


# ---------------------------------------------------------------- small tools
def _bisect(f, a, b):
    """f(a) > 0 and f(b) <= 0. Halve the interval; return the side where f <= 0 (inside the limit)."""
    for _ in range(60):
        c = (a + b) / 2
        if f(c) > 0:
            a = c
        else:
            b = c
    return b


def _over(m, i_d, i_q, w, rs):
    """> 0 when the voltage limit is passed."""
    vd, vq = voltage(m, i_d, i_q, w, rs)
    return (vd * vd + vq * vq) / m.Vmax**2 - 1                                     # eq. 4 (with Rs: eq. 1)


def _current_on_limit(m, w, a):
    """Current (id, iq) when the voltage is Vmax at angle a from the q axis, and its slope in a."""
    vd, vq, det = -m.Vmax * sin(a), m.Vmax * cos(a), m.Rs**2 + w**2 * m.Ld * m.Lq
    solve = lambda x, y: ((m.Rs * x + w * m.Lq * y) / det, (m.Rs * y - w * m.Ld * x) / det)   # eq. 1
    return *solve(vd, vq - w * m.psi), *solve(-vq, vd)


def _clip01(x):
    return min(max(x, 0.0), 1.0)
