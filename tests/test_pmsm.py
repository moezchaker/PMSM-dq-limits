"""Checks of the model. Run:  pytest   or   python tests/test_pmsm.py
The brute-force side has its own formulas on a fine grid; it does not call the solver."""
import json
import shutil
import subprocess
import sys
from math import pi
from pathlib import Path
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT), str(ROOT / "src")]
import pmsm as P                                    # noqa: E402
from pmsm import SALIENT, ROUND, Motor, replace     # noqa: E402

NEAR_ROUND = Motor(Lq=0.5e-3 * (1 + 1e-7))
WEAK_MAGNET = Motor(psi=0.045, Lq=1.3e-3)           # another motor: nothing is tuned to the default
SPEEDS = np.r_[50, 500, np.arange(1000, 16001, 500)]
ERRORS = {}                                          # largest error of each check, printed at the end


def near(name, a, b, tol):
    err = float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float))))
    ERRORS[name] = max(ERRORS.get(name, 0.0), err)
    assert err <= tol, f"{name}: error {err:.3g} > {tol:g}"


def T_of(m, d, q): return 1.5 * m.p * ((m.psi + m.Ld * d) * q - m.Lq * q * d)      # flux x current
def I_of(d, q): return float(np.hypot(d, q))


def v_of(m, d, q, w, rs):
    R = m.Rs if rs else 0
    return np.hypot(R * d - w * m.Lq * q, R * q + w * (m.psi + m.Ld * d))


def brute_top(m, w, rs, sign, n=160001):
    """Highest torque: for each id, the largest iq allowed by the circle and by the voltage."""
    d, R = np.linspace(-m.Imax, 0, n), m.Rs if rs else 0
    a, b = R**2 + (w * m.Lq)**2, R * w * (m.psi + m.Ld * d) - R * d * w * m.Lq
    c = (R * d)**2 + (w * (m.psi + m.Ld * d))**2 - m.Vmax**2
    ok = b * b - a * c >= 0
    d, b, c = d[ok], b[ok], c[ok]
    root = np.sqrt(b * b - a * c)
    circle = np.sqrt(m.Imax**2 - d**2)
    q = np.minimum(circle, (-b + root) / a) if sign > 0 else np.maximum(-circle, (-b - root) / a)
    good = v_of(m, d, q, w, rs) <= m.Vmax * (1 + 1e-9)
    return sign * np.max(sign * T_of(m, d[good], q[good]))


def rpm(m, n): return P.w_from_rpm(m, n)


# ------------------------------------------------------------------ physics
def test_torque_is_the_slope_of_abc_coenergy():
    """T = dW'/dtheta with real phase currents and a turning inductance matrix. No dq inside."""
    rng, k = np.random.default_rng(1), 2 * pi / 3 * np.arange(3)
    for m in (SALIENT, ROUND):
        L0, L2 = (m.Ld + m.Lq) / 3, (m.Ld - m.Lq) / 3

        def coenergy(th, i):
            L = L2 * np.cos(2 * th - k[:, None] - k[None, :]) + L0 * (1.5 * np.eye(3) - 0.5)
            return i @ L @ i / 2 + m.psi * np.cos(th - k) @ i

        for _ in range(300):
            th, d, q = rng.uniform(0, 2 * pi), rng.uniform(-160, 160), rng.uniform(-160, 160)
            i, h = d * np.cos(th - k) - q * np.sin(th - k), 1e-4
            slope = (coenergy(th + h, i) - coenergy(th - h, i)) / (2 * h)
            near("torque vs abc co-energy, N.m", P.torque(m, d, q), m.p * slope, 1e-5)


def test_power_balance():
    rng = np.random.default_rng(2)
    for d, q, n in rng.uniform([-160, -160, 0], [0, 160, 16000], (500, 3)):
        w = rpm(SALIENT, n)
        vd, vq = P.voltage(SALIENT, d, q, w, True)
        near("terminal power = battery power, W", 1.5 * (vd * d + vq * q),
             P.power_battery(SALIENT, d, q, w), 1e-8)


# ------------------------------------------------------------------ curves against brute force
def test_mtpa():
    a = np.linspace(0, pi / 2, 200001)
    for m in (SALIENT, ROUND, WEAK_MAGNET):
        for I in (1, 10, 40, 80, 120, 160):
            T = P.torque(m, *P.mtpa(m, I))
            near("MTPA torque, N.m", T, np.max(T_of(m, -I * np.sin(a), I * np.cos(a))), 1e-7)
            for s in (1, -1):
                d, q = P.mtpa_for_torque(m, s * T)
                near("MTPA from torque, A", [d, q], [P.mtpa(m, I)[0], s * P.mtpa(m, I)[1]], 1e-6)


def test_mtpv():
    a = np.linspace(0, pi, 400001)
    for m in (SALIENT, ROUND, WEAK_MAGNET):
        for n in range(5000, 16001, 500):
            w = rpm(m, n)
            F = m.Vmax / w
            T = np.max(T_of(m, (F * np.cos(a) - m.psi) / m.Ld, F * np.sin(a) / m.Lq))
            near("MTPV torque Rs = 0, N.m", P.torque(m, *P.mtpv(m, w, False)), T, 1e-5)
            Z = np.linalg.inv([[m.Rs, -w * m.Lq], [w * m.Ld, m.Rs]])
            for s in (1, -1):
                d, q = Z @ np.array([-s * m.Vmax * np.sin(a), m.Vmax * np.cos(a) - w * m.psi])
                near("MTPV torque with Rs, N.m", P.torque(m, *P.mtpv(m, w, True, s)),
                     s * np.max(s * T_of(m, d, q)), 1e-5)
                near("MTPV Rs -> 0, A", P.mtpv(replace(m, Rs=1e-9), w, True, s),
                     P.mtpv(m, w, False, s), 1e-3)


def test_highest_torque_and_limits():
    for m in (SALIENT, ROUND, WEAK_MAGNET):
        for n in SPEEDS:
            w = rpm(m, n)
            for rs in (False, True):
                for s in (1, -1):
                    d, q, _ = P.max_torque(m, w, rs, s)
                    near("highest torque, N.m", P.torque(m, d, q), brute_top(m, w, rs, s), 1e-3)
                    limits(m, d, q, w, rs)


def limits(m, d, q, w, rs):
    near("current above Imax, A", max(I_of(d, q) - m.Imax, 0), 0, 1e-9)
    near("voltage above Vmax, V", max(v_of(m, d, q, w, rs) - m.Vmax, 0), 0, 1e-9)
    assert d <= 0


def test_very_high_speed():
    """MTPV has no top speed when psi / Ld < Imax; without MTPV there is one."""
    for n in (33000, 60000, 100000):
        for rs in (False, True):
            i_d, i_q, region = P.max_torque(SALIENT, P.w_from_rpm(SALIENT, n), rs)
            assert region == "MTPV"
            best = brute_top(SALIENT, P.w_from_rpm(SALIENT, n), rs, 1)
            near("torque at very high speed", T_of(SALIENT, i_d, i_q), best, 2e-2)
    strong = replace(SALIENT, psi=0.1)                  # psi / Ld = 200 A > 160 A
    assert P.max_torque(strong, P.w_from_rpm(strong, 60000), False)[2] == "OVERSPEED"


def test_plain_grid_finds_nothing_better():
    d, q = np.meshgrid(np.arange(-160, 0.1, 0.1), np.arange(-160, 160.1, 0.1))
    for n in (3000, 4756, 6000, 9000, 12000, 13000, 15000):
        w = rpm(SALIENT, n)
        for rs in (False, True):
            ok = (np.hypot(d, q) <= 160) & (v_of(SALIENT, d, q, w, rs) <= SALIENT.Vmax)
            T = T_of(SALIENT, d, q)[ok]
            for s, best in ((1, T.max()), (-1, -T.min())):
                mine = s * P.torque(SALIENT, *P.max_torque(SALIENT, w, rs, s)[:2])
                assert best <= mine + 1e-9 and mine - best < 0.1


def test_reference_part_torque():
    """Smallest current on the torque line, found by trying every id in steps of 1 mA."""
    grid = np.linspace(-160, 0, 160001)
    for m in (SALIENT, ROUND, WEAK_MAGNET):
        for n in SPEEDS[::2]:
            w = rpm(m, n)
            for rs in (False, True):
                for share in (-0.98, -0.6, -0.2, 0.0, 0.05, 0.4, 0.8, 0.98):
                    T = share * abs(P.torque(m, *P.max_torque(m, w, rs, 1 if share >= 0 else -1)[:2]))
                    d, q, _ = P.reference(m, T, w, rs)
                    near("reference gives the torque, N.m", P.torque(m, d, q), T, 1e-9)
                    limits(m, d, q, w, rs)
                    gq = T / (1.5 * m.p * (m.psi + (m.Ld - m.Lq) * grid))
                    ok = (np.hypot(grid, gq) <= m.Imax) & (v_of(m, grid, gq, w, rs) <= m.Vmax)
                    near("reference current, A", I_of(d, q), np.hypot(grid, gq)[ok].min(), 2e-3)
            top = P.max_torque(m, w, True)
            assert P.reference(m, 1e4, w, True) == top      # too much asked: the highest torque


def test_round_limit_and_mirror():
    for n in SPEEDS:
        w = rpm(ROUND, n)
        near("Lq -> Ld, A", P.max_torque(NEAR_ROUND, w, False)[:2], P.max_torque(ROUND, w, False)[:2], 1e-3)
        for share in (0.3, 0.7, 1.0):
            T = share * P.torque(SALIENT, *P.max_torque(SALIENT, w, False)[:2])
            a, b = P.reference(SALIENT, T, w, False), P.reference(SALIENT, -T, w, False)
            near("mirror Rs = 0, A", a[:2], [b[0], -b[1]], 1e-9)
    assert P.mtpa(ROUND, 160.0)[0] == 0
    near("round MTPV id, A", P.mtpv(ROUND, rpm(ROUND, 13000), False)[0], -120, 1e-9)


def test_spec_values():
    m, top = SALIENT, lambda n, rs=False, s=1: P.max_torque(SALIENT, rpm(SALIENT, n), rs, s)
    is_ = lambda a, b, digits: near(f"check value {b}", a, b, 0.51 * 10**-digits)
    d, q = P.mtpa(m, 160.0)
    is_(d, -87.05, 2); is_(q, 134.25, 2); is_(P.torque(m, d, q), 62.54, 2)
    is_(P.torque(m, 0, 160), 43.20, 2)
    is_(P.rpm_from_w(m, P.base_speed(m, False)), 4756, 0)
    is_(P.rpm_from_w(m, P.base_speed(m, True)), 4707, 0)
    is_(P.rpm_from_w(m, P.diode_threshold_speed(m)) / 10, 1072, 0)
    assert top(12830)[2] == "FW" and top(12850)[2] == "MTPV"
    for n, T, digits in ((6000, 57.6, 1), (9000, 41.8, 1), (12000, 31.3, 1), (13000, 28.65, 2), (15000, 24.46, 2)):
        is_(P.torque(m, *top(n)[:2]), T, digits)
    power = [P.torque(m, *top(n)[:2]) * n * pi / 30e3 for n in range(8000, 15001, 100)]
    is_(min(power), 38.4, 1); is_(max(power), 39.6, 1)
    is_(P.torque(m, *top(9000, True)[:2]), 41.3, 1)
    d, q, _ = top(9000, True, -1)
    is_(P.torque(m, d, q), -42.3, 1); is_(d, -143, 0)
    is_(-P.power_battery(m, d, q, rpm(m, 9000)) / 1000, 39.1, 1)


# ------------------------------------------------------------------ the same model in other languages
def table(n=1500):
    rng = np.random.default_rng(3)
    return [[int(r), int(f), float(T), float(w)] for r, f, T, w in
            zip(rng.integers(0, 2, n), rng.integers(0, 2, n), rng.uniform(-70, 70, n), rng.uniform(15, 5000, n))]


def python_rows(rows):
    out = []
    for r, rs, T, w in rows:
        m, s = ROUND if r else SALIENT, 1 if T >= 0 else -1
        d, q = P.mtpa_for_torque(m, T)
        out.append([*P.max_torque(m, w, bool(rs), s)[:2], *P.reference(m, T, w, bool(rs))[:2],
                    d, q, P.torque(m, d, q), P.power_battery(m, d, q, w)])
    return out


def test_javascript_equals_python():
    if not shutil.which("node"):
        pytest.skip("Node.js not found: docs/pmsm.js was NOT checked")
    js = next(p for p in (ROOT / "src/pmsm.js", ROOT / "docs/pmsm.js", ROOT / "pmsm.js") if p.exists())
    code = """const P=require(process.argv[1]),x=JSON.parse(require('fs').readFileSync(0));
    const rows=x.rows.map(([r,rs,T,w])=>{const m=r?P.ROUND:P.SALIENT,a=P.maxTorque(m,w,!!rs,T>=0?1:-1),
      b=P.reference(m,T,w,!!rs),d=P.mtpaForTorque(m,T);
      return [a.id,a.iq,b.id,b.iq,d.id,d.iq,P.torque(m,d.id,d.iq),P.powerBattery(m,d.id,d.iq,w)]});
    let s=P.start();const run=x.want.map(([p,b])=>{const o=P.step(P.SALIENT,s,p,b,2e-4);s=o.state;const r=o.record;
      return [r.wm,r.torque,r.id,r.iq,r.v,r.pBattery]});
    const m=P.SALIENT,e=P.voltageLimit(m,3000,true,9).flatMap(a=>[a.id,a.iq]),v=P.mtpv(m,3000,false);
    console.log(JSON.stringify({rows,run,rest:[P.baseSpeed(m,false),P.baseSpeed(m,true),P.diodeThresholdSpeed(m),v.id,v.iq,...e]}))"""
    rows, t = table(), np.arange(0, 2.4, 2e-4)
    want = np.c_[t < 1.3, (t > 1.45)].astype(int).tolist()
    out = subprocess.run(["node", "-e", code, str(js)], input=json.dumps(dict(rows=rows, want=want)),
                         capture_output=True, text=True, check=True)
    got = json.loads(out.stdout)
    near("JS = Python, static points", got["rows"], python_rows(rows), 1e-6)
    s, mine = (0.0,) * 5, []
    for p, b in want:
        s, r = P.step(SALIENT, s, p, b, 2e-4)
        mine.append([r[k] for k in ("wm", "torque", "id", "iq", "v", "p_battery")])
    near("JS = Python, whole run", got["run"], mine, 1e-5)
    near("JS = Python, curves", got["rest"], [
        P.base_speed(SALIENT, False), P.base_speed(SALIENT, True), P.diode_threshold_speed(SALIENT),
        *P.mtpv(SALIENT, 3000, False), *np.array(P.voltage_limit(SALIENT, 3000, True, 9)).T.ravel()], 1e-6)


def test_matlab_file_equals_python():
    exe = shutil.which("octave-cli") or shutil.which("octave")
    if not exe:
        pytest.skip("Octave not found: pmsm.m was NOT checked")
    folder = next(p for p in (ROOT / "src", ROOT) if (p / "pmsm.m").exists())
    rows = table(150)
    code = f"""addpath('{folder}'); P = pmsm(); X = {json.dumps(rows).replace('], [', '; ').replace('[[', '[').replace(']]', ']')};
    for k = 1:rows(X)
      m = P.salient; if X(k,1), m = P.round; end
      rs = logical(X(k,2)); T = X(k,3); w = X(k,4); s = 1; if T < 0, s = -1; end
      [a,b] = P.max_torque(m,w,rs,s); [c,d] = P.reference(m,T,w,rs);
      [g,h] = P.mtpa_for_torque(m,T);
      printf('%.15g ', a,b,c,d,g,h,P.torque(m,g,h),P.power_battery(m,g,h,w)); printf('\\n');
    end"""
    out = subprocess.run([exe, "--norc", "--eval", code], capture_output=True, text=True, check=True).stdout
    near("Octave = Python, static points", [[float(x) for x in r.split()] for r in out.strip().splitlines()],
         python_rows(rows), 1e-6)


# ------------------------------------------------------------------ the simulated drive
def drive(m, throttle, coast, end, dt=1e-4):
    t = np.arange(round(end / dt) + 1) * dt
    return P.simulate(m, np.where(t < throttle, 1.0, 0), np.where(t >= coast, 1.0, 0), t)


def check_run(m, r):
    t, wm, d, q = r["t"], r["wm"], r["id"], r["iq"]
    near("run: current above Imax, A", max(np.hypot(d, q).max() - m.Imax, 0), 0, 1e-9)
    near("run: voltage above Vmax, V", max(r["v"].max() - m.Vmax, 0), 0, 1e-9)
    near("run: steady voltage above Vmax, V", max(v_of(m, d, q, m.p * wm, True).max() - m.Vmax, 0), 0, 1e-9)
    assert wm.min() >= 0, "turned backwards"
    assert not np.any((r["pedal"] > 0) & (r["brake"] > 0)), "two pedals at once"
    area = lambda y: np.trapezoid(y, t)
    kinetic = m.J * (wm[-1]**2 - wm[0]**2) / 2
    copper = 1.5 * m.Rs * (d**2 + q**2)
    lost = area(m.Tload * np.tanh(wm / 10) * wm) + area(m.B * wm**2) + area(copper)
    near("run: energy balance, share of the kinetic energy", (area(r["p_battery"]) - lost - kinetic)
         / (m.J * wm.max()**2 / 2), 0, 1e-4)


def test_run_accelerate_and_brake():
    for m, throttle in ((SALIENT, 1.45), (ROUND, 1.6)):
        r = drive(m, throttle, throttle + 0.15, throttle + 1.3)
        check_run(m, r)
        assert r["rpm"].max() > 13000 and r["wm"][-1] < 1e-6                  # goes fast, stops
        assert {"MTPA", "FW", "MTPV"} <= set(r["region"][r["t"] < throttle])


def test_run_numbers():
    """The numbers written on the accelerate-and-brake graph and in the text."""
    r = drive(SALIENT, 1.45, 1.60, 2.50)
    kJ = r["p_battery"] / 1e3
    near("run: energy given, kJ", np.trapezoid(np.maximum(kJ, 0), r["t"]), 50.0, 0.051)
    near("run: energy back, kJ", -np.trapezoid(np.minimum(kJ, 0), r["t"]), 22.4, 0.051)
    rpm = lambda sign: P.rpm_from_w(SALIENT, P.base_speed(SALIENT, True, sign))
    near("base speed with Rs, driving and braking, rpm", [rpm(1), rpm(-1)], [4707, 4804], 0.51)


def test_run_speed_limiter():
    r = drive(SALIENT, 9, 9, 3.0)
    check_run(SALIENT, r)
    assert 15000 < r["rpm"][-1] < 15500 and r["rpm"].max() < 15500


def test_run_pedal_storm():
    """Random feet: limits and pedal rule must hold for any driver."""
    rng, t = np.random.default_rng(4), np.arange(0, 6, 2e-4)
    hold = lambda n: np.repeat(rng.uniform(0, 1.6, n).clip(0, 1), len(t) // n)
    pedal, brake = hold(40), hold(40) * np.repeat(rng.integers(0, 4, 40) == 0, len(t) // 40)
    check_run(SALIENT, P.simulate(SALIENT, pedal, brake, t))
    check_run(SALIENT, P.simulate(SALIENT, 1.0, 0.0, t[:9000], s=(100.0, 0.0, 0.0, 0.0, 0.0)))


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            try:
                test()
                print("ok  ", name)
            except pytest.skip.Exception as why:
                print("skip", name, why)
    print("\nLargest errors")
    for name, err in ERRORS.items():
        print(f"  {err:9.2e}  {name}")
