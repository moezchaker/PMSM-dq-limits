/* PMSM with constant inductances (no saturation): where to put the current arrow (id, iq).
   Invented motor, simulation only. Same model as pmsm.py. Browser: window.PMSM. Node: require().

   "eq. n" is the equation number in docs/derivations.md. Amplitude-invariant dq, peak values, motor convention.
   w = electrical speed in rad/s, wm = w / p = mechanical speed in rad/s.
   rs = false: resistance left out of the voltage limit (closed formulas, graphs of the limits).
   rs = true : resistance counted (what the simulated drive does). The caller always says which one. */
(function (root, factory) {
  if (typeof module === "object" && module.exports) module.exports = factory();
  else root.PMSM = factory();
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";
  const { PI, abs, cos, hypot, max, min, sin, sqrt, tanh } = Math;

  // motor(): the salient default. motor({ Lq: 0.5e-3 }): the round one. Change any value the same way.
  const motor = (change = {}) => ({
    p: 3, psi: 0.060, Ld: 0.50e-3, Lq: 1.00e-3, Rs: 0.020, Imax: 160, Vdc: 350, // Wb, H, ohm, A, V
    J: 0.030, Tload: 10, B: 0.002, ...change,                                   // kg.m2, N.m, N.m.s/rad
  });
  const SALIENT = motor(), ROUND = motor({ Lq: 0.50e-3 });
  const TAU = 1e-3, RISE = 0.020, AHEAD = 2 * TAU, FADE = 20, LIMITER = [15000, 15500]; // see pmsm.py

  const saliency = (m) => m.Lq - m.Ld;
  const vmax = (m) => m.Vdc / sqrt(3);
  const wFromRpm = (m, rpm) => (rpm * PI / 30) * m.p;
  const rpmFromW = (m, w) => (w / m.p) * 30 / PI;

  // ------------------------------------------------------------ the physics
  const torque = (m, id, iq) => 1.5 * m.p * (m.psi * iq - saliency(m) * id * iq);           // eq. 2

  function voltage(m, id, iq, w, rs) {                        // steady state: { vd, vq }
    const R = say(rs) ? m.Rs : 0;
    return { vd: R * id - w * m.Lq * iq, vq: R * iq + w * (m.Ld * id + m.psi) };             // eq. 1
  }

  const powerBattery = (m, id, iq, w) =>                      // > 0: battery gives, < 0: receives
    torque(m, id, iq) * w / m.p + 1.5 * m.Rs * (id * id + iq * iq);                          // eq. 9

  const loadTorque = (m, wm) => m.Tload * tanh(wm / 10);

  // ------------------------------------------------------------ the curves
  function touch(flux, D, radius) {        // circle (0, 0, radius) touches a line y (flux - D x) = constant
    const x = -2 * D * radius * radius / (flux + sqrt(flux * flux + 8 * D * D * radius * radius)); // eq. 5, 8
    return [x, sqrt(radius * radius - x * x)];
  }

  function mtpa(m, I) {                                       // most torque for a current I
    const [id, iq] = touch(m.psi, saliency(m), I);                                           // eq. 5
    return { id, iq };
  }

  function mtpaForTorque(m, T) {                              // smallest current for T, no voltage limit
    const I = bisect((x) => { const a = mtpa(m, x); return torque(m, a.id, a.iq) - abs(T); },
      abs(T) / (1.5 * m.p * m.psi), 0);                                                      // eq. 2, 5
    const { id, iq } = mtpa(m, I);
    return { id, iq: T >= 0 ? iq : -iq };                                                    // eq. 11
  }

  function mtpv(m, w, rs, sign = 1) {                         // rs = true: only above base speed
    if (say(rs)) {                         // turn the voltage arrow until the torque stops growing
      const slope = (a) => {
        const c = currentOnLimit(m, w, sign * a);
        return c.dq * (m.psi - saliency(m) * c.id) - saliency(m) * c.iq * c.dd;              // eq. 2
      };
      const { id, iq } = currentOnLimit(m, w, sign * bisect(slope, PI / 3, PI));
      return { id, iq };
    }
    const [fluxD, fluxQ] = touch(m.Lq * m.psi, saliency(m), vmax(m) / w);                    // eq. 8
    return { id: (fluxD - m.psi) / m.Ld, iq: sign * fluxQ / m.Lq };
  }

  function voltageLimit(m, w, rs, n = 181) {                  // the ellipse: [{ id, iq }, ...] to plot
    const m0 = say(rs) ? m : { ...m, Rs: 0 };
    return Array.from({ length: n }, (_, i) => {
      const { id, iq } = currentOnLimit(m0, w, -PI + 2 * PI * i / (n - 1));                  // eq. 4
      return { id, iq };
    });
  }

  function baseSpeed(m, rs, sign = 1) {                       // highest w with the full MTPA torque
    const { id, iq } = mtpa(m, m.Imax);
    const w = vmax(m) / hypot(m.Lq * iq, m.psi + m.Ld * id);                                 // eq. 6
    return say(rs) ? bisect((x) => over(m, id, sign * iq, x, true), 2 * w, 0) : w;
  }

  const diodeThresholdSpeed = (m) => m.Vdc / (sqrt(3) * m.psi);                              // eq. 12

  // ------------------------------------------------------------ where to put the arrow
  function maxTorque(m, w, rs, sign = 1) {                    // { id, iq, region }
    const a = mtpa(m, m.Imax);
    if (over(m, a.id, sign * a.iq, w, rs) <= 0) return { id: a.id, iq: sign * a.iq, region: "MTPA" }; // eq. 4
    if (m.psi / m.Ld < m.Imax) {                                                             // eq. 8
      const v = mtpv(m, w, rs, sign);
      if (hypot(v.id, v.iq) <= m.Imax) return { ...v, region: "MTPV" };                      // eq. 3
    }
    if (over(m, -m.Imax, 0, w, rs) > 0) return { id: -m.Imax, iq: 0, region: "OVERSPEED" };
    const circle = (x) => sign * sqrt(m.Imax * m.Imax - x * x);                              // eq. 3
    const id = bisect((x) => over(m, x, circle(x), w, rs), a.id, -m.Imax);                   // eq. 7
    return { id, iq: circle(id), region: "FW" };
  }

  function reference(m, T, w, rs) {        // smallest current that gives T inside both limits
    const top = maxTorque(m, w, rs, T >= 0 ? 1 : -1);
    if (abs(T) >= abs(torque(m, top.id, top.iq))) return top; // too much asked: the highest torque
    const a = mtpaForTorque(m, T);
    if (over(m, a.id, a.iq, w, rs) <= 0) return { ...a, region: "MTPA" };
    const line = (x) => T / (1.5 * m.p * (m.psi - saliency(m) * x));                         // eq. 2
    const id = bisect((x) => over(m, x, line(x), w, rs), a.id, top.id);                      // eq. 7
    return { id, iq: line(id), region: "FW" };
  }

  // ------------------------------------------------------------ the drive in time
  function foot(p, b, pWant, bWant, dt) {  // one foot: a pedal rises only when the other is at 0
    const move = (x, goal) => (goal > x ? min(goal, x + dt / RISE) : max(goal, x - dt / RISE));
    return [move(p, b === 0 && bWant === 0 ? pWant : 0), move(b, p === 0 ? bWant : 0)];
  }

  const start = () => ({ wm: 0, id: 0, iq: 0, pedal: 0, brake: 0 });

  function step(m, s, pWant, bWant, dt) {                     // dt <= 0.2 ms. { state, record }
    const { wm, id, iq, pedal: p, brake: b } = s, w = m.p * wm;
    const T = torque(m, id, iq), load = loadTorque(m, wm);
    // 1. wanted torque = pedal x highest torque. The arrow needs time to move, so look a little ahead.
    const wPlan = w + AHEAD * m.p * max((T - load - m.B * wm) / m.J, 0);                     // eq. 10
    const top = maxTorque(m, wPlan, true, b > 0 ? -1 : 1);
    const share = b > 0 ? b * clip01(wm / FADE)
      : p * clip01((LIMITER[1] - rpmFromW(m, w)) / (LIMITER[1] - LIMITER[0]));
    const wanted = share * torque(m, top.id, top.iq);
    // 2. where to put the arrow
    const ref = reference(m, wanted, wPlan, true);
    // 3. the arrow follows with a lag, on a straight line: circle and ellipse have no hollow side,
    //    so a line between two allowed points stays allowed. (Left out: the short L di/dt voltage.)
    const newId = id + dt / TAU * (ref.id - id), newIq = iq + dt / TAU * (ref.iq - iq);
    const { vd, vq } = voltage(m, id, iq, w, true);
    // 4. the rotor
    const mean = (T + torque(m, newId, newIq)) / 2;
    const newWm = wm + dt * (mean - load - m.B * wm) / m.J;                                  // eq. 10
    const [pedal, brake] = foot(p, b, pWant, bWant, dt);
    return {
      state: { wm: newWm, id: newId, iq: newIq, pedal, brake },
      record: { pedal: p, brake: b, wm, rpm: rpmFromW(m, w), torque: T, torqueWanted: wanted, load,
        friction: m.B * wm, id, iq, idRef: ref.id, iqRef: ref.iq, v: hypot(vd, vq),
        pBattery: powerBattery(m, id, iq, w), region: ref.region },
    };
  }

  // For an animation: one frame. Cuts the time in steps of at most 0.2 ms.
  function advance(m, s, pWant, bWant, seconds) {
    const n = max(1, Math.ceil(seconds / 2e-4 - 1e-9));
    let out;
    for (let i = 0; i < n; i++) { out = step(m, s, pWant, bWant, seconds / n); s = out.state; }
    return out;
  }

  // ------------------------------------------------------------ small tools
  function say(rs) {
    if (typeof rs !== "boolean") throw new TypeError("say rs = true or false");
    return rs;
  }
  const clip01 = (x) => min(max(x, 0), 1);

  function bisect(f, a, b) {               // f(a) > 0, f(b) <= 0. Returns the side where f <= 0
    for (let i = 0; i < 60; i++) {
      const c = (a + b) / 2;
      if (f(c) > 0) a = c; else b = c;
    }
    return b;
  }

  function over(m, id, iq, w, rs) {                           // > 0 when the voltage limit is passed
    const { vd, vq } = voltage(m, id, iq, w, rs), V = vmax(m);
    return (vd * vd + vq * vq) / (V * V) - 1;                                                // eq. 4
  }

  function currentOnLimit(m, w, a) {       // current when the voltage is Vmax at angle a from q; its slope
    const V = vmax(m), vd = -V * sin(a), vq = V * cos(a), det = m.Rs * m.Rs + w * w * m.Ld * m.Lq;
    const solve = (x, y) => [(m.Rs * x + w * m.Lq * y) / det, (m.Rs * y - w * m.Ld * x) / det]; // eq. 1
    const [id, iq] = solve(vd, vq - w * m.psi), [dd, dq] = solve(-vq, vd);
    return { id, iq, dd, dq };
  }

  return { SALIENT, ROUND, motor, vmax, wFromRpm, rpmFromW, torque, voltage, powerBattery, loadTorque,
    mtpa, mtpaForTorque, mtpv, voltageLimit, baseSpeed, diodeThresholdSpeed, maxTorque, reference,
    foot, start, step, advance };
});
