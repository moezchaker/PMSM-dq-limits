function P = pmsm()
% PMSM with constant inductances (no saturation): where to put the current arrow (id, iq).
% Invented motor. Base MATLAB, no toolbox; also runs in GNU Octave. Same formulas as pmsm.py.
%
%   P = pmsm();  m = P.salient;  w = 9000*pi/30*m.p;
%   [id, iq, region] = P.max_torque(m, w, false, 1)
%
% "eq. n" is the equation number in docs/derivations.md. Amplitude-invariant dq, peak values, motor convention.
% w  = electrical speed in rad/s, w/p = mechanical speed in rad/s. sgn = 1 drives, -1 brakes.
% rs = false: resistance left out of the voltage limit (closed formulas, graphs of the limits).
% rs = true : resistance counted (what the simulated drive does).
P.salient = struct('p',3, 'psi',0.060, 'Ld',0.50e-3, 'Lq',1.00e-3, 'Rs',0.020, 'Imax',160, 'Vdc',350);
P.round = P.salient;  P.round.Lq = 0.50e-3;
P.torque = @torque;              P.voltage = @voltage;          P.power_battery = @power_battery;
P.mtpa = @mtpa;                  P.mtpa_for_torque = @mtpa_for_torque;
P.mtpv = @mtpv;                  P.voltage_limit = @voltage_limit;
P.base_speed = @base_speed;      P.diode_threshold_speed = @diode_threshold_speed;
P.max_torque = @max_torque;      P.reference = @reference;
end

% ---------------------------------------------------------------- the physics
function T = torque(m, id, iq)
T = 1.5*m.p*(m.psi*iq - (m.Lq - m.Ld)*id.*iq);                              % eq. 2
end

function [vd, vq] = voltage(m, id, iq, w, rs)
R = m.Rs*rs;                                                                % steady state
vd = R*id - w.*m.Lq.*iq;                                                    % eq. 1
vq = R*iq + w.*(m.Ld*id + m.psi);                                           % eq. 1
end

function Pb = power_battery(m, id, iq, w)
Pb = torque(m, id, iq).*w/m.p + 1.5*m.Rs*(id.^2 + iq.^2);                   % eq. 9, > 0: battery gives
end

% ---------------------------------------------------------------- the curves
function [x, y] = touch(flux, D, radius)
% Point of a circle (0, 0, radius) that touches a line y (flux - D x) = constant.
x = -2*D*radius.^2 ./ (flux + sqrt(flux^2 + 8*D^2*radius.^2));              % eq. 5 and 8
y = sqrt(radius.^2 - x.^2);
end

function [id, iq] = mtpa(m, I)
% Most torque for a current I (number or array).
[id, iq] = touch(m.psi, m.Lq - m.Ld, I);                                    % eq. 5
end

function [id, iq] = mtpa_for_torque(m, T)
% Smallest current that gives T, no voltage limit.
I = bisect(@(x) mtpa_torque(m, x) - abs(T), abs(T)/(1.5*m.p*m.psi), 0);     % eq. 2 and 5
[id, iq] = mtpa(m, I);
if T < 0, iq = -iq; end                                                     % eq. 11
end

function T = mtpa_torque(m, I)
[id, iq] = mtpa(m, I);
T = torque(m, id, iq);
end

function [id, iq] = mtpv(m, w, rs, sgn)
% Most torque for the voltage. With rs = true: only above base speed.
if rs
    a = bisect(@(x) limit_slope(m, w, sgn, x), pi/3, pi);                   % torque stops growing
    [id, iq] = current_on_limit(m, w, sgn*a);
else
    [flux_d, flux_q] = touch(m.Lq*m.psi, m.Lq - m.Ld, m.Vdc/sqrt(3)/w);     % eq. 8
    id = (flux_d - m.psi)/m.Ld;
    iq = sgn*flux_q/m.Lq;
end
end

function [id, iq] = voltage_limit(m, w, rs, n)
% The voltage ellipse at speed w: arrays to plot.
if ~rs, m.Rs = 0; end
[id, iq] = current_on_limit(m, w, linspace(-pi, pi, n));                    % eq. 4
end

function w = base_speed(m, rs, sgn)
% Highest w that still allows the full MTPA torque.
[id, iq] = mtpa(m, m.Imax);
w = m.Vdc/sqrt(3) / hypot(m.Lq*iq, m.psi + m.Ld*id);                        % eq. 6
if rs, w = bisect(@(x) over(m, id, sgn*iq, x, true), 2*w, 0); end
end

function w = diode_threshold_speed(m)
w = m.Vdc/(sqrt(3)*m.psi);                                                  % eq. 12
end

% ---------------------------------------------------------------- where to put the arrow
function [id, iq, region] = max_torque(m, w, rs, sgn)
% Highest torque at speed w (sgn = -1: hardest braking).
[id, iq] = mtpa(m, m.Imax);  iq = sgn*iq;  region = 'MTPA';
if over(m, id, iq, w, rs) <= 0, return, end                                 % eq. 4
if m.psi/m.Ld < m.Imax                                                      % eq. 8
    [vd, vq] = mtpv(m, w, rs, sgn);
    if hypot(vd, vq) <= m.Imax, id = vd;  iq = vq;  region = 'MTPV';  return, end   % eq. 3
end
if over(m, -m.Imax, 0, w, rs) > 0
    id = -m.Imax;  iq = 0;  region = 'OVERSPEED';  return
end
circle = @(x) sgn*sqrt(m.Imax^2 - x^2);                                     % eq. 3
id = bisect(@(x) over(m, x, circle(x), w, rs), id, -m.Imax);                % eq. 7
iq = circle(id);  region = 'FW';
end

function [id, iq, region] = reference(m, T, w, rs)
% Smallest current that gives the torque T inside both limits.
sgn = 1;  if T < 0, sgn = -1; end
[id_top, iq_top, region] = max_torque(m, w, rs, sgn);
id = id_top;  iq = iq_top;
if abs(T) >= abs(torque(m, id, iq)), return, end                            % too much asked
[id, iq] = mtpa_for_torque(m, T);  region = 'MTPA';
if over(m, id, iq, w, rs) <= 0, return, end
line_T = @(x) T/(1.5*m.p*(m.psi - (m.Lq - m.Ld)*x));                        % eq. 2 solved for iq
id = bisect(@(x) over(m, x, line_T(x), w, rs), id, id_top);                 % eq. 7, part torque
iq = line_T(id);  region = 'FW';
end

% ---------------------------------------------------------------- small tools
function b = bisect(f, a, b)
% f(a) > 0 and f(b) <= 0. Returns the side where f <= 0 (inside the limit).
for n = 1:60
    c = (a + b)/2;
    if f(c) > 0, a = c; else, b = c; end
end
end

function y = over(m, id, iq, w, rs)
% > 0 when the voltage limit is passed.
[vd, vq] = voltage(m, id, iq, w, rs);
y = (vd^2 + vq^2)/(m.Vdc^2/3) - 1;                                          % eq. 4
end

function [id, iq, dd, dq] = current_on_limit(m, w, a)
% Current when the voltage is Vmax at angle a from the q axis, and its slope in a.
vd = -m.Vdc/sqrt(3)*sin(a);  vq = m.Vdc/sqrt(3)*cos(a);
det = m.Rs^2 + w^2*m.Ld*m.Lq;
id = (m.Rs*vd + w*m.Lq*(vq - w*m.psi))/det;                                 % eq. 1 inverted
iq = (m.Rs*(vq - w*m.psi) - w*m.Ld*vd)/det;
dd = (-m.Rs*vq + w*m.Lq*vd)/det;
dq = (m.Rs*vd + w*m.Ld*vq)/det;
end

function y = limit_slope(m, w, sgn, a)
[id, iq, dd, dq] = current_on_limit(m, w, sgn*a);
y = dq*(m.psi - (m.Lq - m.Ld)*id) - (m.Lq - m.Ld)*iq*dd;                    % derivative of eq. 2
end
