# pmsm-dq-limits

**Where does the current go when a PMSM accelerates and brakes?**

<img src="figures/5_whole_path.svg" width="480" alt="dq plane. The current follows the MTPA curve to 160 A, then the current circle from 4756 to 12,840 rpm, then the MTPV curve. Braking is the mirror image.">

Two curves and the area between them answer: MTPA, MTPV, flux weakening. Seven steps build them, one equation and one graph at a time.

> **Invented motor, constant inductances (no saturation), simulated.** Nothing here was measured.
>
> $p=3$, $\psi=60$ mWb, $L_d=0.5$ mH, $L_q=1.0$ mH, $R_s=20$ mΩ, $I_{max}=160$ A, $V_{dc}=350$ V

- **Move the point yourself:** [moezchaker.github.io/PMSM-dq-limits](https://moezchaker.github.io/PMSM-dq-limits/) (in your browser, nothing to install)
- **Every proof:** [docs/derivations.md](docs/derivations.md) (same equation numbers)

---

## 1. Where does torque come from?

```math
F = B\,I\,l
```

```math
T = \tfrac{3}{2}\,p\,\left(\psi_d\, i_q - \psi_q\, i_d\right)
```

$p$: pole pairs. $\psi_d$, $\psi_q$: total flux on the magnet axis (d) and 90° ahead of it (q).

A magnetic field pushes a wire that carries current. Only the current **across** the flux gives torque: this is a cross product.

<img src="figures/1_flux_and_current.svg" width="680" alt="Flux vector and current vector. The parallelogram between them has an area of 13.9 Wb·A, which gives 62.5 N·m.">

*Current at MTPA, 160 A. Torque does not depend on Rs.*

<details>
<summary>From the force to the cross product</summary>

One coil of $N$ turns, length $l$, radius $r$, in a uniform field $B$. Two sides are pushed:

```math
T = 2N\,B\,I\,l\,r = \underbrace{(N\,B\,2rl)}_{\text{largest flux }\Psi}\, I
```

At any other angle:

```math
T = \Psi\, I \sin\delta
```

$\delta$ is the angle from flux to current. The coil is on the stator. The rotor gets the opposite torque: this is $T$. Two axes, three phases and $p$ pole pairs then give the equation above.

This is a picture, not a proof: in a real motor the wires sit in slots and most of the force acts on the iron teeth. The [power balance](docs/derivations.md#4-torque-from-the-power-balance) gives the same equation without this picture.

</details>

## 2. Why is id = 0 not the best?

```math
\psi_d = \psi + L_d\, i_d
\qquad
\psi_q = L_q\, i_q
```

```math
\Delta L = L_q - L_d
```

```math
T = \tfrac{3}{2}\,p\,\Big[\underbrace{\psi\, i_q}_{\text{magnet}} \; \underbrace{-\,\Delta L\, i_d\, i_q}_{\text{reluctance}}\Big] \tag{2}
```

The magnet part needs only $i_q$. The rotor iron also turns towards its easy flux path: a negative $i_d$ uses this.

<img src="figures/2_two_torques.svg" width="680" alt="Torque against current angle at 160 A. The magnet part, the reluctance part and their sum. Peak 62.5 N·m at 33 degrees, 43.2 N·m with id = 0.">

*Same 160 A everywhere. Torque does not depend on Rs.*

## 3. How to get the most torque per ampere? (MTPA)

```math
i_d = \frac{-2\,\Delta L\, I^2}{\psi + \sqrt{\psi^2 + 8\,\Delta L^2 I^2}} \tag{5}
```

```math
i_q = \pm\sqrt{I^2 - i_d^2}
```

For each torque, take the shortest current arrow. There, the current circle just touches the torque line.

<img src="figures/3_mtpa.svg" width="680" alt="dq plane with the 160 A circle, torque lines at 20, 40 and 62.5 N·m, and the MTPA curve.">

*MTPA does not depend on Rs.*

## 4. Why does speed cost voltage?

```math
\begin{aligned}
v_d &= R_s i_d - \omega L_q i_q \\
v_q &= R_s i_q + \omega\,(L_d i_d + \psi)
\end{aligned} \tag{1}
```

```math
(L_q i_q)^2 + (\psi + L_d i_d)^2 \le F^2 \tag{4}
```

```math
F = \frac{V_{max}}{\omega}
```

$F$: largest flux allowed (not the force of step 1).

A turning flux makes a voltage. Twice the speed, half the flux allowed: the ellipse shrinks.

<img src="figures/4_voltage_limit.svg" width="680" alt="Voltage ellipses at 4756, 9000 and 15,000 rpm around the centre at id = -120 A, with the 160 A circle.">

*Same axes as step 3. Rs = 0. The current must stay inside the circle and inside the ellipse.*

## 5. Where does the arrow go above base speed?

```math
\underbrace{i_d^2 + i_q^2 = I_{max}^2 \;\text{ and }\; (4)}_{\text{flux weakening: circle meets ellipse}}
```

```math
\underbrace{\psi_d = \frac{-2\,\Delta L\, F^2}{L_q\psi + \sqrt{(L_q\psi)^2 + 8\,\Delta L^2 F^2}}}_{\text{MTPV: same form as MTPA}}
```

```math
i_d = \frac{\psi_d - \psi}{L_d} \tag{8}
```

A negative $i_d$ works against the magnet flux, so the voltage stays inside its limit. At very high speed, MTPV (maximum torque per volt) gives the most torque for the flux allowed.

<img src="figures/5_whole_path.svg" width="680" alt="The whole path: MTPA in blue, flux weakening in amber, MTPV in violet, with 4756 and 12,840 rpm marked.">

*Same axes. Rs = 0. MTPV exists here because ψ / Ld = 120 A is less than 160 A.*

**With less torque, the arrow stays inside the circle.** It leaves MTPA and slides left along its torque line, held by the ellipse alone. So MTPA and MTPV are curves, but flux weakening is the area between them.

<img src="figures/5b_part_torque.svg" width="680" alt="dq plane. At 30 and 12 N·m the current leaves the MTPA curve and moves left along the torque line, inside the 160 A circle, until the circle or the MTPV curve.">

*Rs = 0. Each green path is one torque, with rising speed.*

## 6. What does the driver get?

```math
P = T\,\omega_m
\qquad
\omega_m = \frac{\omega}{p}
```

Above base speed the torque falls, but the speed rises. From about 8000 rpm the power is nearly flat.

<img src="figures/6_torque_and_power.svg" width="680" alt="Highest torque and power against speed, driving and braking. 62.5 N·m up to 4756 rpm, then 38 to 40 kW from 8000 to 15,000 rpm.">

*Rs = 0. Highest torque at each speed.*

## 7. Where does the braking energy go?

```math
J\,\frac{d\omega_m}{dt} = T - T_{load} - B\,\omega_m \tag{10}
```

```math
P_{bat} = T\,\omega_m + \tfrac{3}{2} R_s \left(i_d^2 + i_q^2\right) \tag{9}
```

$J$: inertia. $T_{load}$: load torque. $B$: friction (not the field of step 1).

To brake, $i_q$ changes sign and $i_d$ stays negative. The shaft power goes back to the battery, and the copper takes its share.

<img src="figures/7_accelerate_and_brake.svg" width="680" alt="Simulated run: speed, torque, id and iq, and battery power against time. The battery gives 50 kJ and gets 22 kJ back.">

*Simulated run, with Rs. The load, the friction and the copper use the rest of the energy.*

---

## Run it

```bash
pip install -r requirements.txt
python make_figures.py      # draws every graph again
pytest                      # checks the formulas against brute force
```

```python
from pmsm import SALIENT as m, reference, torque, w_from_rpm

i_d, i_q, zone = reference(m, 30.0, w_from_rpm(m, 9000), rs=True)   # 30 N·m at 9000 rpm
print(i_d, i_q, zone, torque(m, i_d, i_q))
```

| File | What it is |
|---|---|
| `pmsm.py`, `pmsm.m`, `docs/pmsm.js` | the same model in Python, MATLAB/Octave and JavaScript |
| `make_figures.py` | draws the graphs |
| `tests/test_pmsm.py` | the checks |

## Conventions

| | |
|---|---|
| Values | peak, per phase; amplitude-invariant dq |
| Axes | d on the magnet north, q ahead by 90° electrical |
| Signs | motor convention: $T\omega_m < 0$ brakes, $P_{bat} < 0$ charges |
| Speed | $\omega = p \omega_m$, with $p$ = pole **pairs** |
| Voltage | $V_{max} = V_{dc}/\sqrt{3} = 202$ V, no overmodulation |
| Resistance | graphs of the limits: $R_s = 0$; step 7: with $R_s$. Base speed: 4756 rpm without $R_s$; with it, 4707 rpm driving and 4804 rpm braking |

## Limits of this model

- The motor is invented. Do not size real hardware with it.
- Constant inductances: no saturation, no cross-coupling.
- No iron loss, no inverter loss, constant temperature.
- The voltage needed to change the current quickly ($L \cdot di/dt$) is not counted.
- No demagnetisation check. $i_d$ goes to −160 A, beyond $-\psi/L_d = -120$ A: there the total d flux changes sign.

## Author

Moez Chaker, ENIS, University of Sfax. MIT licence. To cite, see [CITATION.cff](CITATION.cff).

Text and code were made with the help of Claude (Anthropic). The tests check the equations and the numbers.
