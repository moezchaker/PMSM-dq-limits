# Derivations

Short proofs, in the order of the [README](../README.md). The numbers (1) to (12) are the ones in the code.

$\psi$ is the magnet flux, $\psi_d$ and $\psi_q$ are the total fluxes, $\Delta L = L_q - L_d$.

## 1. The factor 3/2

Three phases, each with peak values $V$ and $I$, and a phase shift $\varphi$:

```math
\begin{aligned}
P &= \sum_{k=0}^{2} V\cos(x_k)\, I\cos(x_k-\varphi), \quad x_k = \theta - k\,\tfrac{2\pi}{3} && \text{power of three phases}\\
  &= \tfrac{1}{2} V I \sum_{k} \left[\cos\varphi + \cos(2x_k-\varphi)\right] && \text{product of two cosines}\\
  &= \tfrac{3}{2}\, V I \cos\varphi && \text{the three ripples add up to zero}
\end{aligned}
```

One phase gives 1/2, the mean of $\cos^2$. Three phases give 3/2. In dq, $VI\cos\varphi$ is the dot product of the two arrows:

```math
P = \tfrac{3}{2}\left(v_d i_d + v_q i_q\right)
```

## 2. Pole pairs

```math
\theta = p\,\theta_m \qquad \omega = p\,\omega_m
```

One turn of the rotor shows $p$ north poles to each phase. So the electrical angle turns $p$ times faster.

## 3. Voltage from the turning frame

Write each arrow as one complex number, $x = x_d + j x_q$. Seen from the stator, it is $x e^{j\theta}$.

```math
\begin{aligned}
v\,e^{j\theta} &= R_s\, i\,e^{j\theta} + \frac{d}{dt}\!\left(\Psi\, e^{j\theta}\right) && \text{Ohm and Faraday, in the stator}\\
v &= R_s\, i + \frac{d\Psi}{dt} + j\,\omega\,\Psi && \text{product rule, then divide by } e^{j\theta}\\
j\,\omega\,(\psi_d + j\,\psi_q) &= -\,\omega\,\psi_q + j\,\omega\,\psi_d && j \text{ turns each flux by } 90^\circ
\end{aligned}
```

So the q flux gives a voltage on the d axis, and the d flux gives a voltage on the q axis. With $\psi_d = \psi + L_d i_d$ and $\psi_q = L_q i_q$:

```math
\begin{aligned}
v_d &= R_s i_d + L_d \frac{di_d}{dt} - \omega L_q i_q \\
v_q &= R_s i_q + L_q \frac{di_q}{dt} + \omega\,(L_d i_d + \psi)
\end{aligned} \qquad (1)
```

$\omega\psi$ is the voltage of the magnets alone.

## 4. Torque from the power balance

This is the main road. It needs no picture of forces on wires.

Put (1) in the power of section 1, and sort the terms:

```math
P = \underbrace{\tfrac{3}{2} R_s (i_d^2 + i_q^2)}_{\text{heat in the copper}}
+ \underbrace{\frac{d}{dt}\!\left[\tfrac{3}{4}\left(L_d i_d^2 + L_q i_q^2\right)\right]}_{\text{change of stored field energy}}
+ \underbrace{\tfrac{3}{2}\,\omega\,(\psi_d i_q - \psi_q i_d)}_{\text{what is left: the shaft}}
```

```math
\begin{aligned}
T\,\omega_m &= \tfrac{3}{2}\,\omega\,(\psi_d i_q - \psi_q i_d) && \text{the rest is mechanical power}\\
T &= \tfrac{3}{2}\,p\,(\psi_d i_q - \psi_q i_d) && \omega = p\,\omega_m\\
T &= \tfrac{3}{2}\,p\left[\psi\, i_q - \Delta L\, i_d i_q\right] && \text{put in } \psi_d,\ \psi_q
\end{aligned} \qquad (2)
```

Iron loss is left out. The test file checks (2) a second way, from the energy of three real phase windings.

## 5. MTPA: the most torque for a given current

Maximise $f = (\psi - \Delta L i_d) i_q$ on the circle

```math
i_d^2 + i_q^2 = I^2, \qquad I \le I_{max} \qquad (3)
```

With one Lagrange multiplier $\lambda$ (at the best point, circle and torque line touch):

```math
\begin{aligned}
-\Delta L\, i_q &= 2\lambda\, i_d && \text{slope along } i_d\\
\psi - \Delta L\, i_d &= 2\lambda\, i_q && \text{slope along } i_q\\
-\Delta L\, i_q^2 &= i_d\,(\psi - \Delta L\, i_d) && \text{remove } \lambda\\
2\,\Delta L\, i_d^2 - \psi\, i_d - \Delta L\, I^2 &= 0 && i_q^2 = I^2 - i_d^2
\end{aligned}
```

Two roots. The negative one adds reluctance torque, so keep it:

```math
i_d = \frac{\psi - \sqrt{\psi^2 + 8\,\Delta L^2 I^2}}{4\,\Delta L} = \frac{-2\,\Delta L\, I^2}{\psi + \sqrt{\psi^2 + 8\,\Delta L^2 I^2}} \qquad (5)
```

The second form also works for $\Delta L = 0$: then $i_d = 0$.

At 160 A: $i_d = -87.0$ A, $i_q = 134.2$ A, $T = 62.5$ N·m. With $i_d = 0$: 43.2 N·m.

## 6. The voltage ellipse and base speed

The inverter gives at most $V_{max} = V_{dc}/\sqrt{3}$ (peak, per phase). Steady state, $R_s = 0$ in (1):

```math
\begin{aligned}
v_d^2 + v_q^2 &\le V_{max}^2 && \text{limit of the inverter}\\
(\omega L_q i_q)^2 + \omega^2 (\psi + L_d i_d)^2 &\le V_{max}^2 && \text{from (1)}
\end{aligned}
```

```math
(L_q i_q)^2 + (\psi + L_d i_d)^2 \le F^2, \qquad F = \frac{V_{max}}{\omega} \qquad (4)
```

This is an ellipse. Its centre is $i_d = -\psi/L_d$, where the total d flux is zero. Its half-widths are $F/L_d$ and $F/L_q$.

Base speed: the ellipse passes through the MTPA point of $I_{max}$.

```math
\omega_{base} = \frac{V_{max}}{\sqrt{(L_q i_q)^2 + (\psi + L_d i_d)^2}} \quad\Rightarrow\quad 4756\ \text{rpm} \qquad (6)
```

With $R_s$: 4707 rpm driving, 4804 rpm braking.

<img src="../figures/8_voltage_and_speed.svg" width="680" alt="Voltage used at full torque reaches 202 V at 4756 rpm and stays there. The magnet voltage alone passes 202 V at 10,720 rpm.">

*Rs = 0. Above 4756 rpm the voltage is all used. Above 10,720 rpm the magnets alone would need more.*

## 7. Flux weakening: circle meets ellipse

Put $i_q^2 = I_{max}^2 - i_d^2$ in (4) with the equal sign:

```math
(L_d^2 - L_q^2)\, i_d^2 + 2\,\psi L_d\, i_d + \psi^2 + L_q^2 I_{max}^2 - F^2 = 0 \qquad (7)
```

Keep the root between $-I_{max}$ and the MTPA point. The code finds it by halving the interval, because this also works with $R_s$.

If less torque is wanted, use the MTPA point while it is inside the ellipse. If it is outside, take the point where the torque line meets the ellipse, the one with less current.

## 8. MTPV: the same problem in flux axes

At very high speed the ellipse is small and the current circle is no longer the limit. Write (2) with fluxes only:

```math
\begin{aligned}
i_d &= (\psi_d - \psi)/L_d, \quad i_q = \psi_q/L_q && \text{current from flux}\\
T &= \tfrac{3}{2}\,\frac{p}{L_d L_q}\,\left(L_q\psi - \Delta L\,\psi_d\right)\psi_q && \text{put in (2)}\\
\psi_d^2 + \psi_q^2 &= F^2 && \text{(4) is a circle here}
\end{aligned}
```

This is section 5 again, with $\psi \to L_q\psi$ and $I \to F$. So the answer is (5) with these two changes:

```math
\psi_d = \frac{-2\,\Delta L\, F^2}{L_q\psi + \sqrt{(L_q\psi)^2 + 8\,\Delta L^2 F^2}}, \qquad
i_d = \frac{\psi_d - \psi}{L_d}, \qquad
i_q = \pm\frac{\sqrt{F^2 - \psi_d^2}}{L_q} \qquad (8)
```

When the speed grows, this point goes to the centre $-\psi/L_d$. So MTPV is reached only if the centre is inside the current circle:

```math
\frac{\psi}{L_d} = 120\ \text{A} < I_{max} = 160\ \text{A} \quad\Rightarrow\quad \text{MTPV from } 12{,}840\ \text{rpm}
```

## 9. Power, motion and braking

Steady state, ideal inverter: the stored field energy does not change. Section 4 becomes

```math
P_{bat} = T\,\omega_m + \tfrac{3}{2} R_s (i_d^2 + i_q^2) \qquad (9)
```

```math
J\,\frac{d\omega_m}{dt} = T - T_{load} - B\,\omega_m \qquad (10)
```

Braking: $T$ changes sign with $i_q$ in (2), and (4) contains only $i_q^2$ (with $R_s = 0$). So braking is the mirror image of driving:

```math
(i_d,\ i_q) \;\to\; (i_d,\ -i_q) \quad\Rightarrow\quad T \to -T \qquad (11)
```

With $R_s$ the mirror is not perfect. At 9000 rpm: 41.3 N·m driving, 42.3 N·m braking.

<img src="../figures/9_brake_powers.svg" width="680" alt="Powers against brake torque at 9000 rpm. At 42.3 N·m: 39.9 kW from the shaft, 0.77 kW of heat in the copper, 39.1 kW to the battery.">

*With Rs. At full brake: 39.9 kW from the shaft, 0.8 kW in the copper, 39.1 kW to the battery.*

## 10. What if the inverter stops at high speed?

No current: only the magnet voltage is left. Between two phases its peak is $\sqrt{3} \omega\psi$. The diodes of the inverter conduct when

```math
\sqrt{3}\,\omega\psi > V_{dc} \quad\Rightarrow\quad 10{,}720\ \text{rpm} \qquad (12)
```

At this same speed the ellipse (4) passes through the origin. Above it, even zero torque needs a negative $i_d$. If the inverter stops there, the motor charges the battery and nobody controls it. Diode voltage drop is left out.
