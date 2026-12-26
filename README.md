# Two equations that drive an electric motor

**Math is the language we gave physics, so we can talk with it.**

### ▶ [Read the full page and play with the pedal](https://moezchaker.github.io/PMSM-dq-limits/)

It starts from the dq mental model, writes two equations, and reads them step by step: light pedal, full pedal, high speed, brake.

---

**1. The dq mental model.** Sit on the rotor. The magnet stands still, and the motor is just two windings at 90°: **d** along the magnet, **q** across it. Nobody winds them: they do the same job as the three real phases in the stator, and they are easy to think with.

<img src="docs/pictures/1_two_windings.svg" width="400" alt="Seen from the rotor: two imagined windings, d along the magnet and q across it"> <img src="docs/pictures/2_three_phases.svg" width="400" alt="Really wound: three phases in the stator, around a turning magnet">

**2. Each winding makes its own flux.** The magnet is already there, on d.

$$\psi_d = \psi_m + L_d\, i_d \qquad \psi_q = L_q\, i_q$$

**3. Flux crosses current, and pushes.** The d flux crosses the q wires. The q flux crosses the d wires. That is all the torque there is. The wire is pushed one way, and the rotor the other way.

<img src="docs/pictures/3_push_on_q.svg" width="400" alt="The d flux crosses the q wires: the rotor turns forward"> <img src="docs/pictures/4_push_on_d.svg" width="400" alt="The q flux crosses the d wires: the rotor is pushed back if id is positive"> 

$$T = \tfrac{3}{2}\, p\, \left(\psi_d\, i_q - \psi_q\, i_d\right)$$

**4. Now read them.** The equations stay. Only the size of their parts changes:

<img src="docs/pictures/5_six_steps.svg" width="460" alt="The two pushes at light pedal, half, full, 9000 rpm, 18,000 rpm and brake">

<img src="docs/pictures/6_whole_path.svg" width="460" alt="All currents a drive uses: MTPA, flux weakening, MTPV, and the mirror image for braking">

Why each bar moves, and what the drive must do because of it: **[on the full page, with a pedal to play with](https://moezchaker.github.io/PMSM-dq-limits/)**.

---

## The code

Invented motor, constant inductances (no saturation), simulated. Nothing here was measured. Do not size real hardware with it.

| File | What it is |
|---|---|
| `pmsm.py`, `pmsm.m`, `docs/pmsm.js` | the same model in Python, MATLAB/Octave and JavaScript |
| `tests/test_pmsm.py` | checks the formulas against brute force: `pip install -r requirements.txt`, then `pytest` |
| `docs/derivations.md` | the proofs, for those who want them |

## Author

Moez Chaker, ENIS, University of Sfax. MIT licence. To cite, see [CITATION.cff](CITATION.cff).

Text and code were made with the help of Claude (Anthropic). The tests check the equations and the numbers.
