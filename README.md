<!--
Color Palette:
FFFFFF - pure white 
FF8F0E - bold, warm orange with a strong golden-yellow undertone

Thanks for downloading the OpenLSM repository `▽`ʃ♡
- William Bowley
-->

<div align="center">
  <img src="05_media/01_logos/github_dark_mode_background.png" alt="OpenLSM" width="700" style="border-radius: 8px;">
  
  Low-Cost Linear Synchronous Permanent-Magnet Motor <br>
</div>

### Overview

<b>OpenLSM</b> is an open-source project to design low-cost linear motors for 3D printers and related Cartesian motion systems. 
The project intends to require only limited tooling, specifically a `lathe` (and supporting tools), `soldering equipment`, a `3D printer`, and a lot of `patience`. 
Ultimately, the project will conclude by establishing a `reference design` that is intended to be extended upon by the community.

### Objectives

```
- [x] Support voltage bus ranges of `12 V_dc` and `24 V_dc`.
- [x] Validate the TeensySFOC, armature board and encoder board for linear motor applications.
- [x] Total BOM cost for the motor (armature + stator) under $100 AUS.
- [/] Achieve a target force per amp of `3.0-15 N/A_rms` and positional accuracy of `1.96-50 µm`.
- [/] Reach an asymptote temperature of `60°C` under constant `5-10 N` static loading.
- [/] Validate motor performance (100h+) and generate performance curves for each voltage range.
- [/] Scope a `Prototype Gamma` as an entry point for contributors to extend beyond OpenLSM.
```
> *(Note). `[/]` In progress. `[x]` Complete.*

---

### Motor

An `ironless tubular linear` motor featuring a passive radial `6061` anodized heat sink potted around the enameled copper slots. Due to the low electrical frequency of ~`65 Hz` at a linear velocity of `650 mm/s`, eddy currents are a second-order effect compared to removing heat from the slots. The armature has `18 slots` of `0.3 mm` diameter enamelled wire, with `6` slots in series per phase. The stator is a carbon fibre tube with `10 mm × 10 mm N52` poles arranged as `(N-S|S-N)`. The motor is intended to be used with `12–24 V` supplies.

<div align="center">
  <a href="https://a360.co/4z4PTOW">
    <img 
    src="./05_media/03_prototype_beta/rev_3/01_cad/motor_design_in_cad_cross_section.png" 
    alt="Cross Section CAD"
     width="700"
     >
  </a>
  
  <em>Cross-sectional analysis of armature & stator (Click image for fusion 360 webview.)</em>
</div>

<br>

See [`design notes`](./02_motors/01_prototype_beta/rev_3) for more details.

### Simulation

#### Magnetic Model

This analytical model uses control currents `(id, iq)` and then a three-phase transform to compute the phase current based on position, 
then uses 1D field approximations to compute the magnetic co-energy, and finally uses its spatial derivative over the z-axis to compute force. 
This is then repeated across the stator to produce a force vs position graph.

<div align="center">
  <img src="./05_media/03_prototype_beta/rev_3/00_design/predicted_performance.png" alt="Magnetic Model" width="700">
  <p><em>1D field approximation and FOC showing position (linear) vs force (linear).</em></p>
</div>

<br>

See [`../00_magnetic`](./01_simulation/00_magnetic) for more details.

#### Thermal Model

This analytical model uses heat conduction to model the temperature drop across the potting material and heat sink base. It then uses the surface temperature
of the exposed heat sink to calculate the conductive, convective and radiate heat dissipation of a specific geometry. It then repeats this across a grid
of fin spacing and radial fin sizes to produce a thermal performance graph.

<div align="center">
  <img src="./05_media/00_simulation/01_thermal/example.png" alt="Thermal Model" width="700">
  <p><em>Grid search over fin axial spacing and outer diameter.</em></p>
</div>

<br>

See [`../01_thermal`](./01_simulation/01_thermal) for more details.

#### Winding & Potting

> *(work in progress).*

A custom winding machine was developed that wound the 18 slots within the motor. The `ER218` potting material then connected the outer forms and the annulus heat sink to the slots, forming the motor armature.

#### Winding Machine

The machine used two `NEMA17` motors, one in angular control (spindle) and the other in torque control (spool), to lay the concentric turns, and the perpendicular axis to the z-r plane was then controlled using another `NEMA17` in position control using a linear encoder (`AS5311`). All three motors used a custom PCB with a `DRV8874` and `MA730` on each, feeding back to a Teensy 4.1. 

<div align="center">
  <table>
    <tr>
      <td align="center">
        <img src="./05_media/04_fixtures/00_winding/00_cad/stand.png" alt="CAD" width="350">
        <br>
        <em>Mechanical Base</em>
      </td>
      <td align="center">
        <img src="./05_media/04_fixtures/00_winding/00_cad/StepperFOC_board_top.png" alt="StepperFOC Board" width="350">
        <br>
        <em>StepperFOC Board</em>
      </td>
    </tr>
  </table>
</div>

### Supporting Boards

#### Validation Stand & Sensors

The integrated sensor boards are a platform for measuring the motor's position, acceleration, and thermal profile `T(z, t)`. 
The system consists of two boards: an encoder board with a resolution of `1.96 µm` and estimated accuracy of `10–20 µm`,
and a sensor board featuring a thermistor array, `3-axis` SPI accelerometer, encoder interface, and `RS-485/RS-422` output, 
all collected via an `STM32`.

<div align="center">
  <a href="https://a360.co/4sZ6hOq">
    <img 
    src="./05_media/04_fixtures/02_validation_setup/rev_1/stand.png" 
    alt="CAD"
    width="700"
    >
  </a>
  
  <em>Validation stand with boards and prototype beta rev 3 (click image for Fusion 360 webview).</em>
</div>

#### TeensySFOC

The TeensySFOC board is a breakout board for the Teensy 4.1 and SimpleFOC Arduino shield with `step/dir` input. 
It is a development board that is not intended for long-term usage.

<div align="center">
  <img src="./05_media/04_fixtures/02_validation_setup/rev_0/pre-motor-assembly.jpg" alt="Test-stand" width="500">
  <p><em>Validation stand with populated teensySFOC, encoder and armature board.</em></p>
</div>

<br>

For boards, see [`03_boards`](./03_boards/). <br>
For fixtures, see [`04_fixtures`](./04_fixtures/).

---

<!--

### Alpha

An `ironless planar linear` motor with a polylactic acid (PLA) armature featuring `6` slots, hand wound using `0.2 mm` diameter enameled copper wire and `5 mm` wide Kapton tape, with `2` slots in-series per phase `(WYE)`. The stator, similar to the armature, was printed in PLA and had `4` pole pairs per armature length and `10` pole pairs total. The motor produced measurable force, although the force output was not quantified before the PLA coil forms deformed due to thermal stress.

<div align="center">
  <img src="05_media/02_prototype_alpha/02_experimental/side_view_on_test_stand.jpg" alt="side view on test stand" width="700">
  <br>
  <em>Side view on test stand.</em>
</div>

<br>

The main conclusion from Prototype Alpha is that `planar linear motors` likely require `laminated silicon steel` armatures to produce force efficiently. In response, Prototype Beta shifts to an `ironless tubular topology` with the goal of quantifying force output and thermal performance.

See the [`alpha notes`](./02_motors/00_prototype_alpha) for more details.

---

-->

### Documentation

Each section of the repo is self-documenting.  
For internal documentation, credits, and contributors, refer to [`00_docs`](./00_docs/).

#### Dropped

This folder contains items that were attempted but dropped, as they were determined to not serve the critical path of the project.

```
00 - 96 V, 30 A triple half-bridge driver.
01 - Python library for interpreting FEMM
02 - Hybrid model between FEMM and Biot–Savart
```

See [`06_dropped`](./06_dropped/) for more details.

#### Bibtex

```
@misc{openLSM_2026,
  author = {William Bowley},
  title = {openLSM: Low-Cost Linear Synchronous Permanent-Magnet Motor},
  url = {https://github.com/wgbowley/openLSM},
  year = {2026},
  note = {GitHub repository},
  license = {MIT}
}
```

---
