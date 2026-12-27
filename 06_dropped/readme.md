### 06_dropped

This folder contains deliverables that were dropped due to not being on the critical path of `OpenLSM`. However, they are dropped here to serve as a starting point for future work, or for others to expand upon.

#### [00_bridge_driver](00_bridge_driver) - Triple Half-Bridge Driver

> This item was dropped because a custom bridge driver isn't required, as the `TeensySFOC` works for motor development. This should be continued as a separate repo.

> *(Work in progress). The current sensors should be replaced with a magnetic sensor, and the CANBUS interface needs fixing. The schematic needs a design review also.*

A `96 V`, `30 A` triple half-bridge driver with CAN, RS-485, and `step/dir` interfaces, and full isolation between the `STM32`, the half-bridge drivers, and current sensors.

<div align="center">
  <table>
    <tr>
      <td><img src="./00_bridge_driver/05_media/mock_up_board_forward.png" alt="Driver Board TOP" width="350"></td>
      <td><img src="./00_bridge_driver/05_media/mock_up_board_back.png" alt="Driver Board Bottom" width="350"></td>
    </tr>
  </table>
</div>

#### [01_ifemm](01_ifemm) - Python library for interpreting Finite Element Method Magnetic

> This item was dropped because the `analytical model` works reasonably well. And the development time to finish it wasn't worth it, at least in regards to OpenLSM.

> *(Work in progress). IFEMM kinda works for the FEMM solution but needs more development time*

A Python library for interpreting Finite Element Method Magnetic (FEMM) files and exposing FEMM solution data 
through a Python attribute-based interface. `ifemm` exposes the `A-field` as `A(x,y)` and `B-field` as `B(x,y)`, independent of planar or axisymmetric coordinate systems.

<div align="center">
  <img 
    src="./01_ifemm/media/planar_llc_b_field.png" 
    alt="B-field of transformer" 
    style="max-width: 400px;"
  >
  <p>
  <em> B-field of a planar LLC transformer from FEMM (.ans) </em>
  </p>
</div>

---

#### [02_hybrid](02_hybrid) - Hybrid Tubular Linear Motor Model

> This item was dropped because the `analytical model` works reasonably well as an approximation within appropriate limits. If u_r!=0 then hybrid would be required for modelling.

> *(Work in progress). IFEMM works for the FEMM solution and the Biot–Savart kernel works. Just need to combine them and finish the model.*

A hybrid model using `FEMM` to compute the stator field, then using the Biot–Savart law with a parametric slot geometry to compute the armature field. The magnetic co-energy is then calculated assuming uniform magnetic permeability, and finally the spatial derivative over the z-axis is used to compute force.

<div align="center">
  <img src="./02_hybrid/media/slot_integrand_kernel.png" width="700">
  <br>
  <em>Slot integrand kernel solution.</em>
</div>

---