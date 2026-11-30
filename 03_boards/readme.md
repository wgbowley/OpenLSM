### 03_boards

#### [00_armature_board](./00_armature_board) - Sensor Board

> *(Boots Correctly). Features requires validation*

A sensor board that connects to the driver over `RS-485/RS-422`. 
It features `8` NTC thermistors switched via an analog multiplexer to produce a thermal profile `T(z, t)`. 
The board also includes a `3-axis SPI accelerometer` and processes data from the encoder board.

<div align="center">
  <table>
    <tr>
      <td><img src="00_armature_board/05_media/kicad_top_layer.png" alt="Top layer"></td>
      <td><img src="00_armature_board/05_media/kicad_bottom_layer.png" alt="Bottom layer"></td>
    </tr>
    <tr>
      <td><em>Top layer - STM32, thermistor array, accelerometer & encoder</em></td>
      <td><em>Bottom layer - base resistors & decoupling capacitors for thermistors</em></td>
    </tr>
  </table>
</div>

---

#### [01_magnetic_encoder](./01_magnetic_encoder) - Linear Encoder Breakout

> *Requires. Validation*

A breakout and mechanical interface for the `AS5311` linear encoder, providing a resolution of `1.95 µm` and an estimated accuracy of `10–20 µm`, 
depending on mechanical implementation factors. The encoder operates from `0–600 mm/s` and is an incremental `A`, `B`, `Index` type.

<div align="center">
  <table>
    <tr>
      <td><img src="01_magnetic_encoder/05_media/kicad_top_layer.png" alt="Top layer"></td>
      <td><img src="01_magnetic_encoder/05_media/kicad_bottom_layer.png" alt="Bottom layer"></td>
    </tr>
    <tr>
      <td><em>Top layer - facing the magnetic scale</em></td>
      <td><em>Bottom layer - JST XH 5-pin & mounting side</em></td>
    </tr>
  </table>
</div>

---

#### [02_teensy_SFOC](./02_teensy_SFOC) - Teensy 4.1 & SimpleFOC Breakout Board

> *(Boots Correctly). Features requires validation*

The Teensy SFOC board is a breakout board for the Teensy 4.1 and SimpleFOC Arduino shield with `step/dir` input.

<div align="center">
  <table>
    <tr>
      <td><img src="./02_teensy_SFOC/05_media/kicad_top_layer.png" alt="Top layer"></td>
      <td><img src="./02_teensy_SFOC/05_media/kicad_bottom_layer.png" alt="Bottom layer"></td>
    </tr>
    <tr>
      <td><em>Top layer - Teensy & SimpleFOC shield</em></td>
      <td><em>Bottom layer - Supporting electronics</em></td>
    </tr>
  </table>
</div>

---