// Teensy 4.1 RS-485 Receive Test
// Matches STM32G431 sending 0x55 at 115200 8N1

constexpr uint8_t PIN_RS_EN  = 2;
constexpr uint8_t PIN_RS_TOG = 3;

void setup() {
  // Put transceiver into Receive Mode
  pinMode(PIN_RS_EN, OUTPUT);
  pinMode(PIN_RS_TOG, OUTPUT);
  digitalWrite(PIN_RS_EN, LOW);
  digitalWrite(PIN_RS_TOG, LOW);

  // USB Serial to PC monitor
  Serial.begin(115200);
  while (!Serial && millis() < 3000) {}

  // Hardware UART1 (Pin 0 = RX1, Pin 1 = TX1)
  Serial1.begin(115200);
  Serial.println("Teensy 4.1 RS-485 (expecting 0x55 / 'U')...");
}

void loop() {
  if (Serial1.available() > 0) {
    uint8_t byteIn = Serial1.read();

    Serial.print("Received HEX: 0x");
    if (byteIn < 0x10) Serial.print('0');
    Serial.print(byteIn, HEX);
    Serial.print(" | BIN: ");
    Serial.print(byteIn, BIN);
    Serial.print(" | ASCII: ");
    Serial.println((char)byteIn);
  }
}
