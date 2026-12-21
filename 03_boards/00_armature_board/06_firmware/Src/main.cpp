/** Filename: main.cpp **/
/** Displacement: Testing RS485 transmit without RC/EN */

#define STM32G431xx
#include <cstdint>
#include "generic/stm32g4xx.h"

int main() {
    // Clocks: GPIOA (LED), GPIOB (USART1 TX), USART1
    RCC->AHB2ENR |= RCC_AHB2ENR_GPIOAEN | RCC_AHB2ENR_GPIOBEN;
    RCC->APB2ENR |= RCC_APB2ENR_USART1EN;
    (void)RCC->AHB2ENR;
    (void)RCC->APB2ENR;

    // PA12 = push-pull output (LED)
    GPIOA->MODER = (GPIOA->MODER & ~GPIO_MODER_MODE12_Msk) | (1U << GPIO_MODER_MODE12_Pos);
    GPIOA->OTYPER  &= ~GPIO_OTYPER_OT12;
    GPIOA->OSPEEDR &= ~GPIO_OSPEEDR_OSPEED12_Msk;

    // PB6 = USART1_TX, AF7. PB7 left alone (no RX).
    GPIOB->MODER = (GPIOB->MODER & ~GPIO_MODER_MODE6_Msk)
                 | (2U << GPIO_MODER_MODE6_Pos);
    GPIOB->AFR[0] = (GPIOB->AFR[0] & ~GPIO_AFRL_AFSEL6_Msk)
                  | (7U << GPIO_AFRL_AFSEL6_Pos);

    // USART1: 115200 8N1, TX only (no RE), 16 MHz PCLK2
    USART1->BRR = 16000000U / 115200U;
    USART1->CR1 = USART_CR1_TE | USART_CR1_UE;

    while (true) {
        // Blast 0x55 (0101... pattern) on USART1 -> PB6 -> DI -> A/B
        while (!(USART1->ISR & USART_ISR_TXE_TXFNF)) {}
        USART1->TDR = 0x55;

        // Toggle PA12 LED
        if (GPIOA->ODR & GPIO_ODR_OD12) {
            GPIOA->BSRR = GPIO_BSRR_BR12;
        } else {
            GPIOA->BSRR = GPIO_BSRR_BS12;
        }

        for (volatile uint32_t i = 0; i < 1'500'000; ++i) {}
    }
}
