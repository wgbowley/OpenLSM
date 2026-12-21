/** Filename: main.cpp **/

#define STM32G431xx
#include <cstdint>
#include "generic/stm32g4xx.h"


namespace {
    // Related global variables
    volatile uint32_t g_index_pulses = 0;
    volatile bool g_index_zeroed = false;
}


extern "C" void EXTI2_IRQHandler(void) {
    if (EXTI->PR1 & EXTI_PR1_PIF2) {
        // Clear pending interrupt
        EXTI->PR1 = EXTI_PR1_PIF2;

        // Zero position on index pulse
        TIM2->CNT = 0U;
        ++g_index_pulses;
        g_index_zeroed = true;
    }
}


int main() {
    // Enable GPIOA, SYSCFG, TIM2 clocks
    RCC->AHB2ENR  |= RCC_AHB2ENR_GPIOAEN;
    RCC->APB2ENR  |= RCC_APB2ENR_SYSCFGEN;
    RCC->APB1ENR1 |= RCC_APB1ENR1_TIM2EN;
    (void)RCC->APB1ENR1;

    // PA0 and PA1 as alternating function
    GPIOA->MODER = (GPIOA->MODER & ~(GPIO_MODER_MODE0_Msk | GPIO_MODER_MODE1_Msk))
                 | (2U << GPIO_MODER_MODE0_Pos)
                 | (2U << GPIO_MODER_MODE1_Pos);

    GPIOA->AFR[0] = (GPIOA->AFR[0] & ~(GPIO_AFRL_AFSEL0_Msk | GPIO_AFRL_AFSEL1_Msk))
                  | (1U << GPIO_AFRL_AFSEL0_Pos)
                  | (1U << GPIO_AFRL_AFSEL1_Pos);

    // PA2 as input for incremental index pulse
    // Configures TIM2 in Quadrature Encoder Mode 3.
    GPIOA->MODER &= ~GPIO_MODER_MODE2_Msk;

    TIM2->CR1  = 0U;
    TIM2->PSC  = 0U;

    // 32-bit counter on TIM2
    TIM2->ARR  = 0xFFFFFFFFU;
    TIM2->SMCR = (TIM2->SMCR & ~TIM_SMCR_SMS_Msk) | (3U << TIM_SMCR_SMS_Pos);

    // Input capture digital filter and non-inverted polarity
    TIM2->CCMR1 &= ~(TIM_CCMR1_IC1F_Msk | TIM_CCMR1_IC2F_Msk);
    TIM2->CCMR1 |= (6U << TIM_CCMR1_IC1F_Pos) | (6U << TIM_CCMR1_IC2F_Pos);
    TIM2->CCER  &= ~(TIM_CCER_CC1P | TIM_CCER_CC2P);
    TIM2->EGR    = TIM_EGR_UG;
    TIM2->CR1   |= TIM_CR1_CEN;

    // Captures rising edge for incremental index pulse.
    SYSCFG->EXTICR[0] = (SYSCFG->EXTICR[0] & ~SYSCFG_EXTICR1_EXTI2_Msk)
                      | (0U << SYSCFG_EXTICR1_EXTI2_Pos);

    EXTI->RTSR1 |= EXTI_RTSR1_RT2;
    EXTI->FTSR1 &= ~EXTI_FTSR1_FT2;
    EXTI->IMR1  |= EXTI_IMR1_IM2;
    NVIC_SetPriority(EXTI2_IRQn, 2);
    NVIC_EnableIRQ(EXTI2_IRQn);

    while (true) {
        // Continuously sample encoder position and direction
        int32_t position = static_cast<int32_t>(TIM2->CNT);
        bool dir_reverse = ((TIM2->CR1 & TIM_CR1_DIR) != 0U);

        (void)position;
        (void)dir_reverse;
    }
}
