#include "beidou_b1i_code.h"
#include <array>
#include <bitset>
#include <cmath>
#include <string>

void beidou_b1i_code_gen(int* dest, int prn)
{
    constexpr int code_length = 2046;
    // Phase assignment tables for B1I Gold code
    const std::array<int, 63> phase1 = {1, 1, 1, 1, 1, 1, 1, 1, 2, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4, 5, 5, 5, 5, 5, 6, 6, 6, 6, 8, 8, 8, 9, 9, 10, 2, 3, 3, 3, 3, 3, 4, 4, 5, 5, 5, 5, 6, 8, 9, 9, 3, 5, 7, 4, 4, 5, 5, 5, 5, 6};
    const std::array<int, 63> phase2 = {3, 4, 5, 6, 8, 9, 10, 11, 7, 4, 5, 6, 8, 9, 10, 11, 5, 6, 8, 9, 10, 11, 6, 8, 9, 10, 11, 8, 9, 10, 11, 9, 10, 11, 10, 11, 11, 7, 4, 6, 8, 10, 11, 5, 9, 6, 8, 10, 11, 9, 9, 10, 11, 7, 7, 9, 5, 9, 6, 8, 10, 11, 9};
    const std::array<int, 63> phase3 = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3};

    int prn_idx = prn - 1;
    if (prn_idx < 0 || prn_idx > 62) return;

    std::bitset<code_length> G1{};
    std::bitset<code_length> G2{};
    std::bitset<11> G1_reg(std::string("01010101010"));
    std::bitset<11> G2_reg(std::string("01010101010"));

    for (int i = 0; i < code_length; i++)
        {
            G1[i] = G1_reg[0];
            G2[i] = G2_reg[-(phase1[prn_idx] - 11)] ^ G2_reg[-(phase2[prn_idx] - 11)]
                     ^ (phase3[prn_idx] ? G2_reg[-(phase3[prn_idx] - 11)] : 0);

            bool fb1 = G1_reg[0] ^ G1_reg[1] ^ G1_reg[2] ^ G1_reg[3] ^ G1_reg[4] ^ G1_reg[10];
            bool fb2 = G2_reg[0] ^ G2_reg[2] ^ G2_reg[3] ^ G2_reg[6] ^ G2_reg[7] ^ G2_reg[8] ^ G2_reg[9] ^ G2_reg[10];

            for (int j = 0; j < 10; j++)
                {
                    G1_reg[j] = G1_reg[j + 1];
                    G2_reg[j] = G2_reg[j + 1];
                }
            G1_reg[10] = fb1;
            G2_reg[10] = fb2;
        }

    uint32_t delay = code_length;
    delay %= code_length;

    for (int i = 0; i < code_length; i++)
        {
            dest[i] = (G1[i] ^ G2[delay]) ? 1 : -1;
            delay = (delay + 1) % code_length;
        }
}

int beidou_b1i_code_gen_sampled(std::complex<float>* dest, int prn, double sampling_freq)
{
    constexpr int code_length = BEIDOU_B1I_CODE_LENGTH_CHIPS;
    int code_int[code_length];
    beidou_b1i_code_gen(code_int, prn);

    int samples_per_code = static_cast<int>(std::round(sampling_freq * BEIDOU_B1I_CODE_PERIOD_S));
    double ts = 1.0 / sampling_freq;
    double tc = 1.0 / BEIDOU_B1I_CODE_RATE_CPS;

    for (int i = 0; i < samples_per_code; i++)
        {
            int chip_idx = static_cast<int>(std::floor(ts * i / tc)) % code_length;
            dest[i] = std::complex<float>(static_cast<float>(code_int[chip_idx]), 0.0f);
        }
    return samples_per_code;
}
