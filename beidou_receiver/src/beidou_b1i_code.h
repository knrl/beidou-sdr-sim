#ifndef BEIDOU_B1I_CODE_H
#define BEIDOU_B1I_CODE_H

#include <complex>
#include <cstdint>
#include <vector>

// BeiDou B1I signal constants
constexpr double BEIDOU_B1I_FREQ_HZ = 1.561098e9;        // Carrier frequency [Hz]
constexpr double BEIDOU_B1I_CODE_RATE_CPS = 2.046e6;     // Code rate [chips/s]
constexpr int BEIDOU_B1I_CODE_LENGTH_CHIPS = 2046;        // Code length [chips]
constexpr double BEIDOU_B1I_CODE_PERIOD_S = 0.001;       // Code period [s]
constexpr int BEIDOU_B1I_SECONDARY_CODE_LENGTH = 20;
constexpr int BEIDOU_B1I_TELEMETRY_SYMBOLS_PER_BIT = 20;
constexpr int BEIDOU_B1I_TELEMETRY_RATE_BITS_SECOND = 50;

// Secondary code (NH code)
constexpr int BEIDOU_B1I_SECONDARY_CODE[20] = {0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 1, 0, 1, 0, 0, 1, 1, 1, 0};

// Generate B1I code for given PRN (1-63), output as +1/-1 integers
void beidou_b1i_code_gen(int* dest, int prn);

// Generate B1I code sampled at given sampling frequency
// Returns the number of samples per code period
int beidou_b1i_code_gen_sampled(std::complex<float>* dest, int prn, double sampling_freq);

#endif  // BEIDOU_B1I_CODE_H
