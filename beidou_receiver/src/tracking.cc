#include "tracking.h"
#include "beidou_b1i_code.h"
#include <cmath>
#include <cstring>
#include <iostream>

Tracking::Tracking(int prn, double initial_doppler_hz, double initial_code_delay_samples,
                   double sampling_freq)
    : prn_(prn),
      sampling_freq_(sampling_freq),
      is_geo_(prn >= 1 && prn <= 5),
      carrier_doppler_hz_(initial_doppler_hz),
      carrier_doppler_hz_old_(initial_doppler_hz),
      carrier_phase_rads_(0.0),
      code_freq_chips_(BEIDOU_B1I_CODE_RATE_CPS),
      code_phase_chips_(0.0),
      early_(0, 0), prompt_(0, 0), late_(0, 0),
      pll_w_(0.0), pll_x_(0.0),
      dll_w_(0.0),
      pll_bw_hz_(50.0),   // Start wide for pull-in, narrow after NH lock
      dll_bw_hz_(2.5),
      early_late_spacing_chips_(0.5),
      cn0_idx_(0), cn0_count_(0),
      total_samples_(0),
      secondary_code_idx_(0),
      secondary_locked_(false),
      phase_inverted_(false),
      secondary_buf_idx_(0),
      secondary_buf_count_(0)
{
    samples_per_code_ = static_cast<int>(std::round(sampling_freq_ / BEIDOU_B1I_CODE_RATE_CPS * BEIDOU_B1I_CODE_LENGTH_CHIPS));

    // Skip ahead to the code delay found by acquisition
    total_samples_ = static_cast<uint64_t>(initial_code_delay_samples);

    // Generate local code
    local_code_.resize(BEIDOU_B1I_CODE_LENGTH_CHIPS);
    beidou_b1i_code_gen(local_code_.data(), prn);

    std::memset(prompt_mag_buffer_, 0, sizeof(prompt_mag_buffer_));
    std::memset(secondary_prompt_buf_, 0, sizeof(secondary_prompt_buf_));

    // GEO satellites (D2) don't use NH code, so consider them "already locked"
    if (is_geo_)
        {
            secondary_locked_ = true;
        }

    // Apply carrier aiding: adjust code frequency based on Doppler
    code_freq_chips_ = BEIDOU_B1I_CODE_RATE_CPS
        + carrier_doppler_hz_ * BEIDOU_B1I_CODE_RATE_CPS / BEIDOU_B1I_FREQ_HZ;
}

Tracking::~Tracking() = default;

int Tracking::samples_needed() const
{
    return static_cast<int>(std::round(sampling_freq_ / code_freq_chips_ * BEIDOU_B1I_CODE_LENGTH_CHIPS));
}

void Tracking::correlate(const std::complex<float>* samples, int num_samples)
{
    early_ = std::complex<float>(0, 0);
    prompt_ = std::complex<float>(0, 0);
    late_ = std::complex<float>(0, 0);

    double code_chips_per_sample = code_freq_chips_ / sampling_freq_;
    double carrier_rad_per_sample = 2.0 * M_PI * carrier_doppler_hz_ / sampling_freq_;

    double code_phase = code_phase_chips_;
    double carrier_phase = carrier_phase_rads_;

    for (int i = 0; i < num_samples; i++)
        {
            // Generate local carrier and wipe off
            float cos_val = static_cast<float>(std::cos(carrier_phase));
            float sin_val = static_cast<float>(std::sin(carrier_phase));
            std::complex<float> carrier_wiped = samples[i] * std::complex<float>(cos_val, -sin_val);

            // Get code chip indices for Early, Prompt, Late
            double prompt_chip = std::fmod(code_phase, static_cast<double>(BEIDOU_B1I_CODE_LENGTH_CHIPS));
            if (prompt_chip < 0) prompt_chip += BEIDOU_B1I_CODE_LENGTH_CHIPS;

            double early_chip = std::fmod(code_phase + early_late_spacing_chips_, static_cast<double>(BEIDOU_B1I_CODE_LENGTH_CHIPS));
            if (early_chip < 0) early_chip += BEIDOU_B1I_CODE_LENGTH_CHIPS;

            double late_chip = std::fmod(code_phase - early_late_spacing_chips_ + BEIDOU_B1I_CODE_LENGTH_CHIPS, static_cast<double>(BEIDOU_B1I_CODE_LENGTH_CHIPS));

            int p_idx = static_cast<int>(prompt_chip) % BEIDOU_B1I_CODE_LENGTH_CHIPS;
            int e_idx = static_cast<int>(early_chip) % BEIDOU_B1I_CODE_LENGTH_CHIPS;
            int l_idx = static_cast<int>(late_chip) % BEIDOU_B1I_CODE_LENGTH_CHIPS;

            float p_code = static_cast<float>(local_code_[p_idx]);
            float e_code = static_cast<float>(local_code_[e_idx]);
            float l_code = static_cast<float>(local_code_[l_idx]);

            early_ += carrier_wiped * e_code;
            prompt_ += carrier_wiped * p_code;
            late_ += carrier_wiped * l_code;

            // Advance NCOs
            carrier_phase += carrier_rad_per_sample;
            code_phase += code_chips_per_sample;

            // Wrap code phase
            if (code_phase >= BEIDOU_B1I_CODE_LENGTH_CHIPS)
                code_phase -= BEIDOU_B1I_CODE_LENGTH_CHIPS;
        }

    // Wrap carrier phase to [-pi, pi]
    carrier_phase = std::fmod(carrier_phase, 2.0 * M_PI);
    if (carrier_phase > M_PI) carrier_phase -= 2.0 * M_PI;
    if (carrier_phase < -M_PI) carrier_phase += 2.0 * M_PI;

    carrier_phase_rads_ = carrier_phase;
    code_phase_chips_ = code_phase;
}

void Tracking::update_loops()
{
    // --- PLL (Costas loop discriminator: atan(Q/I)) ---
    double pll_error_rad;
    if (std::fabs(prompt_.real()) > 1e-10)
        {
            pll_error_rad = std::atan(prompt_.imag() / prompt_.real());
        }
    else
        {
            pll_error_rad = (prompt_.imag() > 0) ? M_PI / 2.0 : -M_PI / 2.0;
        }

    // 2nd order PLL loop filter
    // Filter output = integrator + proportional
    // NCO frequency = previous_freq + delta(filter_output)
    double T = BEIDOU_B1I_CODE_PERIOD_S;
    double pll_w_n = pll_bw_hz_ / 0.53;
    double zeta = 1.0 / std::sqrt(2.0);

    double old_pll_x = pll_x_;
    double delta_pll_w = T * (pll_w_n * pll_w_n) * pll_error_rad;
    pll_w_ += delta_pll_w;
    pll_x_ = pll_error_rad * 2.0 * zeta * pll_w_n;

    // Only add the CHANGE in loop filter output (not the total)
    double carrier_freq_correction = (delta_pll_w + (pll_x_ - old_pll_x)) / (2.0 * M_PI);
    carrier_doppler_hz_old_ = carrier_doppler_hz_;
    carrier_doppler_hz_ = carrier_doppler_hz_ + carrier_freq_correction;

    // Clamp carrier Doppler to reasonable range
    double max_freq = 10000.0;
    if (carrier_doppler_hz_ > max_freq) carrier_doppler_hz_ = max_freq;
    if (carrier_doppler_hz_ < -max_freq) carrier_doppler_hz_ = -max_freq;

    // --- DLL (Early-Minus-Late normalized discriminator) ---
    double e_mag = std::abs(early_);
    double l_mag = std::abs(late_);
    double dll_error_chips = 0.0;
    if (e_mag + l_mag > 0.0)
        {
            dll_error_chips = 0.5 * (e_mag - l_mag) / (e_mag + l_mag);
        }

    double dll_w_n = dll_bw_hz_ / 0.25;
    double code_correction = dll_w_n * dll_error_chips;

    code_freq_chips_ = BEIDOU_B1I_CODE_RATE_CPS
        + carrier_doppler_hz_ * BEIDOU_B1I_CODE_RATE_CPS / BEIDOU_B1I_FREQ_HZ
        + code_correction;
}

double Tracking::cn0_estimate()
{
    double mag = std::abs(prompt_);
    prompt_mag_buffer_[cn0_idx_] = mag;
    cn0_idx_ = (cn0_idx_ + 1) % CN0_WINDOW;
    if (cn0_count_ < CN0_WINDOW) cn0_count_++;

    if (cn0_count_ < 5) return 0.0;

    double sum = 0.0, sum_sq = 0.0;
    for (int i = 0; i < cn0_count_; i++)
        {
            sum += prompt_mag_buffer_[i];
            sum_sq += prompt_mag_buffer_[i] * prompt_mag_buffer_[i];
        }
    double M2 = sum / cn0_count_;
    double M4 = sum_sq / cn0_count_;

    if (M2 <= 0.0) return 0.0;

    double snr = (M2 * M2) / std::fabs(M4 - M2 * M2);
    if (snr <= 0.0) return 0.0;

    double T_coh = BEIDOU_B1I_CODE_PERIOD_S;
    double cn0 = 10.0 * std::log10(snr / T_coh);
    return cn0;
}

// NH secondary code synchronization (adapted from gnss-sdr acquire_secondary())
// Correlates the 20-bit NH code against accumulated prompt values.
// Returns true when perfect correlation is found.
bool Tracking::acquire_secondary()
{
    if (secondary_buf_count_ < BEIDOU_B1I_SECONDARY_CODE_LENGTH) return false;

    // Try correlation at current buffer position
    int corr_value = 0;
    int start = (secondary_buf_idx_ - BEIDOU_B1I_SECONDARY_CODE_LENGTH + SECONDARY_BUF_SIZE) % SECONDARY_BUF_SIZE;

    for (int i = 0; i < BEIDOU_B1I_SECONDARY_CODE_LENGTH; i++)
        {
            int idx = (start + i) % SECONDARY_BUF_SIZE;
            int symbol_sign = (secondary_prompt_buf_[idx] > 0) ? 1 : -1;
            int code_sign = (BEIDOU_B1I_SECONDARY_CODE[i] == 0) ? -1 : 1;
            corr_value += symbol_sign * code_sign;
        }

    if (std::abs(corr_value) == BEIDOU_B1I_SECONDARY_CODE_LENGTH)
        {
            phase_inverted_ = (corr_value < 0);
            secondary_code_idx_ = 0;
            return true;
        }

    return false;
}

bool Tracking::process(const std::complex<float>* samples, size_t num_samples, TrackingResult& result)
{
    int needed = samples_needed();
    if (static_cast<int>(num_samples) < needed) return false;

    // Correlate
    correlate(samples, needed);

    if (!is_geo_)
        {
            if (secondary_locked_)
                {
                    // NH code wipe-off: undo the secondary code modulation
                    // NH code 0 → simulator multiplies by -1 (phase flip)
                    // NH code 1 → simulator multiplies by +1 (no flip)
                    // So invert when NH code is 0 to undo the flip
                    if (BEIDOU_B1I_SECONDARY_CODE[secondary_code_idx_] == 0)
                        {
                            prompt_ = -prompt_;
                            early_ = -early_;
                            late_ = -late_;
                        }
                    // Correct for 180-degree phase lock
                    if (phase_inverted_)
                        {
                            prompt_ = -prompt_;
                            early_ = -early_;
                            late_ = -late_;
                        }
                    secondary_code_idx_ = (secondary_code_idx_ + 1) % BEIDOU_B1I_SECONDARY_CODE_LENGTH;
                }
            else
                {
                    // Accumulate prompt values for NH synchronization
                    secondary_prompt_buf_[secondary_buf_idx_] = prompt_.real();
                    secondary_buf_idx_ = (secondary_buf_idx_ + 1) % SECONDARY_BUF_SIZE;
                    if (secondary_buf_count_ < SECONDARY_BUF_SIZE) secondary_buf_count_++;

                    if (acquire_secondary())
                        {
                            secondary_locked_ = true;
                            std::cout << "  PRN " << prn_ << " NH code synchronized"
                                      << (phase_inverted_ ? " (inverted)" : "") << "\n";
                        }
                }
        }

    // Update loop filters
    update_loops();

    // Update sample counter
    total_samples_ += needed;

    // Fill result
    result.valid = true;
    result.prn = prn_;
    result.prompt_I = prompt_.real();
    result.prompt_Q = prompt_.imag();
    result.carrier_doppler_hz = carrier_doppler_hz_;
    result.carrier_phase_rads = carrier_phase_rads_;
    result.code_phase_samples = code_phase_chips_ / BEIDOU_B1I_CODE_RATE_CPS * sampling_freq_;
    result.sample_counter = total_samples_;
    result.correlation_length_ms = 1;
    result.cn0_dB_hz = cn0_estimate();

    return true;
}
