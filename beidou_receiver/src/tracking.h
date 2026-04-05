#ifndef TRACKING_H
#define TRACKING_H

#include <complex>
#include <cstdint>
#include <vector>

struct TrackingResult
{
    bool valid = false;
    double prompt_I = 0.0;
    double prompt_Q = 0.0;
    double carrier_doppler_hz = 0.0;
    double carrier_phase_rads = 0.0;
    double code_phase_samples = 0.0;
    double cn0_dB_hz = 0.0;
    uint64_t sample_counter = 0;
    int correlation_length_ms = 1;
    int prn = 0;
};

class Tracking
{
public:
    Tracking(int prn, double initial_doppler_hz, double initial_code_delay_samples,
             double sampling_freq);
    ~Tracking();

    // Process one code period worth of samples
    // Returns true and fills result when a valid prompt is produced
    bool process(const std::complex<float>* samples, size_t num_samples, TrackingResult& result);

    int prn() const { return prn_; }
    bool secondary_code_locked() const { return secondary_locked_; }
    void narrow_bandwidth() { pll_bw_hz_ = 15.0; dll_bw_hz_ = 1.5; }

    // How many samples this tracker needs for its next code period
    int samples_needed() const;

private:
    void correlate(const std::complex<float>* samples, int num_samples);
    void update_loops();
    void generate_local_code();
    double cn0_estimate();
    bool acquire_secondary();

    int prn_;
    double sampling_freq_;
    bool is_geo_;  // PRN 1-5: GEO satellite (D2, no NH code)

    // Carrier NCO state
    double carrier_doppler_hz_;
    double carrier_doppler_hz_old_;  // previous iteration for DLL aiding
    double carrier_phase_rads_;

    // Code NCO state
    double code_freq_chips_;
    double code_phase_chips_;

    // Local code replica (1 chip = 1 sample, resampled on the fly)
    std::vector<int> local_code_;

    // Correlator outputs (Early, Prompt, Late)
    std::complex<float> early_;
    std::complex<float> prompt_;
    std::complex<float> late_;

    // Loop filter state
    // PLL: 2nd order
    double pll_w_;
    double pll_x_;
    // DLL: 1st order
    double dll_w_;

    // Loop bandwidths
    double pll_bw_hz_;
    double dll_bw_hz_;
    double early_late_spacing_chips_;

    // CN0 estimation
    static constexpr int CN0_WINDOW = 20;
    double prompt_mag_buffer_[CN0_WINDOW];
    int cn0_idx_;
    int cn0_count_;

    // Sample counter
    uint64_t total_samples_;
    int samples_per_code_;

    // Secondary code (NH) synchronization
    int secondary_code_idx_;
    bool secondary_locked_;
    bool phase_inverted_;  // 180-degree PLL phase lock
    static constexpr int SECONDARY_BUF_SIZE = 40;  // 2x NH code length for search
    float secondary_prompt_buf_[SECONDARY_BUF_SIZE];
    int secondary_buf_idx_;
    int secondary_buf_count_;
};

#endif  // TRACKING_H
