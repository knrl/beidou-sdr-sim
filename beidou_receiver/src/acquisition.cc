#include "acquisition.h"
#include "beidou_b1i_code.h"
#include <cmath>
#include <cstring>
#include <iostream>
#include <vector>

Acquisition::Acquisition(double sampling_freq, double doppler_max, double doppler_step)
    : sampling_freq_(sampling_freq),
      doppler_max_(doppler_max),
      doppler_step_(doppler_step),
      threshold_(5.0f)  // peak-to-mean threshold
{
    samples_per_code_ = static_cast<int>(std::round(sampling_freq_ * BEIDOU_B1I_CODE_PERIOD_S));
    fft_size_ = samples_per_code_;

    fft_in_ = fftwf_alloc_complex(fft_size_);
    fft_out_ = fftwf_alloc_complex(fft_size_);
    ifft_in_ = fftwf_alloc_complex(fft_size_);
    ifft_out_ = fftwf_alloc_complex(fft_size_);

    fft_plan_ = fftwf_plan_dft_1d(fft_size_, fft_in_, fft_out_, FFTW_FORWARD, FFTW_ESTIMATE);
    ifft_plan_ = fftwf_plan_dft_1d(fft_size_, ifft_in_, ifft_out_, FFTW_BACKWARD, FFTW_ESTIMATE);
}

Acquisition::~Acquisition()
{
    fftwf_destroy_plan(fft_plan_);
    fftwf_destroy_plan(ifft_plan_);
    fftwf_free(fft_in_);
    fftwf_free(fft_out_);
    fftwf_free(ifft_in_);
    fftwf_free(ifft_out_);
}

AcquisitionResult Acquisition::search(const std::complex<float>* samples, size_t num_samples, int prn)
{
    AcquisitionResult result;
    result.prn = prn;

    if (static_cast<int>(num_samples) < samples_per_code_) return result;

    // How many code periods we can use for non-coherent integration
    int num_code_periods = static_cast<int>(num_samples) / samples_per_code_;
    if (num_code_periods < 1) num_code_periods = 1;

    // Generate local code replica sampled at sampling_freq
    std::vector<std::complex<float>> local_code(samples_per_code_);
    beidou_b1i_code_gen_sampled(local_code.data(), prn, sampling_freq_);

    // Compute FFT of local code (conjugate for correlation)
    for (int i = 0; i < fft_size_; i++)
        {
            fft_in_[i][0] = local_code[i].real();
            fft_in_[i][1] = -local_code[i].imag();  // conjugate
        }
    fftwf_execute(fft_plan_);

    // Store conjugate FFT of local code
    std::vector<float> code_fft_re(fft_size_), code_fft_im(fft_size_);
    for (int i = 0; i < fft_size_; i++)
        {
            code_fft_re[i] = fft_out_[i][0];
            code_fft_im[i] = fft_out_[i][1];
        }

    // Search across Doppler bins
    double best_peak = 0.0;
    double best_doppler = 0.0;
    int best_code_phase = 0;
    double best_mean = 1.0;

    int num_doppler_bins = static_cast<int>(2.0 * doppler_max_ / doppler_step_) + 1;

    // Non-coherent integration accumulator
    std::vector<double> mag_accum(fft_size_, 0.0);

    for (int d = 0; d < num_doppler_bins; d++)
        {
            double doppler = -doppler_max_ + d * doppler_step_;

            // Reset accumulator
            std::fill(mag_accum.begin(), mag_accum.end(), 0.0);

            // Non-coherent integration over multiple code periods
            for (int cp = 0; cp < num_code_periods; cp++)
                {
                    const std::complex<float>* cp_samples = samples + cp * samples_per_code_;

                    // Wipe off Doppler from input signal
                    for (int i = 0; i < samples_per_code_; i++)
                        {
                            double t = (cp * samples_per_code_ + i) / sampling_freq_;
                            double phase = -2.0 * M_PI * doppler * t;
                            float cos_val = static_cast<float>(std::cos(phase));
                            float sin_val = static_cast<float>(std::sin(phase));
                            std::complex<float> carrier(cos_val, sin_val);
                            std::complex<float> mixed = cp_samples[i] * carrier;
                            fft_in_[i][0] = mixed.real();
                            fft_in_[i][1] = mixed.imag();
                        }

                    // FFT of Doppler-corrected signal
                    fftwf_execute(fft_plan_);

                    // Multiply in frequency domain with conjugate of code FFT
                    for (int i = 0; i < fft_size_; i++)
                        {
                            float re = fft_out_[i][0] * code_fft_re[i] - fft_out_[i][1] * code_fft_im[i];
                            float im = fft_out_[i][0] * code_fft_im[i] + fft_out_[i][1] * code_fft_re[i];
                            ifft_in_[i][0] = re;
                            ifft_in_[i][1] = im;
                        }

                    // IFFT to get correlation
                    fftwf_execute(ifft_plan_);

                    // Non-coherent: add magnitude squared
                    for (int i = 0; i < fft_size_; i++)
                        {
                            mag_accum[i] += static_cast<double>(ifft_out_[i][0]) * ifft_out_[i][0]
                                          + static_cast<double>(ifft_out_[i][1]) * ifft_out_[i][1];
                        }
                }

            // Find peak and mean from accumulated magnitudes
            double sum = 0.0;
            double peak = 0.0;
            int peak_idx = 0;
            for (int i = 0; i < fft_size_; i++)
                {
                    sum += mag_accum[i];
                    if (mag_accum[i] > peak)
                        {
                            peak = mag_accum[i];
                            peak_idx = i;
                        }
                }
            double mean = sum / fft_size_;

            if (peak / mean > best_peak / best_mean)
                {
                    best_peak = peak;
                    best_mean = mean;
                    best_doppler = doppler;
                    best_code_phase = peak_idx;
                }
        }

    double metric = best_peak / best_mean;
    if (metric > threshold_)
        {
            result.acquired = true;
            result.doppler_hz = best_doppler;
            result.code_delay_samples = static_cast<double>(best_code_phase);
            result.peak_metric = metric;
        }

    return result;
}
