#ifndef ACQUISITION_H
#define ACQUISITION_H

#include <complex>
#include <cstddef>
#include <fftw3.h>

struct AcquisitionResult
{
    bool acquired = false;
    int prn = 0;
    double doppler_hz = 0.0;
    double code_delay_samples = 0.0;
    double peak_metric = 0.0;
};

class Acquisition
{
public:
    Acquisition(double sampling_freq, double doppler_max, double doppler_step);
    ~Acquisition();

    // Search for a single PRN in the given samples
    AcquisitionResult search(const std::complex<float>* samples, size_t num_samples, int prn);

private:
    double sampling_freq_;
    double doppler_max_;
    double doppler_step_;
    int samples_per_code_;
    int fft_size_;
    float threshold_;  // detection threshold (peak/mean ratio)

    // FFTW plans and buffers
    fftwf_complex* fft_in_;
    fftwf_complex* fft_out_;
    fftwf_complex* ifft_in_;
    fftwf_complex* ifft_out_;
    fftwf_plan fft_plan_;
    fftwf_plan ifft_plan_;
};

#endif  // ACQUISITION_H
