#include "acquisition.h"
#include "beidou_b1i_code.h"
#include "file_reader.h"
#include "observables.h"
#include "pvt_solver.h"
#include "telemetry_decoder.h"
#include "tracking.h"
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

static void usage(const char* prog)
{
    std::cerr << "Usage: " << prog << " <file> <sampling_freq_hz> [max_prn] [only_prn]\n";
    std::cerr << "  file:             Binary file with interleaved int16 I/Q samples\n";
    std::cerr << "  sampling_freq_hz: Sampling frequency in Hz (e.g. 5000000)\n";
    std::cerr << "  max_prn:          Max PRN to search (default 37)\n";
    std::cerr << "  only_prn:         Only track this specific PRN (default: all acquired)\n";
}

struct Channel
{
    std::unique_ptr<Tracking> tracker;
    TelemetryDecoder decoder;
    int prn;
    int symbol_count;
    double accumulated_prompt_I;
    double last_cn0;
    bool was_nh_locked;  // track NH lock transitions

    Channel(int p, std::unique_ptr<Tracking> t)
        : tracker(std::move(t)), decoder(p), prn(p), symbol_count(0),
          accumulated_prompt_I(0.0), last_cn0(0.0), was_nh_locked(false) {}
};

int main(int argc, char** argv)
{
    if (argc < 3)
        {
            usage(argv[0]);
            return 1;
        }

    std::string filename = argv[1];
    double sampling_freq = std::atof(argv[2]);
    int max_prn = (argc > 3) ? std::atoi(argv[3]) : 37;
    int only_prn = (argc > 4) ? std::atoi(argv[4]) : 0;  // 0 = track all

    if (sampling_freq <= 0)
        {
            std::cerr << "Error: invalid sampling frequency\n";
            return 1;
        }

    std::cout << "=== Simple BeiDou B1I Receiver ===\n";
    std::cout << "File: " << filename << "\n";
    std::cout << "Sampling freq: " << sampling_freq / 1e6 << " MHz\n";
    std::cout << "Searching PRN 1-" << max_prn << "\n\n";

    // Open file
    FileReader reader(filename);
    if (!reader.is_open()) return 1;

    int samples_per_code = static_cast<int>(std::round(sampling_freq * BEIDOU_B1I_CODE_PERIOD_S));
    int samples_per_ms = samples_per_code;  // B1I code period = 1 ms

    // Read enough samples for acquisition (non-coherent integration over 10 ms)
    int acq_ms = 10;
    int acq_samples = samples_per_ms * acq_ms;
    std::vector<std::complex<float>> acq_buffer(acq_samples);
    size_t nread = reader.read(acq_buffer.data(), acq_samples);
    if (static_cast<int>(nread) < acq_samples)
        {
            std::cerr << "Error: file too short for acquisition\n";
            return 1;
        }

    // ========== ACQUISITION ==========
    std::cout << "--- Acquisition ---\n";
    Acquisition acq(sampling_freq, 10000.0, 250.0);  // +-10kHz Doppler, 250Hz steps

    std::vector<std::unique_ptr<Channel>> channels;

    for (int prn = 1; prn <= max_prn; prn++)
        {
            AcquisitionResult res = acq.search(acq_buffer.data(), samples_per_code, prn);
            if (res.acquired)
                {
                    std::cout << "  PRN " << prn << " ACQUIRED"
                              << " | Doppler: " << res.doppler_hz << " Hz"
                              << " | Code delay: " << res.code_delay_samples << " samples"
                              << " | Metric: " << res.peak_metric << "\n";

                    if (only_prn > 0 && prn != only_prn) continue;

                    auto tracker = std::make_unique<Tracking>(
                        prn, res.doppler_hz, res.code_delay_samples, sampling_freq);
                    channels.push_back(std::make_unique<Channel>(prn, std::move(tracker)));
                }
        }

    if (channels.empty())
        {
            std::cout << "No satellites acquired.\n";
            return 1;
        }
    std::cout << channels.size() << " satellite(s) acquired.\n\n";

    // ========== TRACKING + DECODING + PVT LOOP ==========
    std::cout << "--- Tracking & Decoding ---\n";

    Observables obs_computer;
    PvtSolver pvt_solver;
    std::map<int, BeidouEphemeris> ephemeris_store;
    int pvt_count = 0;

    // Process 1 ms chunks
    int max_ms = 120 * 1000;
    std::vector<std::complex<float>> chunk(samples_per_ms);

    for (int ms = 0; ms < max_ms; ms++)
        {
            size_t n = reader.read(chunk.data(), samples_per_ms);
            if (static_cast<int>(n) < samples_per_ms) break;

            for (auto& ch : channels)
                {
                    TrackingResult trk;
                    if (!ch->tracker->process(chunk.data(), n, trk)) continue;

                    ch->last_cn0 = trk.cn0_dB_hz;

                    // Reset bit accumulation and decoder when NH sync is first achieved
                    // to align the 20ms accumulation window with the NH code boundary
                    bool nh_locked = ch->tracker->secondary_code_locked();
                    if (nh_locked && !ch->was_nh_locked)
                        {
                            ch->symbol_count = 0;
                            ch->accumulated_prompt_I = 0.0;
                            ch->decoder.reset();
                            ch->tracker->narrow_bandwidth();
                        }
                    ch->was_nh_locked = nh_locked;

                    // Accumulate tracking results to form one navigation bit
                    // D1 (non-GEO): 20 ms per bit, D2 (GEO PRN 1-5): 2 ms per bit
                    ch->accumulated_prompt_I += trk.prompt_I;
                    ch->symbol_count++;

                    int syms_per_bit = ch->decoder.symbols_per_bit();
                    if (ch->symbol_count >= syms_per_bit)
                        {
                            TrackingResult bit_trk = trk;
                            bit_trk.prompt_I = ch->accumulated_prompt_I;
                            ch->accumulated_prompt_I = 0.0;
                            ch->symbol_count = 0;

                            double tow_ms = 0.0;
                            ch->decoder.decode(bit_trk, tow_ms);
                        }
                }

            // Every 20 ms, check if we can compute PVT
            if (ms > 0 && ms % 20 == 0)
                {
                    std::map<int, Observable> epoch_obs;
                    double max_tow_ms = 0.0;

                    for (auto& ch : channels)
                        {
                            if (ch->decoder.has_tow())
                                {
                                    Observable obs;
                                    obs.prn = ch->prn;
                                    obs.tow_ms = ch->decoder.last_tow_ms();
                                    obs.valid = true;
                                    epoch_obs[ch->prn] = obs;
                                    if (obs.tow_ms > max_tow_ms) max_tow_ms = obs.tow_ms;
                                }
                        }

                    if (epoch_obs.size() >= 4)
                        {
                            int valid = obs_computer.compute(epoch_obs, max_tow_ms);
                            if (valid >= 4)
                                {
                                    PvtResult pvt = pvt_solver.solve(epoch_obs, ephemeris_store, max_tow_ms / 1000.0);
                                    if (pvt.valid)
                                        {
                                            pvt_count++;
                                            std::printf("PVT #%d: Lat=%.7f Lon=%.7f Alt=%.1f m (%d sats)\n",
                                                pvt_count, pvt.latitude_deg, pvt.longitude_deg,
                                                pvt.altitude_m, pvt.num_sats);
                                        }
                                }
                        }
                }

            // Print status every second
            if (ms > 0 && ms % 1000 == 0)
                {
                    double elapsed_s = ms / 1000.0;
                    std::printf("[%.0fs]", elapsed_s);
                    for (auto& ch : channels)
                        {
                            if (ch->decoder.has_tow())
                                std::printf(" PRN%d(TOW)", ch->prn);
                            else if (ch->tracker->secondary_code_locked())
                                std::printf(" PRN%d(NH)", ch->prn);
                        }
                    std::printf("\n");
                }
        }

    std::cout << "\n=== Done. " << pvt_count << " position fixes computed. ===\n";
    return 0;
}
