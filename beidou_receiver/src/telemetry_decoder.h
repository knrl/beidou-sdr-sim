#ifndef TELEMETRY_DECODER_H
#define TELEMETRY_DECODER_H

#include "tracking.h"
#include <cstdint>
#include <map>
#include <vector>

// Simplified BeiDou ephemeris
struct BeidouEphemeris
{
    bool valid = false;
    int prn = 0;
    int week = 0;
    double toc = 0.0;   // clock correction time
    double toe = 0.0;   // ephemeris reference time
    double af0 = 0.0;   // clock bias [s]
    double af1 = 0.0;   // clock drift [s/s]
    double af2 = 0.0;   // clock drift rate [s/s^2]
    double sqrtA = 0.0; // sqrt of semi-major axis [m^0.5]
    double e = 0.0;     // eccentricity
    double i0 = 0.0;    // inclination [rad]
    double omega0 = 0.0;// right ascension [rad]
    double omega = 0.0; // argument of perigee [rad]
    double M0 = 0.0;    // mean anomaly [rad]
    double dn = 0.0;    // mean motion correction [rad/s]
    double idot = 0.0;  // inclination rate [rad/s]
    double omega_dot = 0.0; // rate of right ascension [rad/s]
    double cuc = 0.0, cus = 0.0;  // corrections to argument of latitude
    double crc = 0.0, crs = 0.0;  // corrections to orbital radius
    double cic = 0.0, cis = 0.0;  // corrections to inclination
    double tgd1 = 0.0;  // group delay [s]
};

class TelemetryDecoder
{
public:
    explicit TelemetryDecoder(int prn);

    // Feed one symbol (one code period of prompt I data)
    // Returns true when a subframe is successfully decoded
    bool decode(const TrackingResult& trk, double& tow_ms);

    // Get latest ephemeris for this PRN
    const BeidouEphemeris& ephemeris() const { return ephemeris_; }
    bool has_ephemeris() const { return ephemeris_.valid; }

    // Last decoded TOW
    double last_tow_ms() const { return last_tow_ms_; }
    bool has_tow() const { return tow_valid_; }

    // D1 vs D2 (GEO PRN 1-5 use D2 at 500 bps, others use D1 at 50 bps)
    bool is_geo() const { return is_geo_; }
    int symbols_per_bit() const { return is_geo_ ? D2_SYMBOLS_PER_BIT : D1_SYMBOLS_PER_BIT; }

    // Reset symbol buffer and counters (call when NH sync is achieved)
    void reset();

private:
    int prn_;
    bool is_geo_;

    // Symbol buffer (demodulated navigation bits)
    std::vector<float> symbol_buffer_;
    int symbol_count_;

    // Preamble detection
    static constexpr int PREAMBLE_LENGTH = 11;
    static constexpr int D1_SUBFRAME_SYMBOLS = 300;    // D1: 300 bits per subframe
    static constexpr int D2_SUBFRAME_SYMBOLS = 300;    // D2: also 300 bits per subframe
    static constexpr int SUBFRAME_SYMBOLS = 300;
    static constexpr int D1_SYMBOLS_PER_BIT = 20;      // D1: 20 ms per bit (NH code)
    static constexpr int D2_SYMBOLS_PER_BIT = 2;       // D2: 2 ms per bit (no NH code)
    int preamble_pattern_[PREAMBLE_LENGTH];

    // State machine
    enum State { SEARCHING, CONFIRMING, LOCKED };
    State state_;
    int symbols_since_preamble_;
    int preamble_polarity_;  // +1 or -1 for phase ambiguity

    // Navigation data
    BeidouEphemeris ephemeris_;
    double last_tow_ms_;
    bool tow_valid_;
    int subframe_count_;

    bool check_preamble(int offset, int& polarity);
    bool decode_subframe(const float* symbols, int polarity);
    double extract_bits_signed(const float* symbols, int start, int nbits, int polarity);
    uint32_t extract_bits_unsigned(const float* symbols, int start, int nbits, int polarity);

    // BCH(15,11,1) decoding (from gnss-sdr)
    static void decode_bch15_11_01(const int32_t* bits, int32_t* decbits);
    void decode_word(int word_counter, const float* enc_word_symbols, int32_t* dec_word_symbols, int polarity);
};

#endif  // TELEMETRY_DECODER_H
