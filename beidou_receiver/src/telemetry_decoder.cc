#include "telemetry_decoder.h"
#include <array>
#include <cmath>
#include <cstring>
#include <iostream>

// BeiDou DNAV preamble: "11100010010" (11 bits)
static const int BEIDOU_PREAMBLE[] = {1, 1, 1, 0, 0, 0, 1, 0, 0, 1, 0};

TelemetryDecoder::TelemetryDecoder(int prn)
    : prn_(prn),
      is_geo_(prn >= 1 && prn <= 5),
      symbol_count_(0),
      state_(SEARCHING),
      symbols_since_preamble_(0),
      preamble_polarity_(1),
      last_tow_ms_(0.0),
      tow_valid_(false),
      subframe_count_(0)
{
    // Buffer holds navigation bits (one bit per symbol, after accumulation)
    // Need at least 2 subframes worth (2 * 300 = 600 bits) for preamble search
    symbol_buffer_.resize(SUBFRAME_SYMBOLS * 2, 0.0f);
    std::memcpy(preamble_pattern_, BEIDOU_PREAMBLE, sizeof(BEIDOU_PREAMBLE));
}

void TelemetryDecoder::reset()
{
    std::fill(symbol_buffer_.begin(), symbol_buffer_.end(), 0.0f);
    symbol_count_ = 0;
    state_ = SEARCHING;
    symbols_since_preamble_ = 0;
    tow_valid_ = false;
}

bool TelemetryDecoder::check_preamble(int offset, int& polarity)
{
    if (offset + PREAMBLE_LENGTH > static_cast<int>(symbol_buffer_.size())) return false;
    if (offset < 0) return false;

    float corr = 0.0f;
    for (int i = 0; i < PREAMBLE_LENGTH; i++)
        {
            float expected = preamble_pattern_[i] ? 1.0f : -1.0f;
            corr += (symbol_buffer_[offset + i] > 0 ? 1.0f : -1.0f) * expected;
        }

    // Debug: print correlation during confirmation
    if (state_ == CONFIRMING && symbols_since_preamble_ >= SUBFRAME_SYMBOLS)
        {
            std::cout << "  PRN " << prn_ << " confirm corr=" << corr << "/11 at offset " << offset
                      << " bits:";
            for (int i = 0; i < PREAMBLE_LENGTH; i++)
                std::cout << ((symbol_buffer_[offset + i] > 0) ? "1" : "0");
            std::cout << " expected:11100010010";
            // Also scan the whole buffer for preamble
            std::cout << " | scanning: ";
            for (int s = 0; s < static_cast<int>(symbol_buffer_.size()) - PREAMBLE_LENGTH; s++)
                {
                    float sc = 0;
                    for (int i = 0; i < PREAMBLE_LENGTH; i++)
                        {
                            float exp = preamble_pattern_[i] ? 1.0f : -1.0f;
                            sc += (symbol_buffer_[s + i] > 0 ? 1.0f : -1.0f) * exp;
                        }
                    if (std::fabs(sc) >= PREAMBLE_LENGTH)
                        std::cout << "PRE@" << s << "(pol=" << (sc > 0 ? "+1" : "-1") << ") ";
                }
            std::cout << "\n";
        }

    if (corr >= PREAMBLE_LENGTH)  // all 11 bits match
        {
            polarity = 1;
            return true;
        }
    if (corr <= -PREAMBLE_LENGTH)  // inverted
        {
            polarity = -1;
            return true;
        }
    return false;
}

// BCH(15,11,1) decoder with single-bit error correction
// Uses shift-register syndrome computation (from gnss-sdr)
void TelemetryDecoder::decode_bch15_11_01(const int32_t* bits, int32_t* decbits)
{
    int32_t bit;
    int32_t err;
    int32_t reg[4] = {-1, -1, -1, -1};
    // Error position lookup table for syndrome-based correction
    static const int32_t errind[15] = {14, 13, 10, 12, 6, 9, 4, 11, 0, 5, 7, 8, 1, 3, 2};

    for (int i = 0; i < 15; i++)
        {
            decbits[i] = bits[i];
        }

    // Compute syndrome via LFSR
    for (int i = 0; i < 15; i++)
        {
            bit = reg[3];
            reg[3] = reg[2];
            reg[2] = reg[1];
            reg[1] = reg[0];
            reg[0] = bits[i] * bit;
            reg[1] *= bit;
        }

    // Convert from {-1,+1} to {0,1} domain
    for (int i = 0; i < 4; i++)
        {
            reg[i] = (reg[i] + 1) / 2;
        }

    err = reg[0] + reg[1] * 2 + reg[2] * 4 + reg[3] * 8;

    // If syndrome is non-zero, correct the single-bit error
    if (err > 0 && err < 16)
        {
            decbits[errind[err - 1]] *= -1;
        }
}

// Decode one word (30 symbols) with de-interleaving and BCH decoding
// Word 1: no BCH coding (preamble + SOW), direct hard-slicing
// Words 2-10: de-interleave into two 15-bit BCH(15,11,1) codewords, decode each
void TelemetryDecoder::decode_word(int word_counter, const float* enc_word_symbols,
                                    int32_t* dec_word_symbols, int polarity)
{
    if (word_counter == 1)
        {
            // Word 1: no interleaving/BCH, just hard-slice with polarity
            for (int j = 0; j < 30; j++)
                {
                    dec_word_symbols[j] = (enc_word_symbols[j] * polarity > 0) ? 1 : -1;
                }
        }
    else
        {
            // Words 2-10: de-interleave and BCH decode
            int32_t bitsbch[30];
            int32_t first_branch[15];
            int32_t second_branch[15];

            // De-interleave: 30 symbols arranged as 15x2 matrix (column-major read)
            // Even indices (0,2,4,...) -> first branch
            // Odd indices (1,3,5,...) -> second branch
            for (int r = 0; r < 2; r++)
                {
                    for (int c = 0; c < 15; c++)
                        {
                            bitsbch[r * 15 + c] = (enc_word_symbols[c * 2 + r] * polarity > 0) ? 1 : -1;
                        }
                }

            // BCH decode each 15-bit branch
            decode_bch15_11_01(&bitsbch[0], first_branch);
            decode_bch15_11_01(&bitsbch[15], second_branch);

            // Re-multiplex in gnss-sdr order: [data1(11)][data2(11)][parity1(4)][parity2(4)]
            // This matches the bit positions used for extraction (e.g., SOW at bit 31)
            for (int j = 0; j < 11; j++)
                {
                    dec_word_symbols[j] = first_branch[j];
                    dec_word_symbols[j + 11] = second_branch[j];
                }
            for (int j = 0; j < 4; j++)
                {
                    dec_word_symbols[j + 22] = first_branch[11 + j];
                    dec_word_symbols[j + 26] = second_branch[11 + j];
                }
        }
}

uint32_t TelemetryDecoder::extract_bits_unsigned(const float* symbols, int start, int nbits, int polarity)
{
    uint32_t val = 0;
    for (int i = 0; i < nbits; i++)
        {
            val <<= 1;
            // start is 1-indexed (per BeiDou DNAV ICD convention)
            float sym = symbols[start - 1 + i] * polarity;
            if (sym > 0) val |= 1;
        }
    return val;
}

double TelemetryDecoder::extract_bits_signed(const float* symbols, int start, int nbits, int polarity)
{
    uint32_t raw = extract_bits_unsigned(symbols, start, nbits, polarity);
    if (raw & (1u << (nbits - 1)))
        {
            return static_cast<double>(static_cast<int32_t>(raw | (~0u << nbits)));
        }
    return static_cast<double>(raw);
}

bool TelemetryDecoder::decode_subframe(const float* symbols, int polarity)
{
    // Decode all 10 words (30 bits each) with BCH error correction
    int32_t decoded_words[10][30];
    for (int w = 0; w < 10; w++)
        {
            decode_word(w + 1, &symbols[w * 30], decoded_words[w], polarity);
        }

    // Flatten decoded words into a single array for bit extraction
    // Convert from {-1,+1} to float for extract_bits compatibility
    float decoded_symbols[300];
    for (int w = 0; w < 10; w++)
        {
            for (int b = 0; b < 30; b++)
                {
                    decoded_symbols[w * 30 + b] = static_cast<float>(decoded_words[w][b]);
                }
        }

    // BeiDou D1 NAV message structure (1-indexed bit positions within word 1):
    // PRE:   bits 1-11  (preamble)
    // RevD:  bit  12    (reserved)
    // FraID: bits 16-18 (subframe ID)
    // SOW:   bits 19-26 (MSB, 8 bits) + bits 31-42 (LSB, 12 bits) = 20 bits total
    // Note: bits 27-30 are parity (BCH), bits 31-42 are in word 2

    // Extract from decoded (BCH-corrected) data
    // Word 1 has no BCH, so polarity=1 since we already applied polarity in decode_word
    uint32_t pre = extract_bits_unsigned(decoded_symbols, 1, 11, 1);

    // Verify preamble value: 11100010010 = 0x712
    if (pre != 0x712)
        {
            return false;
        }

    uint32_t fraid = extract_bits_unsigned(decoded_symbols, 16, 3, 1);

    // SOW spans word 1 and word 2:
    // Word 1 bits 19-26: SOW MSB (8 bits)
    // Word 2 bits 1-12:  SOW LSB (12 bits) — after BCH decode, these are data bits
    uint32_t sow_msb = extract_bits_unsigned(decoded_symbols, 19, 8, 1);
    uint32_t sow_lsb = extract_bits_unsigned(decoded_symbols, 31, 12, 1);
    uint32_t sow = (sow_msb << 12) | sow_lsb;

    if (sow > 604800)
        {
            return false;
        }

    // SOW is the time at the START of the subframe (when preamble begins)
    last_tow_ms_ = static_cast<double>(sow) * 1000.0;
    tow_valid_ = true;
    subframe_count_++;

    std::cout << "  PRN " << prn_ << " DNAV"
              << (is_geo_ ? "(D2)" : "(D1)")
              << ": SOW=" << sow
              << " (" << sow / 3600 << "h " << (sow % 3600) / 60 << "m " << sow % 60 << "s)"
              << " subframe=" << fraid << "\n";

    return true;
}

bool TelemetryDecoder::decode(const TrackingResult& trk, double& tow_ms)
{
    // Input: one navigation bit (accumulated over symbols_per_bit tracking epochs in main.cc)
    // The symbol_buffer_ stores navigation bits

    // Shift buffer left by 1 bit
    for (size_t i = 0; i < symbol_buffer_.size() - 1; i++)
        {
            symbol_buffer_[i] = symbol_buffer_[i + 1];
        }
    symbol_buffer_.back() = static_cast<float>(trk.prompt_I);
    symbol_count_++;

    if (symbol_count_ >= SUBFRAME_SYMBOLS)
    {
    switch (state_)
        {
        case SEARCHING:
            {
                // Search for preamble at the end of the buffer (newest bits)
                int pol;
                int search_start = static_cast<int>(symbol_buffer_.size()) - SUBFRAME_SYMBOLS;
                if (check_preamble(search_start, pol))
                    {
                        preamble_polarity_ = pol;
                        symbols_since_preamble_ = 0;
                        state_ = CONFIRMING;
                        std::cout << "  PRN " << prn_ << " preamble found (pol=" << pol
                                  << "), confirming...\n";
                    }
                break;
            }
        case CONFIRMING:
            {
                symbols_since_preamble_++;
                if (symbols_since_preamble_ == SUBFRAME_SYMBOLS)
                    {
                        // Check if next preamble is at the start of the new subframe
                        // After 300 new bits, the buffer layout is:
                        // [0..299] = previous subframe, [300..599] = current subframe
                        // New preamble should be at position 300
                        int pol;
                        int pos = static_cast<int>(symbol_buffer_.size()) - SUBFRAME_SYMBOLS;
                        if (check_preamble(pos, pol) && pol == preamble_polarity_)
                            {
                                state_ = LOCKED;
                                int sf_start = static_cast<int>(symbol_buffer_.size()) - SUBFRAME_SYMBOLS;
                                std::cout << "  PRN " << prn_ << " preamble confirmed, decoding subframe\n";
                                decode_subframe(&symbol_buffer_[sf_start], preamble_polarity_);
                                symbols_since_preamble_ = 0;
                            }
                        else
                            {
                                std::cout << "  PRN " << prn_ << " preamble confirmation failed\n";
                                state_ = SEARCHING;
                            }
                    }
                break;
            }
        case LOCKED:
            {
                symbols_since_preamble_++;
                if (symbols_since_preamble_ == SUBFRAME_SYMBOLS)
                    {
                        int sf_start = static_cast<int>(symbol_buffer_.size()) - SUBFRAME_SYMBOLS;
                        if (!decode_subframe(&symbol_buffer_[sf_start], preamble_polarity_))
                            {
                                // Lost lock
                                state_ = SEARCHING;
                            }
                        symbols_since_preamble_ = 0;
                    }
                break;
            }
        }
    }  // end if symbol_count_ >= SUBFRAME_SYMBOLS

    // Debug: dump 320 bits after enough data (should span preamble + subframe)
    if (symbol_count_ == 350 && !tow_valid_)
        {
            std::cout << "  PRN " << prn_ << " bits 0-319: ";
            int start = static_cast<int>(symbol_buffer_.size()) - 350;
            for (int i = 0; i < 320; i++)
                {
                    if (i % 30 == 0 && i > 0) std::cout << "|";
                    std::cout << ((symbol_buffer_[start + i] > 0) ? "1" : "0");
                }
            std::cout << "\n  Preamble pattern: 11100010010\n";
            // Scan for preamble in this section
            for (int s = start; s < start + 320 - PREAMBLE_LENGTH; s++)
                {
                    float c = 0;
                    for (int i = 0; i < PREAMBLE_LENGTH; i++)
                        {
                            float exp = preamble_pattern_[i] ? 1.0f : -1.0f;
                            c += (symbol_buffer_[s + i] > 0 ? 1.0f : -1.0f) * exp;
                        }
                    if (std::fabs(c) >= PREAMBLE_LENGTH)
                        std::cout << "  Found preamble at bit " << (s - start) << " (corr=" << c << ")\n";
                }
        }

    if (tow_valid_)
        {
            // Advance TOW by one bit period each call
            // D1: 20 ms per bit, D2: 2 ms per bit
            double bit_period_ms = is_geo_ ? 2.0 : 20.0;
            last_tow_ms_ += bit_period_ms;
            tow_ms = last_tow_ms_;
            return true;
        }
    return false;
}
