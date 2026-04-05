#ifndef OBSERVABLES_H
#define OBSERVABLES_H

#include "tracking.h"
#include <map>

struct Observable
{
    int prn = 0;
    double pseudorange_m = 0.0;
    double tow_ms = 0.0;
    double carrier_doppler_hz = 0.0;
    double carrier_phase_rads = 0.0;
    double cn0_dB_hz = 0.0;
    bool valid = false;
};

class Observables
{
public:
    Observables() = default;

    // Compute pseudoranges for all channels that have valid TOW
    // rx_tow_ms: receiver time-of-week in ms (latest TOW among channels)
    // Returns number of valid observables
    int compute(std::map<int, Observable>& obs, double rx_tow_ms);
};

#endif  // OBSERVABLES_H
