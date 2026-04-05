#include "observables.h"
#include <cmath>
#include <iostream>

static constexpr double SPEED_OF_LIGHT_M_S = 299792458.0;
static constexpr double BEIDOU_WEEK_SECONDS = 604800.0;

int Observables::compute(std::map<int, Observable>& obs, double rx_tow_ms)
{
    int valid_count = 0;

    for (auto& [prn, o] : obs)
        {
            if (o.tow_ms <= 0.0)
                {
                    o.valid = false;
                    continue;
                }

            // Travel time = receiver TOW - satellite TOW
            double travel_time_ms = rx_tow_ms - o.tow_ms;

            // Handle week rollover
            if (travel_time_ms < -BEIDOU_WEEK_SECONDS * 500.0)
                {
                    travel_time_ms += BEIDOU_WEEK_SECONDS * 1000.0;
                }
            if (travel_time_ms > BEIDOU_WEEK_SECONDS * 500.0)
                {
                    travel_time_ms -= BEIDOU_WEEK_SECONDS * 1000.0;
                }

            // Sanity check: travel time should be ~60-90 ms for GNSS
            if (travel_time_ms < 0.0 || travel_time_ms > 200.0)
                {
                    o.valid = false;
                    continue;
                }

            o.pseudorange_m = travel_time_ms * 1e-3 * SPEED_OF_LIGHT_M_S;
            o.valid = true;
            valid_count++;
        }

    return valid_count;
}
