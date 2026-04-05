#ifndef PVT_SOLVER_H
#define PVT_SOLVER_H

#include "observables.h"
#include "telemetry_decoder.h"
#include <map>

struct PvtResult
{
    bool valid = false;
    double latitude_deg = 0.0;
    double longitude_deg = 0.0;
    double altitude_m = 0.0;
    double clock_bias_m = 0.0;
    int num_sats = 0;
};

class PvtSolver
{
public:
    PvtSolver() = default;

    // Solve position from pseudoranges and ephemeris
    // Requires at least 4 satellites with valid pseudoranges and ephemeris
    PvtResult solve(const std::map<int, Observable>& observables,
                    const std::map<int, BeidouEphemeris>& ephemeris,
                    double rx_tow_s);

private:
    // Compute satellite position from ephemeris at given time
    struct SatPos { double x, y, z, dt; };
    SatPos compute_sat_position(const BeidouEphemeris& eph, double t_sv);
};

#endif  // PVT_SOLVER_H
