#include "pvt_solver.h"
#include <cmath>
#include <iostream>
#include <vector>

static constexpr double SPEED_OF_LIGHT = 299792458.0;
static constexpr double GM_BDS = 3.986004418e14;     // BeiDou gravitational constant [m^3/s^2]
static constexpr double OMEGA_E_DOT = 7.2921150e-5;  // Earth rotation rate [rad/s]
static constexpr double PI = 3.14159265358979323846;

PvtSolver::SatPos PvtSolver::compute_sat_position(const BeidouEphemeris& eph, double t_sv)
{
    SatPos pos{};

    // Time from ephemeris reference epoch
    double tk = t_sv - eph.toe;
    if (tk > 302400.0) tk -= 604800.0;
    if (tk < -302400.0) tk += 604800.0;

    // Semi-major axis
    double A = eph.sqrtA * eph.sqrtA;

    // Computed mean motion
    double n0 = std::sqrt(GM_BDS / (A * A * A));
    double n = n0 + eph.dn;

    // Mean anomaly
    double Mk = eph.M0 + n * tk;

    // Eccentric anomaly (Kepler's equation, iterative)
    double Ek = Mk;
    for (int i = 0; i < 10; i++)
        {
            Ek = Mk + eph.e * std::sin(Ek);
        }

    // True anomaly
    double sinvk = std::sqrt(1.0 - eph.e * eph.e) * std::sin(Ek) / (1.0 - eph.e * std::cos(Ek));
    double cosvk = (std::cos(Ek) - eph.e) / (1.0 - eph.e * std::cos(Ek));
    double vk = std::atan2(sinvk, cosvk);

    // Argument of latitude
    double phik = vk + eph.omega;

    // Second harmonic corrections
    double duk = eph.cus * std::sin(2.0 * phik) + eph.cuc * std::cos(2.0 * phik);
    double drk = eph.crs * std::sin(2.0 * phik) + eph.crc * std::cos(2.0 * phik);
    double dik = eph.cis * std::sin(2.0 * phik) + eph.cic * std::cos(2.0 * phik);

    double uk = phik + duk;
    double rk = A * (1.0 - eph.e * std::cos(Ek)) + drk;
    double ik = eph.i0 + dik + eph.idot * tk;

    // Positions in orbital plane
    double xk_prime = rk * std::cos(uk);
    double yk_prime = rk * std::sin(uk);

    // Corrected longitude of ascending node
    double omega_k = eph.omega0 + (eph.omega_dot - OMEGA_E_DOT) * tk - OMEGA_E_DOT * eph.toe;

    // ECEF coordinates
    pos.x = xk_prime * std::cos(omega_k) - yk_prime * std::cos(ik) * std::sin(omega_k);
    pos.y = xk_prime * std::sin(omega_k) + yk_prime * std::cos(ik) * std::cos(omega_k);
    pos.z = yk_prime * std::sin(ik);

    // Satellite clock correction
    double dt_r = -2.0 * std::sqrt(GM_BDS * A) / (SPEED_OF_LIGHT * SPEED_OF_LIGHT) * eph.e * std::sin(Ek);
    double dt_sv_corr = t_sv - eph.toc;
    if (dt_sv_corr > 302400.0) dt_sv_corr -= 604800.0;
    if (dt_sv_corr < -302400.0) dt_sv_corr += 604800.0;
    pos.dt = eph.af0 + eph.af1 * dt_sv_corr + eph.af2 * dt_sv_corr * dt_sv_corr + dt_r - eph.tgd1;

    return pos;
}

PvtResult PvtSolver::solve(const std::map<int, Observable>& observables,
                            const std::map<int, BeidouEphemeris>& ephemeris,
                            double rx_tow_s)
{
    PvtResult result;

    // Collect valid measurements
    struct Measurement { double pr; double sx, sy, sz, sdt; int prn; };
    std::vector<Measurement> meas;

    for (const auto& [prn, obs] : observables)
        {
            if (!obs.valid) continue;
            auto eph_it = ephemeris.find(prn);
            if (eph_it == ephemeris.end() || !eph_it->second.valid) continue;

            // Transmission time
            double t_sv = rx_tow_s - obs.pseudorange_m / SPEED_OF_LIGHT;
            SatPos sp = compute_sat_position(eph_it->second, t_sv);

            // Apply satellite clock correction to pseudorange
            double pr_corrected = obs.pseudorange_m + sp.dt * SPEED_OF_LIGHT;

            meas.push_back({pr_corrected, sp.x, sp.y, sp.z, sp.dt, prn});
        }

    if (static_cast<int>(meas.size()) < 4)
        {
            return result;  // not enough satellites
        }

    // Least-squares position solution (iterative)
    double xu = 0.0, yu = 0.0, zu = 0.0, tu = 0.0;  // user position + clock bias

    for (int iter = 0; iter < 10; iter++)
        {
            int n = static_cast<int>(meas.size());
            // Build geometry matrix H and residual vector dpr
            std::vector<double> H(n * 4);
            std::vector<double> dpr(n);

            for (int i = 0; i < n; i++)
                {
                    double dx = meas[i].sx - xu;
                    double dy = meas[i].sy - yu;
                    double dz = meas[i].sz - zu;
                    double range = std::sqrt(dx * dx + dy * dy + dz * dz);

                    H[i * 4 + 0] = -dx / range;
                    H[i * 4 + 1] = -dy / range;
                    H[i * 4 + 2] = -dz / range;
                    H[i * 4 + 3] = 1.0;

                    dpr[i] = meas[i].pr - range - tu;
                }

            // Solve H * dx = dpr using normal equations: dx = (H'H)^-1 H' dpr
            // For simplicity, use 4x4 matrix inversion
            double HtH[4][4] = {};
            double Htdpr[4] = {};
            for (int i = 0; i < n; i++)
                {
                    for (int j = 0; j < 4; j++)
                        {
                            Htdpr[j] += H[i * 4 + j] * dpr[i];
                            for (int k = 0; k < 4; k++)
                                {
                                    HtH[j][k] += H[i * 4 + j] * H[i * 4 + k];
                                }
                        }
                }

            // Gaussian elimination to solve HtH * dx = Htdpr
            double aug[4][5];
            for (int i = 0; i < 4; i++)
                {
                    for (int j = 0; j < 4; j++) aug[i][j] = HtH[i][j];
                    aug[i][4] = Htdpr[i];
                }
            for (int i = 0; i < 4; i++)
                {
                    // Pivot
                    int max_row = i;
                    for (int j = i + 1; j < 4; j++)
                        if (std::fabs(aug[j][i]) > std::fabs(aug[max_row][i])) max_row = j;
                    for (int j = 0; j < 5; j++) std::swap(aug[i][j], aug[max_row][j]);

                    if (std::fabs(aug[i][i]) < 1e-20) return result;  // singular

                    for (int j = i + 1; j < 4; j++)
                        {
                            double factor = aug[j][i] / aug[i][i];
                            for (int k = i; k < 5; k++) aug[j][k] -= factor * aug[i][k];
                        }
                }
            double dx[4];
            for (int i = 3; i >= 0; i--)
                {
                    dx[i] = aug[i][4];
                    for (int j = i + 1; j < 4; j++) dx[i] -= aug[i][j] * dx[j];
                    dx[i] /= aug[i][i];
                }

            xu += dx[0];
            yu += dx[1];
            zu += dx[2];
            tu += dx[3];

            double norm = std::sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
            if (norm < 1e-4) break;  // converged
        }

    // Convert ECEF to geodetic (lat/lon/alt)
    double a_wgs = 6378137.0;
    double e2 = 0.00669437999014;
    double p = std::sqrt(xu * xu + yu * yu);
    double lon = std::atan2(yu, xu);
    double lat = std::atan2(zu, p * (1.0 - e2));

    for (int i = 0; i < 5; i++)
        {
            double N = a_wgs / std::sqrt(1.0 - e2 * std::sin(lat) * std::sin(lat));
            lat = std::atan2(zu + e2 * N * std::sin(lat), p);
        }

    double N = a_wgs / std::sqrt(1.0 - e2 * std::sin(lat) * std::sin(lat));
    double alt = p / std::cos(lat) - N;

    result.valid = true;
    result.latitude_deg = lat * 180.0 / PI;
    result.longitude_deg = lon * 180.0 / PI;
    result.altitude_m = alt;
    result.clock_bias_m = tu;
    result.num_sats = static_cast<int>(meas.size());

    return result;
}
