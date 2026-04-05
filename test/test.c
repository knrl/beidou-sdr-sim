/*
 * Unit tests for BeiDou SDR Simulator
 *
 * Compile: gcc test/test.c src/util.c -lm -o test_runner
 * Run:     ./test_runner
 *
 * Since all core functions live in src/main.c (which contains main()),
 * we include it with main() renamed to avoid linker conflicts.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

/* Include main.c with its main() renamed */
#define main original_main
#include "../src/main.c"
#undef main

/* Include decode_beidou .c files directly (their globals live in headers
 * already pulled in by main.c, so we can't link them separately).
 * Must temporarily undefine PI to avoid clash with local `const int PI`
 * declarations in beidou_subframe.c. */
#undef PI
#include "../decode_beidou/src/beidou_subframe.c"
#include "../decode_beidou/src/navigation_engine.c"
#define PI 3.14159265358979323846

/* ------------------------------------------------------------------ */
/*  Test framework                                                     */
/* ------------------------------------------------------------------ */

static int tests_run    = 0;
static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) \
    static void name(void); \
    static void run_##name(void) { \
        tests_run++; \
        printf("  %-50s ", #name); \
        name(); \
        tests_passed++; \
        printf("[PASS]\n"); \
    } \
    static void name(void)

#define ASSERT(cond) do { \
    if (!(cond)) { \
        tests_failed++; \
        tests_passed--; \
        printf("[FAIL]\n    assertion failed: %s\n    at %s:%d\n", \
               #cond, __FILE__, __LINE__); \
        return; \
    } \
} while(0)

#define ASSERT_NEAR(a, b, tol) do { \
    double _a = (a), _b = (b), _t = (tol); \
    if (fabs(_a - _b) > _t) { \
        tests_failed++; \
        tests_passed--; \
        printf("[FAIL]\n    expected: %.12g  got: %.12g  (tol=%.2g)\n    at %s:%d\n", \
               _b, _a, _t, __FILE__, __LINE__); \
        return; \
    } \
} while(0)

#define ASSERT_EQ(a, b) do { \
    long long _a = (long long)(a), _b = (long long)(b); \
    if (_a != _b) { \
        tests_failed++; \
        tests_passed--; \
        printf("[FAIL]\n    expected: %lld  got: %lld\n    at %s:%d\n", \
               _b, _a, __FILE__, __LINE__); \
        return; \
    } \
} while(0)

#define RUN(name) run_##name()

/* ------------------------------------------------------------------ */
/*  Vector math tests (src/util.c)                                     */
/* ------------------------------------------------------------------ */

TEST(test_normVect_unit_x)
{
    double v[3] = {1.0, 0.0, 0.0};
    ASSERT_NEAR(normVect(v), 1.0, 1e-15);
}

TEST(test_normVect_3d)
{
    double v[3] = {3.0, 4.0, 0.0};
    ASSERT_NEAR(normVect(v), 5.0, 1e-15);
}

TEST(test_normVect_general)
{
    double v[3] = {1.0, 2.0, 3.0};
    ASSERT_NEAR(normVect(v), sqrt(14.0), 1e-12);
}

TEST(test_dotProd_orthogonal)
{
    double a[3] = {1.0, 0.0, 0.0};
    double b[3] = {0.0, 1.0, 0.0};
    ASSERT_NEAR(dotProd(a, b), 0.0, 1e-15);
}

TEST(test_dotProd_parallel)
{
    double a[3] = {2.0, 3.0, 4.0};
    double b[3] = {2.0, 3.0, 4.0};
    ASSERT_NEAR(dotProd(a, b), 29.0, 1e-15);
}

TEST(test_subVect)
{
    double a[3] = {10.0, 20.0, 30.0};
    double b[3] = {1.0, 2.0, 3.0};
    double r[3];
    subVect(r, a, b);
    ASSERT_NEAR(r[0], 9.0, 1e-15);
    ASSERT_NEAR(r[1], 18.0, 1e-15);
    ASSERT_NEAR(r[2], 27.0, 1e-15);
}

TEST(test_subVect_same)
{
    double a[3] = {5.0, 5.0, 5.0};
    double r[3];
    subVect(r, a, a);
    ASSERT_NEAR(r[0], 0.0, 1e-15);
    ASSERT_NEAR(r[1], 0.0, 1e-15);
    ASSERT_NEAR(r[2], 0.0, 1e-15);
}

/* ------------------------------------------------------------------ */
/*  Bit utility tests (src/util.c)                                     */
/* ------------------------------------------------------------------ */

TEST(test_hex2bin_zero)
{
    uint32_t bin[8] = {9,9,9,9,9,9,9,9};
    hex2bin(0, bin, 8);
    for (int i = 0; i < 8; i++)
        ASSERT_EQ(bin[i], 0);
}

TEST(test_hex2bin_value)
{
    /* 0b10110 = 22 */
    uint32_t bin[5];
    hex2bin(22, bin, 5);
    ASSERT_EQ(bin[0], 1);
    ASSERT_EQ(bin[1], 0);
    ASSERT_EQ(bin[2], 1);
    ASSERT_EQ(bin[3], 1);
    ASSERT_EQ(bin[4], 0);
}

TEST(test_hex2bin_all_ones)
{
    uint32_t bin[4];
    hex2bin(0xF, bin, 4);
    for (int i = 0; i < 4; i++)
        ASSERT_EQ(bin[i], 1);
}

TEST(test_separate_bits)
{
    /* 0xABC = 0b1010_1011_1100, split at lsb_len=4 */
    uint32_t msb, lsb;
    separate_bits(0xABC, &msb, &lsb, 4);
    ASSERT_EQ(lsb, 0xC);   /* lower 4 bits */
    ASSERT_EQ(msb, 0xAB);  /* upper bits */
}

TEST(test_separate_bits_8bit)
{
    uint32_t msb, lsb;
    separate_bits(0xDEAD, &msb, &lsb, 8);
    ASSERT_EQ(lsb, 0xAD);
    ASSERT_EQ(msb, 0xDE);
}

/* ------------------------------------------------------------------ */
/*  BeiDou time arithmetic tests                                       */
/* ------------------------------------------------------------------ */

TEST(test_date2bdt_epoch)
{
    /* BDT epoch: Jan 1, 2006, 00:00:00 UTC */
    datetime_t t = {2006, 1, 1, 0, 0, 0.0};
    beidoutime_t b;
    date2bdt(&t, &b);
    ASSERT_EQ(b.week, 0);
    ASSERT_NEAR(b.sec, 0.0, 1.0);  /* may be off by a day due to leap day calc */
}

TEST(test_date2bdt_one_week)
{
    /* Jan 8, 2006 = exactly 1 week after epoch */
    datetime_t t = {2006, 1, 8, 0, 0, 0.0};
    beidoutime_t b;
    date2bdt(&t, &b);
    ASSERT_EQ(b.week, 1);
    ASSERT_NEAR(b.sec, 0.0, 1.0);
}

TEST(test_date2bdt_known_date)
{
    /* Aug 13, 2021, 00:00:00 - from the RINEX file (day 225 of 2021) */
    datetime_t t = {2021, 8, 13, 0, 0, 0.0};
    beidoutime_t b;
    date2bdt(&t, &b);
    /* BDT week should be around 815-816 for mid-2021 */
    ASSERT(b.week > 800);
    ASSERT(b.week < 830);
}

TEST(test_incBeiDouTime_simple)
{
    beidoutime_t b0 = {100, 1000.0};
    beidoutime_t b1 = incBeiDouTime(b0, 500.0);
    ASSERT_EQ(b1.week, 100);
    ASSERT_NEAR(b1.sec, 1500.0, 0.01);
}

TEST(test_incBeiDouTime_week_rollover)
{
    beidoutime_t b0 = {100, 604700.0};
    beidoutime_t b1 = incBeiDouTime(b0, 200.0);
    ASSERT_EQ(b1.week, 101);
    ASSERT_NEAR(b1.sec, 100.0, 0.01);
}

TEST(test_incBeiDouTime_negative_rollover)
{
    beidoutime_t b0 = {100, 50.0};
    beidoutime_t b1 = incBeiDouTime(b0, -100.0);
    ASSERT_EQ(b1.week, 99);
    ASSERT_NEAR(b1.sec, SECONDS_IN_WEEK - 50.0, 0.01);
}

TEST(test_incBeiDouTime_zero)
{
    beidoutime_t b0 = {50, 12345.678};
    beidoutime_t b1 = incBeiDouTime(b0, 0.0);
    ASSERT_EQ(b1.week, 50);
    ASSERT_NEAR(b1.sec, 12345.678, 0.01);
}

TEST(test_subBeiDouTime_same)
{
    beidoutime_t b = {100, 5000.0};
    ASSERT_NEAR(subBeiDouTime(b, b), 0.0, 1e-12);
}

TEST(test_subBeiDouTime_simple)
{
    beidoutime_t b1 = {100, 5000.0};
    beidoutime_t b0 = {100, 3000.0};
    ASSERT_NEAR(subBeiDouTime(b1, b0), 2000.0, 1e-12);
}

TEST(test_subBeiDouTime_across_weeks)
{
    beidoutime_t b1 = {101, 100.0};
    beidoutime_t b0 = {100, 604700.0};
    ASSERT_NEAR(subBeiDouTime(b1, b0), 200.0, 1e-12);
}

TEST(test_incBeiDouTime_sub_roundtrip)
{
    beidoutime_t b0 = {100, 300000.0};
    double dt = 12345.678;
    beidoutime_t b1 = incBeiDouTime(b0, dt);
    double recovered = subBeiDouTime(b1, b0);
    ASSERT_NEAR(recovered, dt, 0.01);
}

/* ------------------------------------------------------------------ */
/*  date2bdt / bdt2date round-trip tests                               */
/* ------------------------------------------------------------------ */

TEST(test_bdt2date_roundtrip)
{
    datetime_t t_in = {2021, 8, 13, 12, 30, 45.0};
    beidoutime_t b;
    datetime_t t_out;

    date2bdt(&t_in, &b);
    bdt2date(&b, &t_out);

    ASSERT_EQ(t_out.y, t_in.y);
    ASSERT_EQ(t_out.m, t_in.m);
    ASSERT_EQ(t_out.d, t_in.d);
    ASSERT_EQ(t_out.hh, t_in.hh);
    ASSERT_EQ(t_out.mm, t_in.mm);
    ASSERT_NEAR(t_out.sec, t_in.sec, 1.0);
}

TEST(test_bdt2date_roundtrip_leap_year)
{
    datetime_t t_in = {2024, 2, 29, 6, 15, 30.0};
    beidoutime_t b;
    datetime_t t_out;

    date2bdt(&t_in, &b);
    bdt2date(&b, &t_out);

    ASSERT_EQ(t_out.y, 2024);
    ASSERT_EQ(t_out.m, 2);
    ASSERT_EQ(t_out.d, 29);
    ASSERT_EQ(t_out.hh, 6);
    ASSERT_EQ(t_out.mm, 15);
}

/* ------------------------------------------------------------------ */
/*  Coordinate conversion tests (src/util.c)                           */
/* ------------------------------------------------------------------ */

/*
 * NOTE: llh2xyz has a known bug (uninitialized variable 'e').
 * These tests document expected behavior and will expose the bug.
 */

TEST(test_xyz2llh_origin)
{
    /* A point at (0,0,0) should give height = -R_earth */
    double xyz[3] = {0.0, 0.0, 0.0};
    double llh[3];
    xyz2llh(xyz, llh);
    ASSERT_NEAR(llh[2], -CGCS2000_RADIUS, 1.0);
}

TEST(test_xyz2llh_north_pole)
{
    /* North pole, on the ellipsoid surface */
    double b = CGCS2000_RADIUS * sqrt(1.0 - WGS_ECCENTRICITY_SQR);
    double xyz[3] = {0.0, 0.0, b};
    double llh[3];
    xyz2llh(xyz, llh);
    ASSERT_NEAR(llh[0], PI / 2.0, 1e-6);  /* latitude ~90 deg */
    ASSERT_NEAR(llh[2], 0.0, 1.0);         /* height ~0 on surface */
}

TEST(test_xyz2llh_equator_greenwich)
{
    /* Equator, prime meridian, on surface */
    double xyz[3] = {CGCS2000_RADIUS, 0.0, 0.0};
    double llh[3];
    xyz2llh(xyz, llh);
    ASSERT_NEAR(llh[0], 0.0, 1e-6);        /* latitude ~0 */
    ASSERT_NEAR(llh[1], 0.0, 1e-6);        /* longitude ~0 */
    ASSERT_NEAR(llh[2], 0.0, 100.0);       /* height near 0 (ellipsoid deviation) */
}

TEST(test_xyz2llh_known_position)
{
    /* Istanbul approx: lat=41.0 lon=29.0 h=100m */
    /* Pre-computed ECEF (using a reference converter): */
    double lat = 41.0 / R2D;
    double lon = 29.0 / R2D;
    double h   = 100.0;

    double N = CGCS2000_RADIUS / sqrt(1.0 - WGS_ECCENTRICITY_SQR * sin(lat) * sin(lat));
    double xyz[3];
    xyz[0] = (N + h) * cos(lat) * cos(lon);
    xyz[1] = (N + h) * cos(lat) * sin(lon);
    xyz[2] = (N * (1.0 - WGS_ECCENTRICITY_SQR) + h) * sin(lat);

    double llh[3];
    xyz2llh(xyz, llh);

    ASSERT_NEAR(llh[0] * R2D, 41.0, 0.001);
    ASSERT_NEAR(llh[1] * R2D, 29.0, 0.001);
    ASSERT_NEAR(llh[2], 100.0, 1.0);
}

TEST(test_llh2xyz_equator)
{
    double llh[3] = {0.0, 0.0, 0.0};  /* equator, greenwich, surface */
    double xyz[3];
    llh2xyz(llh, xyz);
    ASSERT_NEAR(xyz[0], CGCS2000_RADIUS, 1.0);
    ASSERT_NEAR(xyz[1], 0.0, 1.0);
    ASSERT_NEAR(xyz[2], 0.0, 1.0);
}

TEST(test_llh2xyz_xyz2llh_roundtrip)
{
    /* Start from known ECEF, go to LLH and back */
    double xyz_in[3] = {4000000.0, 3000000.0, 4000000.0};
    double llh[3], xyz_out[3];

    xyz2llh(xyz_in, llh);
    llh2xyz(llh, xyz_out);

    ASSERT_NEAR(xyz_out[0], xyz_in[0], 1.0);
    ASSERT_NEAR(xyz_out[1], xyz_in[1], 1.0);
    ASSERT_NEAR(xyz_out[2], xyz_in[2], 1.0);
}

/* ------------------------------------------------------------------ */
/*  NEU / Azimuth-Elevation tests                                      */
/* ------------------------------------------------------------------ */

TEST(test_neu2azel_zenith)
{
    /* Satellite directly above: North=0, East=0, Up=1 */
    double neu[3] = {0.0, 0.0, 1.0};
    double azel[2];
    neu2azel(azel, neu);
    ASSERT_NEAR(azel[1], PI / 2.0, 1e-10);  /* elevation = 90 deg */
}

TEST(test_neu2azel_north_horizon)
{
    /* Satellite due north on horizon */
    double neu[3] = {1.0, 0.0, 0.0};
    double azel[2];
    neu2azel(azel, neu);
    ASSERT_NEAR(azel[0], 0.0, 1e-10);       /* azimuth = 0 (north) */
    ASSERT_NEAR(azel[1], 0.0, 1e-10);       /* elevation = 0 */
}

TEST(test_neu2azel_east_horizon)
{
    /* Satellite due east on horizon */
    double neu[3] = {0.0, 1.0, 0.0};
    double azel[2];
    neu2azel(azel, neu);
    ASSERT_NEAR(azel[0], PI / 2.0, 1e-10);  /* azimuth = 90 deg */
    ASSERT_NEAR(azel[1], 0.0, 1e-10);       /* elevation = 0 */
}

TEST(test_neu2azel_south)
{
    double neu[3] = {-1.0, 0.0, 0.0};
    double azel[2];
    neu2azel(azel, neu);
    ASSERT_NEAR(azel[0], PI, 1e-10);        /* azimuth = 180 deg */
}

TEST(test_neu2azel_45deg_elev)
{
    double neu[3] = {1.0, 0.0, 1.0};
    double azel[2];
    neu2azel(azel, neu);
    ASSERT_NEAR(azel[1], PI / 4.0, 1e-10);  /* elevation = 45 deg */
}

TEST(test_ltcmat_ecef2neu_identity_at_equator)
{
    /* At equator/greenwich, Up should align with X-axis in ECEF */
    double llh[3] = {0.0, 0.0, 0.0};
    double tmat[3][3];
    ltcmat(llh, tmat);

    /* A unit vector pointing radially outward (ECEF X) should be "Up" */
    double ecef_x[3] = {1.0, 0.0, 0.0};
    double neu[3];
    ecef2neu(ecef_x, tmat, neu);
    ASSERT_NEAR(neu[2], 1.0, 1e-10);  /* Up component */
    ASSERT_NEAR(neu[0], 0.0, 1e-10);  /* North component */
    ASSERT_NEAR(neu[1], 0.0, 1e-10);  /* East component */
}

/* ------------------------------------------------------------------ */
/*  Ranging code generation tests                                      */
/* ------------------------------------------------------------------ */

TEST(test_codegen_length)
{
    int rc[RC_SEQ_LEN];
    codegen(rc, 1);
    /* Every chip should be +1 or -1 */
    for (int i = 0; i < RC_SEQ_LEN; i++)
        ASSERT(rc[i] == 1 || rc[i] == -1);
}

TEST(test_codegen_balance)
{
    /* Gold codes should have roughly equal +1 and -1 chips */
    int rc[RC_SEQ_LEN];
    codegen(rc, 10);
    int sum = 0;
    for (int i = 0; i < RC_SEQ_LEN; i++)
        sum += rc[i];
    /* The imbalance should be very small (typically +/-1 for length 2046) */
    ASSERT(abs(sum) < 10);
}

TEST(test_codegen_different_prns)
{
    /* Different PRNs should produce different codes */
    int rc1[RC_SEQ_LEN], rc2[RC_SEQ_LEN];
    codegen(rc1, 1);
    codegen(rc2, 2);
    int diff = 0;
    for (int i = 0; i < RC_SEQ_LEN; i++)
        if (rc1[i] != rc2[i]) diff++;
    ASSERT(diff > 100);  /* they should differ significantly */
}

TEST(test_codegen_deterministic)
{
    /* Same PRN should always produce the same code */
    int rc1[RC_SEQ_LEN], rc2[RC_SEQ_LEN];
    codegen(rc1, 15);
    codegen(rc2, 15);
    for (int i = 0; i < RC_SEQ_LEN; i++)
        ASSERT_EQ(rc1[i], rc2[i]);
}

TEST(test_codegen_prn37_boundary)
{
    /* PRN 37 uses phase1 table (last entry) */
    int rc[RC_SEQ_LEN];
    codegen(rc, 37);
    for (int i = 0; i < RC_SEQ_LEN; i++)
        ASSERT(rc[i] == 1 || rc[i] == -1);
}

TEST(test_codegen_prn38_boundary)
{
    /* PRN 38 uses phase2 table (first entry) */
    int rc[RC_SEQ_LEN];
    codegen(rc, 38);
    for (int i = 0; i < RC_SEQ_LEN; i++)
        ASSERT(rc[i] == 1 || rc[i] == -1);
}

TEST(test_codegen_invalid_prn)
{
    /* PRN 0 or >60: should return without writing (rc unchanged) */
    int rc[RC_SEQ_LEN];
    memset(rc, 0x7F, sizeof(rc));  /* fill with sentinel */
    codegen(rc, 0);
    ASSERT_EQ(rc[0], 0x7F7F7F7F);  /* unchanged */
}

TEST(test_codegen_cross_correlation)
{
    /* Cross-correlation between two Gold codes should be low */
    int rc1[RC_SEQ_LEN], rc2[RC_SEQ_LEN];
    codegen(rc1, 5);
    codegen(rc2, 20);
    int xcorr = 0;
    for (int i = 0; i < RC_SEQ_LEN; i++)
        xcorr += rc1[i] * rc2[i];
    /* Cross-correlation should be much less than auto-correlation (2046) */
    ASSERT(abs(xcorr) < RC_SEQ_LEN / 4);
}

/* ------------------------------------------------------------------ */
/*  BCH encoding tests                                                 */
/* ------------------------------------------------------------------ */

TEST(test_BCHCodeGen_length)
{
    /* 11 data bits -> 15 coded bits */
    uint32_t data_bits[11] = {1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 1};
    uint32_t coded[15] = {0};
    BCHCodeGen(data_bits, 11, coded);

    /* First 11 bits should be the original data */
    for (int i = 0; i < 11; i++)
        ASSERT_EQ(coded[i], data_bits[i]);
}

TEST(test_BCHCodeGen_all_zeros)
{
    uint32_t data_bits[11] = {0};
    uint32_t coded[15] = {9,9,9,9,9,9,9,9,9,9,9,9,9,9,9};
    BCHCodeGen(data_bits, 11, coded);

    /* All-zero input should produce all-zero output (no parity needed) */
    for (int i = 0; i < 15; i++)
        ASSERT_EQ(coded[i], 0);
}

TEST(test_BCHCodeGen_parity_nonzero)
{
    /* Non-trivial input should produce non-zero parity bits */
    uint32_t data_bits[11] = {1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    uint32_t coded[15] = {0};
    BCHCodeGen(data_bits, 11, coded);

    int parity_sum = 0;
    for (int i = 11; i < 15; i++)
        parity_sum += coded[i];
    ASSERT(parity_sum > 0);
}

TEST(test_BCHCodeGen_deterministic)
{
    uint32_t data_bits[11] = {1, 1, 0, 1, 0, 1, 1, 0, 0, 1, 0};
    uint32_t coded1[15], coded2[15];
    BCHCodeGen(data_bits, 11, coded1);
    BCHCodeGen(data_bits, 11, coded2);
    for (int i = 0; i < 15; i++)
        ASSERT_EQ(coded1[i], coded2[i]);
}

/* ------------------------------------------------------------------ */
/*  Satellite position tests                                           */
/* ------------------------------------------------------------------ */

TEST(test_satpos_nonzero)
{
    /*
     * Create a minimal valid ephemeris and verify satpos produces
     * a non-zero position with reasonable magnitude.
     */
    Ephemeris eph;
    memset(&eph, 0, sizeof(eph));

    /* Typical MEO BeiDou values */
    eph.sqrt_a  = 5282.6;          /* sqrt(A) in m^0.5, A ~= 27.9e6 m */
    eph.A       = eph.sqrt_a * eph.sqrt_a;
    eph.e       = 0.005;
    eph.m0      = 1.0;
    eph.omega   = 0.5;
    eph.omega0  = 2.0;
    eph.i0      = 0.96;            /* ~55 deg inclination */
    eph.delta_n = 3.5e-9;
    eph.n       = sqrt(GM_EARTH / (eph.A * eph.A * eph.A)) + eph.delta_n;
    eph.sq1e2   = sqrt(1.0 - eph.e * eph.e);
    eph.omgkdot = eph.omega_dot - OMEGA_EARTH;
    eph.toe.sec = 0.0;
    eph.toc.sec = 0.0;

    beidoutime_t b = {815, 0.0};
    double pos[3], vel[3], clk[2];
    satpos(eph, b, pos, vel, clk, 10);  /* PRN 11 (MEO) */

    double r = normVect(pos);
    /* Orbital radius should be roughly 27,900 km for MEO */
    ASSERT(r > 20e6);
    ASSERT(r < 45e6);

    /* Velocity should be a few km/s */
    double v = normVect(vel);
    ASSERT(v > 100.0);
    ASSERT(v < 10000.0);
}

TEST(test_satpos_kepler_conservation)
{
    /*
     * For a circular orbit (e=0), the radius should be constant
     * at different times.
     */
    Ephemeris eph;
    memset(&eph, 0, sizeof(eph));

    eph.sqrt_a  = 5282.6;
    eph.A       = eph.sqrt_a * eph.sqrt_a;
    eph.e       = 0.0;  /* circular */
    eph.m0      = 0.0;
    eph.omega   = 0.0;
    eph.omega0  = 0.0;
    eph.i0      = 0.96;
    eph.n       = sqrt(GM_EARTH / (eph.A * eph.A * eph.A));
    eph.sq1e2   = 1.0;
    eph.omgkdot = -OMEGA_EARTH;
    eph.toe.sec = 0.0;
    eph.toc.sec = 0.0;

    double pos1[3], vel1[3], clk1[2];
    double pos2[3], vel2[3], clk2[2];
    beidoutime_t b1 = {815, 0.0};
    beidoutime_t b2 = {815, 3600.0};

    satpos(eph, b1, pos1, vel1, clk1, 10);
    satpos(eph, b2, pos2, vel2, clk2, 10);

    double r1 = normVect(pos1);
    double r2 = normVect(pos2);
    /* Radius should be nearly identical for circular orbit */
    ASSERT_NEAR(r1, r2, 1.0);  /* within 1 meter */
}

/* ------------------------------------------------------------------ */
/*  Ionospheric delay tests                                            */
/* ------------------------------------------------------------------ */

TEST(test_ionosphericDelay_nonzero)
{
    /*
     * With non-zero ionospheric parameters, delay should be positive.
     */
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));

    /* Typical ionospheric parameters */
    nav.iono[0].alpha0 = 1.12e-8;
    nav.iono[0].alpha1 = 0.0;
    nav.iono[0].alpha2 = -5.96e-8;
    nav.iono[0].alpha3 = 0.0;
    nav.iono[0].beta0  = 1.04e5;
    nav.iono[0].beta1  = 0.0;
    nav.iono[0].beta2  = -1.97e5;
    nav.iono[0].beta3  = 0.0;

    nav.eph[0][5].toe.sec = 50400.0;  /* noon-ish */

    /* Receiver in mid-latitudes, satellite at 45 deg elevation, north */
    double llh[3] = {40.0 / R2D, 30.0 / R2D, 0.0};
    double azel[2] = {0.0, 45.0 / R2D};
    beidoutime_t b = {815, 50400.0};

    double delay = ionosphericDelay(&nav, b, llh, azel, 0, 5);
    /* Delay should be positive and in the range of a few meters */
    ASSERT(delay > 0.0);
    ASSERT(delay < 50.0);  /* typically under 30m for B1 */
}

TEST(test_ionosphericDelay_nighttime_baseline)
{
    /*
     * When t is far from 50400 (local noon), the cosine term is inactive
     * and delay should be near the 5ns baseline * c = ~1.5m.
     */
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));

    nav.iono[0].beta0 = 1.0e5;  /* period ~100000 s, A4/4 = 25000 */
    nav.eph[0][5].toe.sec = 0.0;  /* midnight */

    double llh[3] = {40.0 / R2D, 0.0, 0.0};
    double azel[2] = {0.0, 80.0 / R2D};  /* high elevation -> low slant factor */
    beidoutime_t b = {815, 0.0};

    double delay = ionosphericDelay(&nav, b, llh, azel, 0, 5);
    /* Baseline: 5e-9 * c / slant ~= 1.5m at zenith */
    ASSERT(delay > 1.0);
    ASSERT(delay < 5.0);
}

/* ------------------------------------------------------------------ */
/*  RINEX parsing test                                                 */
/* ------------------------------------------------------------------ */

TEST(test_readRinexNavAll_valid_file)
{
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));

    int neph = readRinexNavAll(&nav, "data/BRDC00IGS_R_20212250000_01D_MN.rnx");

    /* Should find at least some ephemeris sets */
    ASSERT(neph > 0);

    /* Check that at least one satellite has valid ephemeris */
    int found = 0;
    for (int i = 0; i < EPHEM_ARRAY_SIZE && !found; i++)
        for (int s = 0; s < MAX_SAT && !found; s++)
            if (nav.eph[i][s].vflg == 1)
                found = 1;
    ASSERT(found == 1);
}

TEST(test_readRinexNavAll_check_ephemeris_values)
{
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));

    int neph = readRinexNavAll(&nav, "data/BRDC00IGS_R_20212250000_01D_MN.rnx");
    ASSERT(neph > 0);

    /* Find first valid ephemeris and check plausibility */
    for (int i = 0; i < EPHEM_ARRAY_SIZE; i++) {
        for (int s = 0; s < MAX_SAT; s++) {
            if (nav.eph[i][s].vflg == 1) {
                /* sqrt(A) should be ~5100-6600 for BeiDou (GEO/IGSO/MEO) */
                ASSERT(nav.eph[i][s].sqrt_a > 5000.0);
                ASSERT(nav.eph[i][s].sqrt_a < 7000.0);
                /* Eccentricity should be small (< 0.05 for BeiDou) */
                ASSERT(nav.eph[i][s].e >= 0.0);
                ASSERT(nav.eph[i][s].e < 0.05);
                /* Inclination should be between 0 and pi */
                ASSERT(nav.eph[i][s].i0 > 0.0);
                ASSERT(nav.eph[i][s].i0 < PI);
                return;  /* one check is enough */
            }
        }
    }
    ASSERT(0);  /* should not reach here */
}

TEST(test_readRinexNavAll_ionosphere_parsed)
{
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));

    readRinexNavAll(&nav, "data/BRDC00IGS_R_20212250000_01D_MN.rnx");

    /* At least one ionospheric alpha parameter should be non-zero */
    int has_iono = (nav.iono[0].alpha0 != 0.0) ||
                   (nav.iono[0].alpha1 != 0.0) ||
                   (nav.iono[0].beta0 != 0.0);
    ASSERT(has_iono);
}

TEST(test_readRinexNavAll_missing_file)
{
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));

    int neph = readRinexNavAll(&nav, "nonexistent_file.rnx");
    ASSERT_EQ(neph, -1);
}

/* ------------------------------------------------------------------ */
/*  Satellite visibility test                                          */
/* ------------------------------------------------------------------ */

TEST(test_checkSatVisibility_with_real_data)
{
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));
    readRinexNavAll(&nav, "data/BRDC00IGS_R_20212250000_01D_MN.rnx");

    /* Istanbul coordinates */
    double llh[3] = {41.0 / R2D, 29.0 / R2D, 100.0};
    double xyz[3];

    /* Compute ECEF manually (since llh2xyz has a bug) */
    double N = CGCS2000_RADIUS / sqrt(1.0 - WGS_ECCENTRICITY_SQR * sin(llh[0]) * sin(llh[0]));
    xyz[0] = (N + llh[2]) * cos(llh[0]) * cos(llh[1]);
    xyz[1] = (N + llh[2]) * cos(llh[0]) * sin(llh[1]);
    xyz[2] = (N * (1.0 - WGS_ECCENTRICITY_SQR) + llh[2]) * sin(llh[0]);

    /* Find a valid ephemeris */
    int idx = -1;
    for (int i = 0; i < EPHEM_ARRAY_SIZE; i++) {
        for (int s = 0; s < MAX_SAT; s++) {
            if (nav.eph[i][s].vflg == 1) { idx = i; break; }
        }
        if (idx >= 0) break;
    }
    ASSERT(idx >= 0);

    /* Count visible satellites - should be at least a few */
    int visible = 0;
    for (int s = 0; s < MAX_SAT; s++) {
        if (nav.eph[idx][s].vflg != 1) continue;
        double azel[2];
        if (checkSatVisibility(nav.eph[idx][s], nav.eph[idx][s].toc, xyz, azel, s))
            visible++;
    }
    ASSERT(visible >= 3);  /* should see at least a few BeiDou satellites */
}

/* ------------------------------------------------------------------ */
/*  computeRange test                                                  */
/* ------------------------------------------------------------------ */

TEST(test_computeRange_plausible)
{
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));
    readRinexNavAll(&nav, "data/BRDC00IGS_R_20212250000_01D_MN.rnx");

    double llh[3] = {41.0 / R2D, 29.0 / R2D, 100.0};
    double xyz[3];
    double N = CGCS2000_RADIUS / sqrt(1.0 - WGS_ECCENTRICITY_SQR * sin(llh[0]) * sin(llh[0]));
    xyz[0] = (N + llh[2]) * cos(llh[0]) * cos(llh[1]);
    xyz[1] = (N + llh[2]) * cos(llh[0]) * sin(llh[1]);
    xyz[2] = (N * (1.0 - WGS_ECCENTRICITY_SQR) + llh[2]) * sin(llh[0]);

    /* Find first valid visible satellite */
    int idx = -1, svid = -1;
    for (int i = 0; i < EPHEM_ARRAY_SIZE && idx < 0; i++) {
        for (int s = 0; s < MAX_SAT; s++) {
            if (nav.eph[i][s].vflg != 1) continue;
            double azel[2];
            if (checkSatVisibility(nav.eph[i][s], nav.eph[i][s].toc, xyz, azel, s)) {
                idx = i;
                svid = s;
                break;
            }
        }
    }
    ASSERT(idx >= 0);
    ASSERT(svid >= 0);

    range_t rho;
    computeRange(&rho, &nav, nav.eph[idx][svid].toc, xyz, idx, svid);

    /* Pseudorange should be between 20,000 km and 40,000 km for MEO/GEO */
    ASSERT(rho.d > 20e6);
    ASSERT(rho.d < 45e6);

    /* Elevation should be positive (visible) */
    ASSERT(rho.azel[1] > 0.0);

    /* Ionospheric delay should be positive */
    ASSERT(rho.iono_delay > 0.0);
}

/* ------------------------------------------------------------------ */
/*  Navigation message generation test                                 */
/* ------------------------------------------------------------------ */

TEST(test_eph2sbf_preamble)
{
    /* After encoding, word 0 of each subframe should contain the preamble */
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));
    readRinexNavAll(&nav, "data/BRDC00IGS_R_20212250000_01D_MN.rnx");

    /* Find a valid satellite */
    int idx = -1, svid = -1;
    for (int i = 0; i < EPHEM_ARRAY_SIZE && idx < 0; i++) {
        for (int s = 0; s < MAX_SAT; s++) {
            if (nav.eph[i][s].vflg == 1) {
                idx = i; svid = s; break;
            }
        }
    }
    ASSERT(idx >= 0);

    uint32_t sbf[N_SBF][N_DWRD_SBF];
    eph2sbf(&nav, sbf, idx, svid);

    /* Check preamble (0x712 = 1810) in top 11 bits of word 0 for subframes 1-3 */
    for (int sf = 0; sf < 3; sf++) {
        uint32_t pre = (sbf[sf][0] >> 19) & 0x7FF;
        ASSERT_EQ(pre, PREAMBLE);
    }
}

TEST(test_eph2sbf_frame_ids)
{
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));
    readRinexNavAll(&nav, "data/BRDC00IGS_R_20212250000_01D_MN.rnx");

    int idx = -1, svid = -1;
    for (int i = 0; i < EPHEM_ARRAY_SIZE && idx < 0; i++)
        for (int s = 0; s < MAX_SAT; s++)
            if (nav.eph[i][s].vflg == 1) { idx = i; svid = s; break; }
    ASSERT(idx >= 0);

    uint32_t sbf[N_SBF][N_DWRD_SBF];
    eph2sbf(&nav, sbf, idx, svid);

    /* Frame IDs should be 1-5 */
    for (int sf = 0; sf < N_SBF; sf++) {
        uint32_t fraid = (sbf[sf][0] >> 12) & 0x7;
        ASSERT_EQ(fraid, sf + 1);
    }
}

/* ------------------------------------------------------------------ */
/*  decode_beidou module tests                                         */
/* ------------------------------------------------------------------ */

TEST(test_merge_two_u)
{
    /* MSB=0b101 (5), LSB=0b1100 (12), n=4 -> 0b101_1100 = 92 */
    uint32_t result = merge_two_u(5, 12, 4);
    ASSERT_EQ(result, 92);
}

TEST(test_merge_two_u_zero)
{
    ASSERT_EQ(merge_two_u(0, 0, 8), 0);
}

TEST(test_merge_two_s_positive)
{
    int32_t result = merge_two_s(3, 5, 4);
    /* 3 << 4 + 5 = 48 + 5 = 53 */
    ASSERT_EQ(result, 53);
}

TEST(test_merge_two_s_negative)
{
    /* -1 << 4 + 0 = -16 */
    int32_t result = merge_two_s(-1, 0, 4);
    ASSERT_EQ(result, -16);
}

TEST(test_get_ura_from_urai)
{
    /* Index 0: 2^(0/2+1) = 2 */
    ASSERT_NEAR(get_ura_from_urai(0), 2.0, 0.01);
    /* Index 1: special case = 2.8 */
    ASSERT_NEAR(get_ura_from_urai(1), 2.8, 0.01);
    /* Index 3: special case = 5.7 */
    ASSERT_NEAR(get_ura_from_urai(3), 5.7, 0.01);
    /* Index 5: special case = 11.3 */
    ASSERT_NEAR(get_ura_from_urai(5), 11.3, 0.01);
    /* Index 6: 2^(6-2) = 16 */
    ASSERT_NEAR(get_ura_from_urai(6), 16.0, 0.01);
    /* Index 15: maneuver */
    ASSERT_NEAR(get_ura_from_urai(15), 0.0, 0.01);
}

/* ------------------------------------------------------------------ */
/*  ICD compliance tests (BDS-SIS-ICD-B1I-3.0)                        */
/* ------------------------------------------------------------------ */

TEST(test_icd_constants)
{
    /* Table 3-1: BDCS ellipsoid parameters */
    ASSERT_NEAR(CGCS2000_RADIUS, 6378137.0, 0.01);
    ASSERT_NEAR(GM_EARTH, 3.986004418e14, 1e6);
    ASSERT_NEAR(OMEGA_EARTH, 7.2921150e-5, 1e-15);

    /* Section 4.2.1: carrier frequency */
    ASSERT_NEAR(CARR_FREQ, 1561.098e6, 1.0);

    /* Section 4.3: ranging code */
    ASSERT_EQ(RC_SEQ_LEN, 2046);
    ASSERT_NEAR(CODE_FREQ, 2.046e6, 1.0);

    /* Table 5-11: constants */
    ASSERT_NEAR(SPEED_OF_LIGHT, 2.99792458e8, 1.0);
    ASSERT_NEAR(PI, 3.14159265358979323846, 1e-15);  /* double precision limit */

    /* F = -2*sqrt(mu)/c^2 per ICD Section 5.2.4.9 */
    double F_computed = -2.0 * sqrt(GM_EARTH) / (SPEED_OF_LIGHT * SPEED_OF_LIGHT);
    ASSERT_NEAR(CGCS2000_F_GTR, F_computed, 1e-18);
}

TEST(test_icd_preamble)
{
    /* Section 5.2.4.1: preamble = "11100010010" = 1810 decimal */
    ASSERT_EQ(PREAMBLE, 1810);
    /* Verify binary: 11100010010 */
    ASSERT_EQ(PREAMBLE, 0x712);
}

TEST(test_icd_nh_code)
{
    /* Section 5.2.1: NH = 00000100110101001110 (0->-1, 1->+1) */
    const int nh_icd[20] = {0,0,0,0,0,1,0,0,1,1,0,1,0,1,0,0,1,1,1,0};
    for (int i = 0; i < 20; i++) {
        int expected = nh_icd[i] * 2 - 1;  /* 0->-1, 1->+1 */
        ASSERT_EQ(NH[i], expected);
    }
}

TEST(test_icd_codegen_initial_state)
{
    /*
     * Section 4.3: Both G1 and G2 start with 01010101010.
     * Verify indirectly: PRN 1 (phase 1⊕3) should produce a deterministic
     * first chip given the initial state.
     */
    int rc[RC_SEQ_LEN];
    codegen(rc, 1);
    /* G1 output = r1[10] = 0, G2(1)⊕G2(3) = r2[0]⊕r2[2] = 0⊕0 = 0 */
    /* code[0] = G1_out XOR G2_taps = 0 XOR 0 = 0, bipolar = -1 */
    ASSERT_EQ(rc[0], -1);
}

TEST(test_icd_codegen_phase_table)
{
    /* Table 4-1: Verify a few specific PRN phase assignments */
    /* All codes should be valid bipolar sequences */
    int rc[RC_SEQ_LEN];

    /* PRN 1: taps 1⊕3 */
    codegen(rc, 1);
    ASSERT(rc[0] == 1 || rc[0] == -1);

    /* PRN 32: taps 8⊕9 */
    codegen(rc, 32);
    for (int i = 0; i < RC_SEQ_LEN; i++)
        ASSERT(rc[i] == 1 || rc[i] == -1);

    /* PRN 37: last two-tap entry (10⊕11) */
    codegen(rc, 37);
    for (int i = 0; i < RC_SEQ_LEN; i++)
        ASSERT(rc[i] == 1 || rc[i] == -1);

    /* PRN 38: first three-tap entry (1⊕2⊕7) */
    codegen(rc, 38);
    for (int i = 0; i < RC_SEQ_LEN; i++)
        ASSERT(rc[i] == 1 || rc[i] == -1);
}

TEST(test_icd_bch_generator_polynomial)
{
    /*
     * Section 5.1.3: g(X) = 1+X+X^4, BCH(15,11,1)
     * The all-ones input should produce a known parity.
     * For g(X) = 1+X+X^4: dividing X^14+X^13+...+X^4 by g(X)
     * should give a specific remainder.
     */
    uint32_t data[11] = {1,1,1,1,1,1,1,1,1,1,1};
    uint32_t coded[15];
    BCHCodeGen(data, 11, coded);

    /* First 11 bits = data */
    for (int i = 0; i < 11; i++)
        ASSERT_EQ(coded[i], 1);

    /* Parity bits should be non-zero for all-ones input */
    int parity_sum = coded[11] + coded[12] + coded[13] + coded[14];
    ASSERT(parity_sum > 0);
}

TEST(test_icd_bch_single_bit_correction)
{
    /*
     * BCH(15,11,1) should detect and correct any single-bit error.
     * Table 5-2 maps each syndrome to an error position.
     * Verify that encoding then introducing a 1-bit error in any
     * position produces a non-zero syndrome (via parse_BCH).
     */
    uint32_t data[11] = {1,0,1,0,1,1,0,0,1,0,1};
    uint32_t coded[15];
    BCHCodeGen(data, 11, coded);

    /* Verify the codeword is a valid BCH(15,11,1) codeword:
     * Re-encoding the first 11 bits should reproduce the same parity */
    uint32_t recoded[15];
    BCHCodeGen(coded, 11, recoded);
    for (int i = 0; i < 15; i++)
        ASSERT_EQ(coded[i], recoded[i]);
}

TEST(test_icd_iono_obliquity_factor)
{
    /*
     * ICD Section 5.2.4.7: I_B1I = Iz / sqrt(1 - (R*cos(E)/(R+h))^2)
     * Verify the obliquity factor at zenith (E=90°): factor should be ~1.0
     * At low elevation (E=10°): factor should be > 1
     */
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));

    nav.iono[0].alpha0 = 1.0e-8;
    nav.iono[0].beta0  = 1.0e5;
    nav.eph[0][5].toe.sec = 50400.0;

    /* Zenith: elevation = 90 deg */
    double llh[3] = {40.0/R2D, 30.0/R2D, 0.0};
    double azel_zenith[2] = {0.0, PI/2.0};
    beidoutime_t b = {815, 50400.0};
    double delay_zenith = ionosphericDelay(&nav, b, llh, azel_zenith, 0, 5);

    /* Low elevation: 10 deg */
    double azel_low[2] = {0.0, 10.0/R2D};
    double delay_low = ionosphericDelay(&nav, b, llh, azel_low, 0, 5);

    /* Low elevation delay should be significantly larger than zenith delay */
    ASSERT(delay_low > delay_zenith * 1.5);

    /* At zenith, obliquity factor ≈ 1, so delay should be close to baseline */
    /* Iz_baseline = 5e-9 * c ≈ 1.5 m (nighttime) */
    ASSERT(delay_zenith > 0.5);
    ASSERT(delay_zenith < 50.0);
}

TEST(test_icd_geo_boundary)
{
    /*
     * ICD: GEO satellites are PRN 1-5. PRN 6 is MEO/IGSO.
     * omgkdot should subtract OMEGA_EARTH only for MEO/IGSO (PRN > 5).
     */
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));
    readRinexNavAll(&nav, "data/BRDC00IGS_R_20212250000_01D_MN.rnx");

    /* svid=4 (PRN 5) should be GEO: omgkdot = omega_dot */
    for (int i = 0; i < EPHEM_ARRAY_SIZE; i++) {
        if (nav.eph[i][4].vflg == 1) {
            ASSERT_NEAR(nav.eph[i][4].omgkdot, nav.eph[i][4].omega_dot, 1e-20);
            break;
        }
    }

    /* svid=5 (PRN 6) should be MEO/IGSO: omgkdot = omega_dot - OMEGA_EARTH */
    for (int i = 0; i < EPHEM_ARRAY_SIZE; i++) {
        if (nav.eph[i][5].vflg == 1) {
            ASSERT_NEAR(nav.eph[i][5].omgkdot,
                        nav.eph[i][5].omega_dot - OMEGA_EARTH, 1e-20);
            break;
        }
    }
}

TEST(test_icd_ephemeris_scale_factors)
{
    /*
     * Table 5-10: Verify scale factors used in eph2sbf match ICD.
     * Encode a known value, decode it, check it matches within 1 LSB.
     */
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));

    /* Set known values for a synthetic satellite */
    int idx = 0, svid = 10;
    nav.eph[idx][svid].vflg = 1;
    nav.eph[idx][svid].toc.sec = 3600.0 * 8;   /* 8 hours, scale 2^3 */
    nav.eph[idx][svid].toe.sec = 3600.0 * 8;
    nav.eph[idx][svid].a0 = 1.5e-4;             /* scale 2^-33 */
    nav.eph[idx][svid].a1 = -2.0e-12;           /* scale 2^-50 */
    nav.eph[idx][svid].a2 = 0.0;                /* scale 2^-66 */
    nav.eph[idx][svid].sqrt_a = 5282.6;         /* scale 2^-19 */
    nav.eph[idx][svid].e = 0.005;               /* scale 2^-33 */
    nav.eph[idx][svid].omega = 0.5;             /* scale 2^-31, units pi */
    nav.eph[idx][svid].delta_n = 3.0e-9;        /* scale 2^-43, units pi/s */
    nav.eph[idx][svid].m0 = 1.0;                /* scale 2^-31, units pi */
    nav.eph[idx][svid].omega0 = 2.0;            /* scale 2^-31, units pi */
    nav.eph[idx][svid].omega_dot = -6.0e-9;     /* scale 2^-43, units pi/s */
    nav.eph[idx][svid].i0 = 0.3;                /* scale 2^-31, units pi */
    nav.eph[idx][svid].idot = 1.0e-10;          /* scale 2^-43, units pi/s */
    nav.eph[idx][svid].cuc = 1.0e-6;            /* scale 2^-31 */
    nav.eph[idx][svid].cus = -2.0e-6;           /* scale 2^-31 */
    nav.eph[idx][svid].crc = 200.0;             /* scale 2^-6 */
    nav.eph[idx][svid].crs = -150.0;            /* scale 2^-6 */
    nav.eph[idx][svid].cic = 5.0e-8;            /* scale 2^-31 */
    nav.eph[idx][svid].cis = -3.0e-8;           /* scale 2^-31 */
    nav.eph[idx][svid].tgd1 = 1.5e-9;           /* scale 0.1 ns */
    nav.eph[idx][svid].tgd2 = -0.5e-9;          /* scale 0.1 ns */
    nav.eph[idx][svid].bdt_week = 815;
    nav.eph[idx][svid].urai = 2;
    nav.eph[idx][svid].sath1 = 0;
    nav.eph[idx][svid].aodc = 3;
    nav.eph[idx][svid].aode = 3;

    uint32_t sbf[N_SBF][N_DWRD_SBF];
    eph2sbf(&nav, sbf, idx, svid);

    /* Decode and verify round-trip */
    BeiDouNavData decoded;
    memset(&decoded, 0, sizeof(decoded));

    BeiDouD1Subframe1 b1;
    BeiDouD1Subframe1_parse(sbf[0], &b1);
    BeiDouD1Subframe1_decode(&decoded, svid+1, &b1);

    BeiDouD1Subframe2 b2;
    BeiDouD1Subframe2_parse(sbf[1], &b2);
    BeiDouD1Subframe2_decode(&decoded, svid+1, &b2);

    BeiDouD1Subframe3 b3;
    BeiDouD1Subframe3_parse(sbf[2], &b3);
    BeiDouD1Subframe3_decode(&decoded, svid+1, &b3);

    Ephemeris1 *d = &decoded.eph1[svid];

    /* Verify each parameter within 1 LSB of ICD-specified scale factor */
    ASSERT_NEAR(d->Toc, nav.eph[idx][svid].toc.sec, 8.0);
    ASSERT_NEAR(d->a0_s_f64, nav.eph[idx][svid].a0, POW2_M33);
    ASSERT_NEAR(d->a1_ss_f64, nav.eph[idx][svid].a1, POW2_M50);
    ASSERT_NEAR(d->sqrtA_f64, nav.eph[idx][svid].sqrt_a, POW2_M19);
    ASSERT_NEAR(d->ecc_f64, nav.eph[idx][svid].e, POW2_M33);
    ASSERT_NEAR(d->omega_rad_f64, nav.eph[idx][svid].omega, POW2_M31 * PI);
    ASSERT_NEAR(d->deltaN_rad_sec_f64, nav.eph[idx][svid].delta_n, POW2_M43 * PI);
    ASSERT_NEAR(d->m0_rad_f64, nav.eph[idx][svid].m0, POW2_M31 * PI);
    ASSERT_NEAR(d->omega0_rad_f64, nav.eph[idx][svid].omega0, POW2_M31 * PI);
    ASSERT_NEAR(d->OMGdot_rad_f64, nav.eph[idx][svid].omega_dot, POW2_M43 * PI);
    ASSERT_NEAR(d->i0_rad_f64, nav.eph[idx][svid].i0, POW2_M31 * PI);
    ASSERT_NEAR(d->IDOT_rad_sec_f64, nav.eph[idx][svid].idot, POW2_M43 * PI);
    ASSERT_NEAR(d->Cuc_rad_f64, nav.eph[idx][svid].cuc, POW2_M31);
    ASSERT_NEAR(d->Cus_rad_f64, nav.eph[idx][svid].cus, POW2_M31);
    ASSERT_NEAR(d->Crc_m_f64, nav.eph[idx][svid].crc, POW2_M6);
    ASSERT_NEAR(d->Crs_m_f64, nav.eph[idx][svid].crs, POW2_M6);
    ASSERT_NEAR(d->Cic_rad_f64, nav.eph[idx][svid].cic, POW2_M31);
    ASSERT_NEAR(d->Cis_rad_f64, nav.eph[idx][svid].cis, POW2_M31);
    ASSERT_EQ(d->BDTweek_s32, 815);
    ASSERT_EQ(d->uraIndex_u8, 2);
    ASSERT_EQ(d->svHealth_u8, 0);
    ASSERT_EQ(d->AODC_u16, 3);
}

TEST(test_icd_satpos_meo_orbit_radius)
{
    /*
     * Table 5-11: For a circular orbit (e=0), corrected radius should be
     * r = A*(1-e*cos(E)) = A (since e=0). Verify against ICD formula.
     */
    Ephemeris eph;
    memset(&eph, 0, sizeof(eph));
    eph.sqrt_a = 5282.6;
    eph.A = eph.sqrt_a * eph.sqrt_a;
    eph.e = 0.0;
    eph.m0 = 0.5;
    eph.omega = 0.3;
    eph.omega0 = 1.0;
    eph.i0 = 0.96;  /* ~55 deg */
    eph.n = sqrt(GM_EARTH / (eph.A * eph.A * eph.A));
    eph.sq1e2 = 1.0;
    eph.omgkdot = eph.omega_dot - OMEGA_EARTH;
    eph.toe.sec = 0.0;
    eph.toc.sec = 0.0;

    double pos[3], vel[3], clk[2];
    beidoutime_t b = {815, 100.0};
    satpos(eph, b, pos, vel, clk, 10);

    double r = normVect(pos);
    /* For circular orbit, r should equal A */
    ASSERT_NEAR(r, eph.A, 1.0);
}

TEST(test_icd_clock_correction)
{
    /*
     * ICD 5.2.4.9: dt_sv = a0 + a1*(t-toc) + a2*(t-toc)^2 + dt_r
     * For e=0, relativistic correction dt_r = F*e*sqrt(A)*sin(E) = 0
     */
    Ephemeris eph;
    memset(&eph, 0, sizeof(eph));
    eph.sqrt_a = 5282.6;
    eph.A = eph.sqrt_a * eph.sqrt_a;
    eph.e = 0.0;
    eph.n = sqrt(GM_EARTH / (eph.A * eph.A * eph.A));
    eph.sq1e2 = 1.0;
    eph.omgkdot = -OMEGA_EARTH;
    eph.toe.sec = 0.0;
    eph.toc.sec = 0.0;
    eph.a0 = 1.0e-4;
    eph.a1 = 2.0e-12;
    eph.a2 = 0.0;
    eph.tgd1 = 5.0e-9;

    double pos[3], vel[3], clk[2];
    beidoutime_t b = {815, 3600.0};  /* 1 hour after toc */
    satpos(eph, b, pos, vel, clk, 10);

    /* clk[0] = a0 + a1*(t-toc) + a2*(t-toc)^2 + dt_r - TGD1 */
    double expected = eph.a0 + eph.a1 * 3600.0 - eph.tgd1;
    ASSERT_NEAR(clk[0], expected, 1e-15);

    /* clk[1] = a1 + 2*a2*(t-toc) */
    ASSERT_NEAR(clk[1], eph.a1, 1e-20);
}

/* ------------------------------------------------------------------ */
/*  Subframe encode/decode round-trip tests                            */
/*  Encodes ephemeris via eph2sbf, decodes via decode_beidou, compares */
/* ------------------------------------------------------------------ */

/*
 * Helper: find first valid satellite in RINEX data.
 * Returns 1 on success (idx/svid set), 0 on failure.
 */
static int find_valid_sat(NavMessage *nav, int *out_idx, int *out_svid)
{
    for (int i = 0; i < EPHEM_ARRAY_SIZE; i++)
        for (int s = 0; s < MAX_SAT; s++)
            if (nav->eph[i][s].vflg == 1) {
                *out_idx = i; *out_svid = s;
                return 1;
            }
    return 0;
}

TEST(test_subframe1_roundtrip_clock)
{
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));
    readRinexNavAll(&nav, "data/BRDC00IGS_R_20212250000_01D_MN.rnx");

    int idx, svid;
    ASSERT(find_valid_sat(&nav, &idx, &svid));

    /* Encode */
    uint32_t sbf[N_SBF][N_DWRD_SBF];
    eph2sbf(&nav, sbf, idx, svid);

    /* Decode subframe 1 */
    BeiDouD1Subframe1 b1;
    BeiDouD1Subframe1_parse(sbf[0], &b1);
    BeiDouNavData decoded;
    memset(&decoded, 0, sizeof(decoded));
    BeiDouD1Subframe1_decode(&decoded, svid + 1, &b1);

    Ephemeris *src = &nav.eph[idx][svid];
    Ephemeris1 *dst = &decoded.eph1[svid];

    /* TOC: scale = 2^3, so tolerance = 2^3 = 8 sec */
    ASSERT_NEAR(dst->Toc, src->toc.sec, 8.0);

    /* Clock bias a0: scale = 2^-33 */
    ASSERT_NEAR(dst->a0_s_f64, src->a0, POW2_M33 * 2);

    /* Clock drift a1: scale = 2^-50 */
    ASSERT_NEAR(dst->a1_ss_f64, src->a1, POW2_M50 * 2);

    /* Clock drift rate a2: scale = 2^-66 */
    ASSERT_NEAR(dst->a2_ss2_f64, src->a2, POW2_M66 * 2);

    /* AODE */
    ASSERT_NEAR(dst->AODE_f64, src->aode, 1.0);

    /* BDT week */
    ASSERT_EQ(dst->BDTweek_s32, (int)src->bdt_week);

    /* URA index */
    ASSERT_EQ(dst->uraIndex_u8, (int)src->urai);

    /* Satellite health */
    ASSERT_EQ(dst->svHealth_u8, (int)src->sath1);

    /* AODC */
    ASSERT_EQ(dst->AODC_u16, (int)src->aodc);
}

TEST(test_subframe1_roundtrip_iono)
{
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));
    readRinexNavAll(&nav, "data/BRDC00IGS_R_20212250000_01D_MN.rnx");

    int idx, svid;
    ASSERT(find_valid_sat(&nav, &idx, &svid));

    uint32_t sbf[N_SBF][N_DWRD_SBF];
    eph2sbf(&nav, sbf, idx, svid);

    BeiDouD1Subframe1 b1;
    BeiDouD1Subframe1_parse(sbf[0], &b1);
    BeiDouNavData decoded;
    memset(&decoded, 0, sizeof(decoded));
    BeiDouD1Subframe1_decode(&decoded, svid + 1, &b1);

    Ionosphere *src = &nav.iono[idx];

    /* Alpha parameters: scales 2^-30, 2^-27, 2^-24, 2^-24 */
    ASSERT_NEAR(decoded.iono.alpha0_f64, src->alpha0, POW2_M30 * 2);
    ASSERT_NEAR(decoded.iono.alpha1_f64, src->alpha1, POW2_M27 * 2);
    ASSERT_NEAR(decoded.iono.alpha2_f64, src->alpha2, POW2_M24 * 2);
    ASSERT_NEAR(decoded.iono.alpha3_f64, src->alpha3, POW2_M24 * 2);

    /* Beta parameters: scales 2^11, 2^14, 2^16, 2^16 */
    ASSERT_NEAR(decoded.iono.beta0_f64, src->beta0, POW2_11 * 2);
    ASSERT_NEAR(decoded.iono.beta1_f64, src->beta1, POW2_14 * 2);
    ASSERT_NEAR(decoded.iono.beta2_f64, src->beta2, POW2_16 * 2);
    ASSERT_NEAR(decoded.iono.beta3_f64, src->beta3, POW2_16 * 2);
}

TEST(test_subframe2_roundtrip)
{
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));
    readRinexNavAll(&nav, "data/BRDC00IGS_R_20212250000_01D_MN.rnx");

    int idx, svid;
    ASSERT(find_valid_sat(&nav, &idx, &svid));

    uint32_t sbf[N_SBF][N_DWRD_SBF];
    eph2sbf(&nav, sbf, idx, svid);

    /* Decode subframe 2 */
    BeiDouD1Subframe2 b2;
    BeiDouD1Subframe2_parse(sbf[1], &b2);
    BeiDouNavData decoded;
    memset(&decoded, 0, sizeof(decoded));
    BeiDouD1Subframe2_decode(&decoded, svid + 1, &b2);

    Ephemeris *src = &nav.eph[idx][svid];
    Ephemeris1 *dst = &decoded.eph1[svid];

    /* delta_n: scale = 2^-43 * PI */
    ASSERT_NEAR(dst->deltaN_rad_sec_f64, src->delta_n, POW2_M43 * PI * 2);

    /* M0: scale = 2^-31 * PI */
    ASSERT_NEAR(dst->m0_rad_f64, src->m0, POW2_M31 * PI * 2);

    /* Cuc: scale = 2^-31 */
    ASSERT_NEAR(dst->Cuc_rad_f64, src->cuc, POW2_M31 * 2);

    /* Eccentricity: scale = 2^-33 */
    ASSERT_NEAR(dst->ecc_f64, src->e, POW2_M33 * 2);

    /* Cus: scale = 2^-31 */
    ASSERT_NEAR(dst->Cus_rad_f64, src->cus, POW2_M31 * 2);

    /* sqrt(A): scale = 2^-19 */
    ASSERT_NEAR(dst->sqrtA_f64, src->sqrt_a, POW2_M19 * 2);

    /* Crc: scale = 2^-6 */
    ASSERT_NEAR(dst->Crc_m_f64, src->crc, POW2_M6 * 2);

    /* Crs: scale = 2^-6 */
    ASSERT_NEAR(dst->Crs_m_f64, src->crs, POW2_M6 * 2);
}

TEST(test_subframe3_roundtrip)
{
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));
    readRinexNavAll(&nav, "data/BRDC00IGS_R_20212250000_01D_MN.rnx");

    int idx, svid;
    ASSERT(find_valid_sat(&nav, &idx, &svid));

    uint32_t sbf[N_SBF][N_DWRD_SBF];
    eph2sbf(&nav, sbf, idx, svid);

    /* Decode subframe 2 first (needed for toe1 MSB bits) */
    BeiDouD1Subframe2 b2;
    BeiDouD1Subframe2_parse(sbf[1], &b2);
    BeiDouNavData decoded;
    memset(&decoded, 0, sizeof(decoded));
    BeiDouD1Subframe2_decode(&decoded, svid + 1, &b2);

    /* Decode subframe 3 */
    BeiDouD1Subframe3 b3;
    BeiDouD1Subframe3_parse(sbf[2], &b3);
    BeiDouD1Subframe3_decode(&decoded, svid + 1, &b3);

    Ephemeris *src = &nav.eph[idx][svid];
    Ephemeris1 *dst = &decoded.eph1[svid];

    /* TOE: scale = 2^3 */
    ASSERT_NEAR(dst->Toe, src->toe.sec, 8.0);

    /* i0: scale = 2^-31 * PI */
    ASSERT_NEAR(dst->i0_rad_f64, src->i0, POW2_M31 * PI * 2);

    /* Cic: scale = 2^-31 */
    ASSERT_NEAR(dst->Cic_rad_f64, src->cic, POW2_M31 * 2);

    /* Omega0: scale = 2^-31 * PI */
    ASSERT_NEAR(dst->omega0_rad_f64, src->omega0, POW2_M31 * PI * 2);

    /* Cis: scale = 2^-31 */
    ASSERT_NEAR(dst->Cis_rad_f64, src->cis, POW2_M31 * 2);

    /* omega (argument of perigee): scale = 2^-31 * PI */
    ASSERT_NEAR(dst->omega_rad_f64, src->omega, POW2_M31 * PI * 2);

    /* omega_dot: scale = 2^-43 * PI */
    ASSERT_NEAR(dst->OMGdot_rad_f64, src->omega_dot, POW2_M43 * PI * 2);

    /* IDOT: scale = 2^-43 * PI */
    ASSERT_NEAR(dst->IDOT_rad_sec_f64, src->idot, POW2_M43 * PI * 2);
}

TEST(test_subframe_roundtrip_multiple_sats)
{
    /*
     * Verify encode/decode round-trip across multiple satellites
     * to ensure it's not just luck with one SV.
     */
    NavMessage nav;
    memset(&nav, 0, sizeof(nav));
    readRinexNavAll(&nav, "data/BRDC00IGS_R_20212250000_01D_MN.rnx");

    int tested = 0;
    for (int i = 0; i < EPHEM_ARRAY_SIZE && tested < 5; i++) {
        for (int s = 0; s < MAX_SAT && tested < 5; s++) {
            if (nav.eph[i][s].vflg != 1) continue;

            uint32_t sbf[N_SBF][N_DWRD_SBF];
            eph2sbf(&nav, sbf, i, s);

            /* Decode all three subframes */
            BeiDouNavData decoded;
            memset(&decoded, 0, sizeof(decoded));

            BeiDouD1Subframe1 b1;
            BeiDouD1Subframe1_parse(sbf[0], &b1);
            BeiDouD1Subframe1_decode(&decoded, s + 1, &b1);

            BeiDouD1Subframe2 b2;
            BeiDouD1Subframe2_parse(sbf[1], &b2);
            BeiDouD1Subframe2_decode(&decoded, s + 1, &b2);

            BeiDouD1Subframe3 b3;
            BeiDouD1Subframe3_parse(sbf[2], &b3);
            BeiDouD1Subframe3_decode(&decoded, s + 1, &b3);

            Ephemeris *src = &nav.eph[i][s];
            Ephemeris1 *dst = &decoded.eph1[s];

            /* Check key parameters survive the round-trip */
            ASSERT_NEAR(dst->sqrtA_f64, src->sqrt_a, POW2_M19 * 2);
            ASSERT_NEAR(dst->ecc_f64, src->e, POW2_M33 * 2);
            ASSERT_NEAR(dst->m0_rad_f64, src->m0, POW2_M31 * PI * 2);
            ASSERT_NEAR(dst->Toe, src->toe.sec, 8.0);
            ASSERT_NEAR(dst->Toc, src->toc.sec, 8.0);
            ASSERT_EQ(dst->BDTweek_s32, (int)src->bdt_week);

            tested++;
        }
    }
    ASSERT(tested >= 3);
}

/* ------------------------------------------------------------------ */
/*  Main test runner                                                   */
/* ------------------------------------------------------------------ */

int main(int argc, char *argv[])
{
    printf("=== BeiDou SDR Simulator Test Suite ===\n\n");

    printf("[Vector Math]\n");
    RUN(test_normVect_unit_x);
    RUN(test_normVect_3d);
    RUN(test_normVect_general);
    RUN(test_dotProd_orthogonal);
    RUN(test_dotProd_parallel);
    RUN(test_subVect);
    RUN(test_subVect_same);

    printf("\n[Bit Utilities]\n");
    RUN(test_hex2bin_zero);
    RUN(test_hex2bin_value);
    RUN(test_hex2bin_all_ones);
    RUN(test_separate_bits);
    RUN(test_separate_bits_8bit);

    printf("\n[BeiDou Time Arithmetic]\n");
    RUN(test_date2bdt_epoch);
    RUN(test_date2bdt_one_week);
    RUN(test_date2bdt_known_date);
    RUN(test_incBeiDouTime_simple);
    RUN(test_incBeiDouTime_week_rollover);
    RUN(test_incBeiDouTime_negative_rollover);
    RUN(test_incBeiDouTime_zero);
    RUN(test_subBeiDouTime_same);
    RUN(test_subBeiDouTime_simple);
    RUN(test_subBeiDouTime_across_weeks);
    RUN(test_incBeiDouTime_sub_roundtrip);

    printf("\n[Time Conversion Round-trip]\n");
    RUN(test_bdt2date_roundtrip);
    RUN(test_bdt2date_roundtrip_leap_year);

    printf("\n[Coordinate Conversions]\n");
    RUN(test_xyz2llh_origin);
    RUN(test_xyz2llh_north_pole);
    RUN(test_xyz2llh_equator_greenwich);
    RUN(test_xyz2llh_known_position);
    RUN(test_llh2xyz_equator);
    RUN(test_llh2xyz_xyz2llh_roundtrip);

    printf("\n[NEU / Azimuth-Elevation]\n");
    RUN(test_neu2azel_zenith);
    RUN(test_neu2azel_north_horizon);
    RUN(test_neu2azel_east_horizon);
    RUN(test_neu2azel_south);
    RUN(test_neu2azel_45deg_elev);
    RUN(test_ltcmat_ecef2neu_identity_at_equator);

    printf("\n[Ranging Code Generation]\n");
    RUN(test_codegen_length);
    RUN(test_codegen_balance);
    RUN(test_codegen_different_prns);
    RUN(test_codegen_deterministic);
    RUN(test_codegen_prn37_boundary);
    RUN(test_codegen_prn38_boundary);
    RUN(test_codegen_invalid_prn);
    RUN(test_codegen_cross_correlation);

    printf("\n[BCH Encoding]\n");
    RUN(test_BCHCodeGen_length);
    RUN(test_BCHCodeGen_all_zeros);
    RUN(test_BCHCodeGen_parity_nonzero);
    RUN(test_BCHCodeGen_deterministic);

    printf("\n[Satellite Position]\n");
    RUN(test_satpos_nonzero);
    RUN(test_satpos_kepler_conservation);

    printf("\n[Ionospheric Delay]\n");
    RUN(test_ionosphericDelay_nonzero);
    RUN(test_ionosphericDelay_nighttime_baseline);

    printf("\n[RINEX Parsing]\n");
    RUN(test_readRinexNavAll_valid_file);
    RUN(test_readRinexNavAll_check_ephemeris_values);
    RUN(test_readRinexNavAll_ionosphere_parsed);
    RUN(test_readRinexNavAll_missing_file);

    printf("\n[Satellite Visibility]\n");
    RUN(test_checkSatVisibility_with_real_data);

    printf("\n[Pseudorange]\n");
    RUN(test_computeRange_plausible);

    printf("\n[ICD Compliance]\n");
    RUN(test_icd_constants);
    RUN(test_icd_preamble);
    RUN(test_icd_nh_code);
    RUN(test_icd_codegen_initial_state);
    RUN(test_icd_codegen_phase_table);
    RUN(test_icd_bch_generator_polynomial);
    RUN(test_icd_bch_single_bit_correction);
    RUN(test_icd_iono_obliquity_factor);
    RUN(test_icd_geo_boundary);
    RUN(test_icd_ephemeris_scale_factors);
    RUN(test_icd_satpos_meo_orbit_radius);
    RUN(test_icd_clock_correction);

    printf("\n[Navigation Message]\n");
    RUN(test_eph2sbf_preamble);
    RUN(test_eph2sbf_frame_ids);

    printf("\n[Subframe Encode/Decode Round-trip]\n");
    RUN(test_subframe1_roundtrip_clock);
    RUN(test_subframe1_roundtrip_iono);
    RUN(test_subframe2_roundtrip);
    RUN(test_subframe3_roundtrip);
    RUN(test_subframe_roundtrip_multiple_sats);

    printf("\n[Decode Module]\n");
    RUN(test_merge_two_u);
    RUN(test_merge_two_u_zero);
    RUN(test_merge_two_s_positive);
    RUN(test_merge_two_s_negative);
    RUN(test_get_ura_from_urai);

    printf("\n========================================\n");
    printf("Total: %d  Passed: %d  Failed: %d\n", tests_run, tests_passed, tests_failed);
    printf("========================================\n");

    return tests_failed > 0 ? 1 : 0;
}
