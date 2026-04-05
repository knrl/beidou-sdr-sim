/*------------------------------------------------------------------------------
*
* @author: Mehmet Kaan Erol
*
------------------------------------------------------------------------------*/

#ifndef BEIDOU_SUBFRAME_H
#define BEIDOU_SUBFRAME_H

#include <time.h>
#include "beidou_nav.h"

#define exp2_3      8.0
#define exp2_11     2048
#define exp2_14     16384
#define exp2_16     65536
#define exp2_12     4096
#define exp2_n6     0.015625
#define exp2_n11    0.00048828125
#define exp2_n19    0.0000019073486328125
#define exp2_n20    0.00000095367431640625
#define exp2_n21    0.000000476837158203125
#define exp2_n23    0.00000011920928955078125
#define exp2_n24    0.000000059604644775390625
#define exp2_n27    0.000000007450580596923828125
#define exp2_n30    0.000000000931322574615478515625
#define exp2_n31    0.0000000004656612873077392578125
#define exp2_n33    1.16415321826934814453e-10
#define exp2_n38    3.63797880709171295166e-12
#define exp2_n43    1.13686837721616029739e-13
#define exp2_n50    8.88178419700125232338e-16
#define exp2_n66    1.35525271560688054250e-20
#define exp1_n1     0.1
#define exp1_n9     1e-9

typedef struct {
    time_t time;
    double sec;
} gtime_t;

uint32_t merge_two_u(uint32_t, uint32_t, int);
int32_t merge_two_s(int32_t, uint32_t, int);
double get_ura_from_urai(uint8_t);
gtime_t epoch2time(const double *);
gtime_t bdt2time(int, double);
gtime_t bdt2gpst(gtime_t, double);

typedef union{
    struct{
        uint32_t parity_bits        : 4;    // parity bits
        uint32_t sow_msb            : 8;    // seconds of week
        uint32_t fraid              : 3;    // frame id
        uint32_t rev                : 4;    // reserved
        uint32_t pre                : 11;   // preamble
        uint32_t pad                : 2;    // padding
    };

    uint32_t word;
} Word1;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        uint32_t sqrt_a_msb     : 2;
        uint32_t pnum           : 7;
        uint32_t rev            : 1;
        uint32_t sow_lsb        : 12;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word2;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        uint32_t urai           : 4;    // user range accuracy index
        uint32_t aodc           : 5;    // age of data, clock
        uint32_t sath1          : 1;    // autonomous satellite health flag
        uint32_t sow_lsb        : 12;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word2_s1;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        uint32_t toc_msb        : 9;
        uint32_t wn             : 13;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word3_s1;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t tgd2_msb        : 4;
        int32_t tgd1            : 10;
        uint32_t toc_lsb        : 8;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word4_s1;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t alpha1          : 8;
        int32_t alpha0          : 8;   
        uint32_t tgd2_lsb       : 6;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word5_s1;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t beta0_msb       : 6;
        int32_t alpha3          : 8;
        int32_t alpha2          : 8;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word6_s1;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t beta3_msb       : 4;
        int32_t beta2           : 8;
        int32_t beta1           : 8;
        uint32_t beta0_lsb      : 2;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word7_s1;

typedef union{ 
    struct{
        uint32_t parity_bits    : 8;
        int32_t a0_msb          : 7;    // satellite clock bias
        int32_t a2              : 11;
        uint32_t beta3_lsb      : 4;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word8_s1;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t a1_msb          : 5;    // satellite clock rate
        uint32_t a0_lsb         : 17;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word9_s1;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        uint32_t aode           : 5;    // age of data, ephemeris
        uint32_t a1_lsb         : 17;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word10_s1;

// SUBFRAME 1
typedef struct{
    Word1 word1;
    Word2_s1 word2;
    Word3_s1 word3;
    Word4_s1 word4;
    Word5_s1 word5;
    Word6_s1 word6;
    Word7_s1 word7;
    Word8_s1 word8;
    Word9_s1 word9;
    Word10_s1 word10;
} BeiDouD1Subframe1;

void BeiDouD1Subframe1_parse(uint32_t *word, BeiDouD1Subframe1 *);
void BeiDouD1Subframe1_decode(BeiDouNavData *, uint8_t, BeiDouD1Subframe1 *);

// SUBFRAME 2
extern uint32_t toe1_s2;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t delta_n_msb     : 10;
        uint32_t sow_lsb        : 12;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word2_s2;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t cuc_msb         : 16;
        uint32_t delta_n_lsb    : 6;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word3_s2;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t m0_msb          : 20;
        uint32_t cuc_lsb        : 2;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word4_s2;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        uint32_t e_msb          : 10;
        uint32_t m0_lsb         : 12;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word5_s2;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        uint32_t e_lsb          : 22;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word6_s2;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t crc_msb         : 4;
        int32_t cus             : 18;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word7_s2;

typedef union { 
    struct{
        uint32_t parity_bits    : 8;
        int32_t crs_msb         : 8;
        uint32_t crc_lsb        : 14;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word8_s2;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        uint32_t sqrt_a_msb     : 12;
        uint32_t crs_lsb        : 10;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word9_s2;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        uint32_t toe            : 2;
        uint32_t sqrt_a_lsb     : 20;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word10_s2;

typedef struct{
    Word1 word1;
    Word2_s2 word2;
    Word3_s2 word3;
    Word4_s2 word4;
    Word5_s2 word5;
    Word6_s2 word6;
    Word7_s2 word7;
    Word8_s2 word8;
    Word9_s2 word9;
    Word10_s2 word10;
} BeiDouD1Subframe2;

void BeiDouD1Subframe2_parse(uint32_t *word, BeiDouD1Subframe2 *);
void BeiDouD1Subframe2_decode(BeiDouNavData *, uint8_t, BeiDouD1Subframe2 *);

// SUBFRAME 3
typedef union{
    struct{
        uint32_t parity_bits    : 8;
        uint32_t toe_msb        : 10; // * : These are data bits next to MSBs and before LSBs.
        uint32_t sow_lsb        : 12;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word2_s3;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t i0_msb          : 17;
        uint32_t toe_lsb        : 5;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word3_s3;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t cic_msb         : 7;
        uint32_t i0_lsb         : 15;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word4_s3;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t omega_msb      : 11;
        uint32_t cic_lsb        : 11;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word5_s3;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t cis_msb         : 9;
        uint32_t omega_lsb      : 13;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word6_s3;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t idot_msb        : 13;
        uint32_t cis_lsb        : 9;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word7_s3;

typedef union{ 
    struct{
        uint32_t parity_bits    : 8;
        int32_t omega0_msb      : 21;
        uint32_t idot_lsb       : 1;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word8_s3;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        int32_t w_msb           : 11;
        uint32_t omega0_lsb     : 11;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word9_s3;

typedef union{
    struct{
        uint32_t parity_bits    : 8;
        uint32_t rev            : 1;
        uint32_t w_lsb          : 21;
        uint32_t pad            : 2;
    };

    uint32_t word;
} Word10_s3;

typedef struct{
    Word1 word1;
    Word2_s3 word2;
    Word3_s3 word3;
    Word4_s3 word4;
    Word5_s3 word5;
    Word6_s3 word6;
    Word7_s3 word7;
    Word8_s3 word8;
    Word9_s3 word9;
    Word10_s3 word10;
} BeiDouD1Subframe3;

void BeiDouD1Subframe3_parse(uint32_t *word, BeiDouD1Subframe3 *);
void BeiDouD1Subframe3_decode(BeiDouNavData *, uint8_t, BeiDouD1Subframe3 *);

#endif // BEIDOU_SUBFRAME_H
