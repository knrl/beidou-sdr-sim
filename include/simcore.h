#ifndef SIMCORE_H
#define SIMCORE_H

#include <stdint.h>

extern int32_t sinTable512[];
extern int32_t cosTable512[];

#define FLOAT_CARR_PHASE 							  // For RKT simulation. Higher computational load, but smoother carrier phase.

#define TRUE	  		   1
#define FALSE			   0

#define MAX_CHAR 		   100  					  // Maximum length of a line in a text file (RINEX, motion)
#define MAX_SAT 		   60   					  // Maximum number of satellites in RINEX file
#define MAX_CHAN 		   16   					  // Maximum number of channels we simulate

#ifndef USER_MOTION_SIZE 							  // Maximum number of user motion points
#define USER_MOTION_SIZE   3000 					  // max duration at 10Hz
#endif

#define STATIC_MAX_DURATION 86400 					  // Maximum duration for static mode (second)
#define N_SBF 			   5 					      // Number of subframes		  
#define N_DWRD_SBF 		   10						  // Number of words per subframe
#define N_DWRD 			   ((N_SBF + 1) * N_DWRD_SBF) // Subframe word buffer size
#define WORD_BIT_LEN       30

/*! \brief C/A code sequence length */
#define RC_SEQ_LEN 	       2046

#define SECONDS_IN_WEEK    604800.0
#define SECONDS_IN_HALF_WEEK 302400.0
#define SECONDS_IN_DAY 	   86400.0
#define SECONDS_IN_HOUR    3600.0
#define SECONDS_IN_MINUTE  60.0

#define POW2_3      	   8.0
#define POW2_11     	   2048
#define POW2_14     	   16384
#define POW2_16     	   65536
#define POW2_12     	   4096
#define POW2_M6     	   0.015625
#define POW2_M11    	   0.00048828125
#define POW2_M19    	   0.0000019073486328125
#define POW2_M20    	   0.00000095367431640625
#define POW2_M21    	   0.000000476837158203125
#define POW2_M23    	   0.00000011920928955078125
#define POW2_M24    	   0.000000059604644775390625
#define POW2_M27    	   0.000000007450580596923828125
#define POW2_M30    	   0.000000000931322574615478515625
#define POW2_M31    	   0.0000000004656612873077392578125
#define POW2_M33    	   1.16415321826934814453e-10
#define POW2_M38    	   3.63797880709171295166e-12
#define POW2_M43    	   1.13686837721616029739e-13
#define POW2_M50    	   8.88178419700125232338e-16
#define POW2_M66    	   1.35525271560688054250e-20
#define POW10_M1    	   0.1
#define POW10_M9    	   1e-9

/*! \brief Conventional values employed in BeiDou ephemeris model (ICD-GPS-200) */
#define GM_EARTH 		   3.986004418e14
#define OMEGA_EARTH 	   7.292115e-5                // rad per sec
#define PI 				   3.14159265358979323846

// CGCS2000 = Chinese Geodetic Coordinate System 2000
#define CGCS2000_RADIUS    6378137.0
#define WGS_ECCENTRICITY   0.0818191908426            // Earth’s Second Eccentricity
#define WGS_ECCENTRICITY_SQR 6.739496742276486e-3     // Earth’s Second Eccentricity Squared
#define CGCS2000_F_GTR	   -4.442807309e-10		      // F = -2*sqrt(mu)/c^2 (BeiDou CGCS2000)

#define R2D 			   57.2957795131

#define SPEED_OF_LIGHT 	   2.99792458e8
#define LAMBDA_B1 	       (2.99792458e8/1561.098e6)  // (SPEED_OF_LIGHT / CARR_FREQ)

/*! \brief BEIDOU B1 Carrier frequency */
#define CARR_FREQ 		   1561.098e6				  // Carrier frequency
#define CODE_FREQ 		   2.046e6                    // Ranging Code chipping rate
#define CARR_TO_CODE       (1.0/763.0)                // CARR_FREQ / CODE_FREQ 

/*! \brief Sampling data format */
#define SC01 			   (1)
#define SC08 			   (8)
#define SC16 			   (16)

#define EPHEM_ARRAY_SIZE   (24)		  // for daily BeiDou broadcast ephemers file (brdc)
#define PREAMBLE 		   1810       // BeiDou preamble
#define BCH_CORRECT_CODE_LEN (4)

#endif // SIMCORE_H
