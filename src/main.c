#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <math.h>
#include <time.h>

#include "include/beidousim.h"
#include "include/util.h"

#include "decode_beidou/include/beidou_subframe.h"

static int ionoDisable = FALSE;

// Box-Muller transform for Gaussian noise generation
static double gaussrand(void)
{
	static int have_spare = 0;
	static double spare;
	if (have_spare) {
		have_spare = 0;
		return spare;
	}
	have_spare = 1;
	double u, v, s;
	do {
		u = ((double)rand() / RAND_MAX) * 2.0 - 1.0;
		v = ((double)rand() / RAND_MAX) * 2.0 - 1.0;
		s = u * u + v * v;
	} while (s >= 1.0 || s == 0.0);
	s = sqrt(-2.0 * log(s) / s);
	spare = v * s;
	return u * s;
}

/* !\brief generate the Ranging code sequence for a given Satellite Vehicle PRN
 *  \param[in] prn PRN number of the Satellite Vehicle
 *  \param[out] rc integer array of 2046 bytes
 */
void codegen(int *rc, int prn)
{
   if(prn < 1 || prn > 60)
        return;

	// phase1 for svid <= 37
	uint8_t phase1 [][2] = {{1, 3},{1,4},{1, 5},{1 ,6},{1, 8},{1, 9},{1,10},
							{1,11},{2,7},{3, 4},{3, 5},{3, 6},{3, 8},{3, 9},{3,10},
							{3,11},{4,5},{4, 6},{4, 8},{4, 9},{4,10},{4,11},{5, 6},
							{5, 8},{5,9},{5,10},{5,11},{6, 8},{6, 9},{6,10},
							{6,11},{8,9},{8,10},{8,11},{9,10},{9,11},{10,11}};

	// phase2 for svid > 37
    uint8_t phase2 [][3] = {{1,2, 7},{1,3, 4},{1,3,6},{1,3, 8},{1,3,10},
							{1,3,11},{1,4, 5},{1,4,9},{1,5, 6},{1,5, 8},
							{1,5,10},{1,5,11},{1,6,9},{1,8, 9},{1,9,10},
							{1,9,11},{2,3, 7},{2,5,7},{2,7, 9},{3,4, 5},
    						{3,4, 9},{3,5, 6},{3,5,8},{3,5,10},{3,5,11},{3,6,9}};

	uint8_t code[RC_SEQ_LEN] = { 0 };
	uint8_t r1[11] = {0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0};
	uint8_t r2[11] = {0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0};

	for (int j=0;j<RC_SEQ_LEN;j++)
	{
		if (prn <= 37)
		{
			code[j] = r1[10] ^ r2[phase1[prn-1][0]-1] ^ r2[phase1[prn-1][1]-1];
		}
		else
		{
			code[j] = r1[10] ^ r2[phase2[prn-38][0]-1] ^ r2[phase2[prn-38][1]-1] ^ r2[phase2[prn-38][2]-1];
		}
		
		r1[10]  = r1[0] ^ r1[6] ^ r1[7] ^ r1[8] ^ r1[9] ^ r1[10];
		r2[10]  = r2[0] ^ r2[1] ^ r2[2] ^ r2[3] ^ r2[4] ^ r2[7] ^ r2[8] ^ r2[10];

		uint8_t c1 = r1[10], c2 = r2[10];
		for (int i=10; i>0; i--) 
		{
			r1[i] = r1[i-1];
			r2[i] = r2[i-1];
		}
		r1[0] = c1;
		r2[0] = c2;
	}

	for (int i=0;i<RC_SEQ_LEN;i++)
	{
		rc[i] = code[i] * 2 - 1;
	}
}

/*! \brief Convert a UTC date into a BeiDou date
 *  \param[in] t input date in UTC form
 *  \param[out] g output date in BeiDou form
 */
void date2bdt(const datetime_t *t, beidoutime_t *b)
{
	int doy[12] = {0,31,59,90,120,151,181,212,243,273,304,334};
	int ye,de,lpdays = 0;
	ye = t->y - 2006;

	// Compute the number of leap days since Jan 1, 2006.
	// Leap years after 2006: 2008, 2012, 2016, ...  (year%4==0)
	lpdays = t->y/4 - 501;  // 2006/4 = 501, so this counts leap years since 2006
	if ((t->y % 4) == 0 && t->m <= 2)
		lpdays--;  // haven't passed this year's Feb 29 yet

	// Compute the number of days elapsed since Jan 1/Jan 1, 2006.
	de = ye*365 + doy[t->m-1] + t->d + lpdays - 1;

	// Convert time to BeiDou weeks and seconds.
	b->week = de / 7;
	b->sec = (double)(de%7)*SECONDS_IN_DAY + t->hh*SECONDS_IN_HOUR 
		+ t->mm*SECONDS_IN_MINUTE + t->sec;
}

void bdt2date(const beidoutime_t *b, datetime_t *t)
{
	// Convert Julian day number to calendar date
	// BDT epoch (Jan 1, 2006) has JDN = 2453737; the old value 2444245 was the GPS epoch
	int c = (int)(7*b->week + floor(b->sec/SECONDS_IN_DAY)+2453737.0) + 1537;
	int d = (int)((c-122.1)/365.25);
	int e = 365*d + d/4;
	int f = (int)((c-e)/30.6001);

	t->d = c - e - (int)(30.6001*f);
	t->m = f - 1 - 12*(f/14);
	t->y = d - 4715 - ((7 + t->m)/10);

	t->hh = ((int)(b->sec/SECONDS_IN_HOUR))%24;
	t->mm = ((int)(b->sec/SECONDS_IN_MINUTE))%60;
	t->sec = b->sec - 60.0*floor(b->sec/60.0);
}

/*! \brief Compute Subframe from Ephemeris
 *  \param[in] eph Ephemeris of given SV
 *  \param[out] sbf Array of five sub-frames, 10 int32_t words each
 */
void eph2sbf(const NavMessage *navmssg, uint32_t sbf[N_SBF][N_DWRD_SBF], int index_eph, int svid)
{
	uint32_t sbf4_page18_svId = 56UL;
	uint32_t dataId 		= 1UL, fraid = 0, pnum = 0;

    uint32_t toc 			= (uint32_t)(navmssg->eph[index_eph][svid].toc.sec/POW2_3);
	int32_t a0  			= (int32_t)(navmssg->eph[index_eph][svid].a0/POW2_M33);
	int32_t a1  			= (int32_t)(navmssg->eph[index_eph][svid].a1/POW2_M50);
	int32_t a2  			= (int32_t)(navmssg->eph[index_eph][svid].a2/POW2_M66);
    uint32_t aode 			= (uint32_t)(navmssg->eph[index_eph][svid].aode);
    int32_t wn 				= (int32_t)(navmssg->eph[index_eph][svid].bdt_week);
    int32_t urai 			= (int32_t)(navmssg->eph[index_eph][svid].urai);
    int32_t sath1 			= (int32_t)(navmssg->eph[index_eph][svid].sath1);
	int32_t tgd1 			= (int32_t)(navmssg->eph[index_eph][svid].tgd1/POW10_M1/POW10_M9);
	int32_t tgd2 			= (int32_t)(navmssg->eph[index_eph][svid].tgd2/POW10_M1/POW10_M9);
    int32_t sow 			= navmssg->eph[index_eph][svid].toe.sec + index_eph * 30; 	//  There is no sow parameter in rinex file.
	uint32_t aodc 			= (uint32_t)(navmssg->eph[index_eph][svid].aodc);
	int32_t deltan 			= (int32_t)(navmssg->eph[index_eph][svid].delta_n/POW2_M43/PI);
	int32_t cuc 			= (int32_t)(navmssg->eph[index_eph][svid].cuc/POW2_M31);
	int32_t cus 			= (int32_t)(navmssg->eph[index_eph][svid].cus/POW2_M31);
	int32_t cic 			= (int32_t)(navmssg->eph[index_eph][svid].cic/POW2_M31);
	int32_t cis 			= (int32_t)(navmssg->eph[index_eph][svid].cis/POW2_M31);
	int32_t crc 			= (int32_t)(navmssg->eph[index_eph][svid].crc/POW2_M6);
	int32_t crs 			= (int32_t)(navmssg->eph[index_eph][svid].crs/POW2_M6);

	uint32_t ecc 			= (uint32_t)(navmssg->eph[index_eph][svid].e/POW2_M33);
	uint32_t sqrta 			= (uint32_t)(navmssg->eph[index_eph][svid].sqrt_a/POW2_M19);
	int32_t m0 				= (int32_t)(navmssg->eph[index_eph][svid].m0/POW2_M31/PI);
	int32_t omg0 			= (int32_t)(navmssg->eph[index_eph][svid].omega0/POW2_M31/PI);
	int32_t i0 				= (int32_t)(navmssg->eph[index_eph][svid].i0/POW2_M31/PI);
	int32_t omega 			= (int32_t)(navmssg->eph[index_eph][svid].omega/POW2_M31/PI);
	int32_t omgdot 			= (int32_t)(navmssg->eph[index_eph][svid].omega_dot/POW2_M43/PI);
	int32_t idot 			= (int32_t)(navmssg->eph[index_eph][svid].idot/POW2_M43/PI);
	
	int32_t alpha0 			= (int32_t)round(navmssg->iono[index_eph].alpha0/POW2_M30);
	int32_t alpha1 			= (int32_t)round(navmssg->iono[index_eph].alpha1/POW2_M27);
	int32_t alpha2 			= (int32_t)round(navmssg->iono[index_eph].alpha2/POW2_M24);
	int32_t alpha3 			= (int32_t)round(navmssg->iono[index_eph].alpha3/POW2_M24);
	int32_t beta0 			= (int32_t)round(navmssg->iono[index_eph].beta0/POW2_11);
	int32_t beta1 			= (int32_t)round(navmssg->iono[index_eph].beta1/POW2_14);
	int32_t beta2 			= (int32_t)round(navmssg->iono[index_eph].beta2/POW2_16);
	int32_t beta3 			= (int32_t)round(navmssg->iono[index_eph].beta3/POW2_16);
	
	uint32_t svhlth 		= (uint32_t)(navmssg->eph[index_eph][svid].sath1);
	uint32_t toe 			= (uint32_t)(navmssg->eph[index_eph][svid].toe.sec/POW2_3);

    uint32_t alm_toa 		= (uint32_t)(navmssg->alm.toa/POW2_12);
    int32_t alm_a0 			= (int32_t)(navmssg->alm.a0/POW2_M20);
    int32_t alm_a1 			= (int32_t)(navmssg->alm.a1/POW2_M38);
    int32_t alm_delta_i 	= (int32_t)(navmssg->alm.delta_i/POW2_M19/PI);
    int32_t alm_e 			= (int32_t)(navmssg->alm.e/POW2_M21);
    int32_t alm_omega0 		= (int32_t)(navmssg->alm.omega0/POW2_M23/PI);
    int32_t alm_omega 		= (int32_t)(navmssg->alm.omega/POW2_M23/PI);
    int32_t alm_omega_dot 	= (int32_t)(navmssg->alm.omega_dot/POW2_M38/PI);
    uint32_t alm_sqrt_a 	= (uint32_t)(navmssg->alm.sqrt_a/POW2_M11);
    int32_t alm_m0 			= (int32_t)(navmssg->alm.m0/POW2_M23/PI);
    uint8_t amepid 		 	= navmssg->alm.amepid;

    uint32_t alm_wna 		= (uint32_t)(navmssg->alm.wna % 256);
    int32_t a0gps 			= (int32_t)(navmssg->tp.a0gps);
    int32_t a1gps 			= (int32_t)(navmssg->tp.a1gps);
    int32_t a0gal 			= (int32_t)(navmssg->tp.a0gal);
    int32_t a1gal 			= (int32_t)(navmssg->tp.a1gal);
    int32_t a0glo 			= (int32_t)(navmssg->tp.a0glo);
    int32_t a1glo 			= (int32_t)(navmssg->tp.a1glo);  
    int32_t a0utc 			= (int32_t)(navmssg->tp.a0utc);
    int32_t a1utc 			= (int32_t)(navmssg->tp.a1utc);
    int32_t dn 				= (int32_t)(navmssg->tp.dn);
    int32_t dtls 			= (int32_t)(navmssg->tp.dtls);
    int32_t dtlsf 			= (int32_t)(navmssg->tp.dtlsf);
    int32_t wnlsf 			= (int32_t)(navmssg->tp.wnlsf);
	uint32_t toa 			= (uint32_t)(navmssg->eph[index_eph][svid].toe.sec/POW2_12);

	// Subframe 1
	// printf("\nr_a0: %ld, e_a0: %d", navmssg->eph[index_eph][svid].toc, toc);
	//printf("\na0_msb: %ld, a0_lsb: %ld", ((toc>>8)&0x1FFUL), (toc&0xFFUL));

	fraid = 1;

	//printf("\npreamble: %d, sow: %d, sow_msb: %ld, sow_lsb: %ld",PREAMBLE, sow, (sow>>12)&0xFFUL, sow&0xFFFUL);

	sbf[0][0] = ((PREAMBLE&0x7FFUL)<<19 	| (0&0xFUL)<<15 		| (fraid&0x7UL)<<12 		| ((sow>>12)&0xFFUL)<<4);
	sbf[0][1] = ((sow&0xFFFUL)<<18 			| (svhlth&0X1UL)<<17 	| (aodc&0x1FUL)<<12 		| (urai&0xFUL)<<8);
	sbf[0][2] = ((wn&0x1FFFUL)<<17 			| ((toc>>8)&0x1FFUL)<<8);
	sbf[0][3] = ((toc&0xFFUL)<<22 			| (tgd1&0x3FFUL)<<12	| ((tgd2>>6)&0xFUL)<<8);
	sbf[0][4] = ((tgd2&0x3FUL)<<24 			| (alpha0&0XFFUL)<<16 	| (alpha1&0xFFUL)<<8);
	sbf[0][5] = ((alpha2&0xFFUL)<<22 		| (alpha3&0xFFUL)<<14 	| ((beta0>>2)&0x3FUL)<<8);
	sbf[0][6] = ((beta0&3UL)<<28 			| (beta1&0xFFUL)<<20	| (beta2&0xFFUL)<<12 		| ((beta3>>4)&0xFUL)<<8);
	sbf[0][7] = ((beta3&0xFUL)<<26 			| (a2&0x7FFUL)<<15 		| ((a0>>17)&0x7FUL)<<8);
	sbf[0][8] = ((a0&0x1FFFFUL)<<13 		| ((a1>>17)&0x1FUL)<<8);
	sbf[0][9] = ((a1&0x1FFFFUL)<<13 		| (aode&0x1FUL)<<8);

	// Subframe 2
	fraid = 2;

	sbf[1][0] = ((PREAMBLE&0x7FFUL)<<19 	| (0&0xFUL)<<15 		| (fraid&0x7UL)<<12 		| ((sow>>12)&0XFFUL)<<4);
	sbf[1][1] = ((sow&0xFFFUL)<<18 			| ((deltan>>6)&0X3FFUL)<<8);
	sbf[1][2] = ((deltan&0x3FUL)<<24		| ((cuc>>2)&0xFFFFUL)<<8);
	sbf[1][3] = ((cuc&0x3UL)<<28    		| ((m0>>12)&0xFFFFFUL)<<8);
	sbf[1][4] = ((m0&0xFFFUL)<<18   		| ((ecc>>22)&0x3FFUL)<<8);
	sbf[1][5] = ((ecc&0x3FFFFFUL)<<8);
	sbf[1][6] = ((cus&0x3FFFF)<<12 			| ((crc>>14)&0xFUL)<<8);
	sbf[1][7] = ((crc&0x3FFFUL)<<16			| ((crs>>10)&0xFFUL)<<8);
	sbf[1][8] = ((crs&0x3FFUL)<<20		  	| ((sqrta>>20)&0xFFFUL)<<8);
	sbf[1][9] = ((sqrta&0xFFFFFUL)<<10 	 	| ((toe>>15)&0x3UL)<<8);

	// Subframe 3
	fraid = 3;

	sbf[2][0] = ((PREAMBLE&0x7FFUL)<<19 	| (0&0xFUL)<<15 		| (fraid&0x7UL)<<12 		| ((sow>>12)&0XFFUL)<<4);
	sbf[2][1] = ((sow&0xFFFUL)<<18 			| ((toe>>5)&0X3FFUL)<<8);
	sbf[2][2] = ((toe&0x1FUL)<<25		  	| ((i0>>15)&0x1FFFFUL)<<8);
	sbf[2][3] = ((i0&0x7FFFUL)<<15 			| ((cic>>11)&0x7FUL)<<8);
	sbf[2][4] = ((cic&0x7FFUL)<<19	 		| ((omgdot>>13)&0x7FFUL)<<8);
	sbf[2][5] = ((omgdot&0x1FFFUL)<<17	  	| ((cis>>9)&0x1FFUL)<<8);
	sbf[2][6] = ((cis&0x1FFUL)<<21		 	| ((idot>>1)&0x1FFFUL)<<8);
	sbf[2][7] = ((idot&0x1UL)<<29	  	 	| ((omg0>>11)&0x1FFFFFUL)<<8);
	sbf[2][8] = ((omg0&0x7FFUL)<<19		 	| ((omega>>21)&0x7FFUL)<<8);
	sbf[2][9] = ((omega&0x1FFFFFUL)<<9 	| (0&0x1UL)<<8);

	fraid = 4;

	// Subframe 4
	sbf[3][0] = ((PREAMBLE&0x7FFUL)<<19 	| (0&0xFUL)<<15 			| (fraid&0x7UL)<<12 		| ((sow>>12)&0XFFUL)<<4);
	sbf[3][1] = ((sow&0xFFFUL)<<18  		| (pnum&0x7FUL)<<10 	    | (1&0x3UL)<<8);
	sbf[3][2] = 0UL;
	sbf[3][3] = 0UL;
	sbf[3][4] = 0UL;
	sbf[3][5] = 0UL;
	sbf[3][6] = 0UL;
	sbf[3][7] = 0UL;
	sbf[3][8] = 0UL;
	sbf[3][9] = 0UL;

	fraid = 5;

	// Subframe 5
	if (pnum <= 6)
	{
		sbf[4][0] = ((PREAMBLE&0x7FFUL)<<19 	| (0&0xFUL)<<15 		| (fraid&0x7UL)<<12 		| ((sow>>12)&0XFFUL)<<4);
		sbf[4][1] = sbf[3][1];
		sbf[4][2] = sbf[3][2];
		sbf[4][3] = sbf[3][3];
		sbf[4][4] = sbf[3][4];
		sbf[4][5] = sbf[3][5];
		sbf[4][6] = sbf[3][6];
		sbf[4][7] = sbf[3][7];
		sbf[4][8] = sbf[3][8];
		sbf[4][9] = sbf[3][9];
	}
}

/*! \brief Read the list of user motions from the input file
 *  \param[out] xyz Output array of ECEF vectors for user motion
 *  \param[[in] filename File name of the text input file
 *  \returns Number of user data motion records read, -1 on error
 */
int readUserMotion(double xyz[USER_MOTION_SIZE][3], const char *filename)
{
	FILE *fp;
	int numd;
	char str[MAX_CHAR];
	double t,x,y,z;

	if (NULL == (fp=fopen(filename,"rt")))
		return(-1);

	for (numd=0; numd<USER_MOTION_SIZE; numd++)
	{
		if (fgets(str, MAX_CHAR, fp)==NULL)
			break;

		if (EOF == sscanf(str, "%lf,%lf,%lf,%lf", &t, &x, &y, &z)) // Read CSV line
			break;

		xyz[numd][0] = x;
		xyz[numd][1] = y;
		xyz[numd][2] = z;
	}

	fclose(fp);
	return numd;
}

beidoutime_t incBeiDouTime(beidoutime_t b0, double dt)
{
	beidoutime_t b1;
	b1.week = b0.week;
	b1.sec = b0.sec + dt;
	b1.sec = round(b1.sec*1000.0)/1000.0; 			  // Avoid rounding error

	while (b1.sec >= SECONDS_IN_WEEK)
	{
		b1.sec -= SECONDS_IN_WEEK;
		b1.week++;
	}

	while (b1.sec < 0.0)
	{
		b1.sec += SECONDS_IN_WEEK;
		b1.week--;
	}

	return b1;
}

double subBeiDouTime(beidoutime_t b1, beidoutime_t b0)
{
	double dt;
	dt = b1.sec - b0.sec;
	dt += (double)(b1.week - b0.week) * SECONDS_IN_WEEK;
	return dt;
}

/*! \brief Read Ephemeris data from the RINEX Navigation file */
/*  \param[out] eph Array of Output SV ephemeris data
 *  \param[in] fname File name of the RINEX file
 *  \returns Number of sets of ephemerides in the file
 */
int readRinexNavAll(NavMessage *navmssg, const char *filename)
{
    int index_eph = 0, svid = 0;
    int count_iono_alpha = 0, count_iono_beta = 0;

	FILE *fp;
	char str[MAX_CHAR];
	char tmp[21];

	beidoutime_t b0, b;
    datetime_t t;
	double dt;

	// Clear valid flag
	for (index_eph=0; index_eph<EPHEM_ARRAY_SIZE; index_eph++)
		for (svid=0; svid<MAX_SAT; svid++)
			navmssg->eph[index_eph][svid].vflg = 0;
	
	if (NULL == (fp = fopen(filename, "rt")))
	{
		return -1;
	}

    // Read header lines
	while (1)
	{
		if (NULL == fgets(str, MAX_CHAR, fp))
			break;

		if (strncmp(str+60, "END OF HEADER", 13) == 0)
			break;

        if (strncmp(str, "BDSA", 4) == 0)
        {
            strncpy(tmp, str+7, 12);
            tmp[12] = 0;
            navmssg->iono[count_iono_alpha].alpha0 = atof(tmp);

            strncpy(tmp, str+19, 12);
            tmp[12] = 0;
            navmssg->iono[count_iono_alpha].alpha1 = atof(tmp);

            strncpy(tmp, str+30, 12);
            tmp[12] = 0;
            navmssg->iono[count_iono_alpha].alpha2 = atof(tmp);

            strncpy(tmp, str+43, 12);
            tmp[12] = 0;
            navmssg->iono[count_iono_alpha].alpha3 = atof(tmp);
            count_iono_alpha += 1;
        }
        else if (strncmp(str, "BDSB", 4) == 0)
        {
            strncpy(tmp, str+7, 12);
            tmp[12] = 0;
            navmssg->iono[count_iono_beta].beta0 = atof(tmp);

            strncpy(tmp, str+19, 12);
            tmp[12] = 0;
            navmssg->iono[count_iono_beta].beta1 = atof(tmp);

            strncpy(tmp, str+30, 12);
            tmp[12] = 0;
            navmssg->iono[count_iono_beta].beta2 = atof(tmp);

            strncpy(tmp, str+43, 12);
            tmp[12] = 0;
            navmssg->iono[count_iono_beta].beta3 = atof(tmp);
            count_iono_beta += 1;
        }
        else if (strncmp(str, "BDUT", 4) == 0)
        {
            strncpy(tmp, str+5, 19);
            tmp[19] = 0;
            navmssg->tp.a0utc = atof(tmp);

            strncpy(tmp, str+23, 19);
            tmp[19] = 0;
            navmssg->tp.a1utc = atof(tmp);
        }
    }

	// Read ephemeris blocks
	b0.week = -1;
	index_eph = 0;

	while (1)
	{
		if (NULL==fgets(str, MAX_CHAR, fp))
			break;

        // CXX Constellation Symbol
        if (strncmp(str, "C", 1) == 0)
        {
            strncpy(tmp, str+1, 2);
            tmp[2] = 0;
            svid = atoi(tmp) - 1;

            strncpy(tmp, str+4, 4);
            tmp[4] = 0;
            t.y = atoi(tmp);

            strncpy(tmp, str+9, 2);
            tmp[2] = 0;
            t.m = atoi(tmp);

            strncpy(tmp, str+12, 2);
            tmp[2] = 0;
            t.d = atoi(tmp);

            strncpy(tmp, str+15, 2);
            tmp[2] = 0;
            t.hh = atoi(tmp);

            strncpy(tmp, str+18, 2);
            tmp[2] = 0;
            t.mm = atoi(tmp);

            strncpy(tmp, str+21, 2);
            tmp[2] = 0;
            t.sec = atoi(tmp);

			datetime_t t2 = t;
			beidoutime_t g = b;

            date2bdt(&t, &b);

			if (b0.week == -1)
			{
				b0 = b;
			}

			index_eph = t.hh;
			navmssg->eph[index_eph][svid].svid = svid;
			navmssg->eph[index_eph][svid].t = t;
			navmssg->eph[index_eph][svid].toc = b;

            strncpy(tmp, str+23, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].a0 = atof(tmp);

            strncpy(tmp, str+42, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].a1 = atof(tmp);

            strncpy(tmp, str+61, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].a2 = atof(tmp);

			// BROADCAST ORBIT - 1
			if (NULL == fgets(str, MAX_CHAR, fp))
				break;

            strncpy(tmp, str+4, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].aode = atof(tmp);

            strncpy(tmp, str+23, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].crs = atof(tmp);

            strncpy(tmp, str+42, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].delta_n = atof(tmp);

            strncpy(tmp, str+61, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].m0 = atof(tmp);

			// BROADCAST ORBIT - 2
			if (NULL == fgets(str, MAX_CHAR, fp))
				break;

            strncpy(tmp, str+4, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].cuc = atof(tmp);

            strncpy(tmp, str+23, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].e = atof(tmp);

            strncpy(tmp, str+42, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].cus = atof(tmp);

            strncpy(tmp, str+61, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].sqrt_a = atof(tmp);

			// BROADCAST ORBIT - 3
			if (NULL == fgets(str, MAX_CHAR, fp))
				break;

            strncpy(tmp, str+4, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].toe.sec = atof(tmp);

            strncpy(tmp, str+23, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].cic = atof(tmp);

            strncpy(tmp, str+42, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].omega0 = atof(tmp);

            strncpy(tmp, str+61, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].cis = atof(tmp);

			// BROADCAST ORBIT - 4
			if (NULL == fgets(str, MAX_CHAR, fp))
				break;

            strncpy(tmp, str+4, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].i0 = atof(tmp);

            strncpy(tmp, str+23, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].crc = atof(tmp);

            strncpy(tmp, str+42, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].omega = atof(tmp);

            strncpy(tmp, str+61, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].omega_dot = atof(tmp);

			// BROADCAST ORBIT - 5
			if (NULL == fgets(str, MAX_CHAR, fp))
				break;

            strncpy(tmp, str+4, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].idot = atof(tmp);

            strncpy(tmp, str+42, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].bdt_week = atof(tmp);

			// BROADCAST ORBIT - 6
			if (NULL == fgets(str, MAX_CHAR, fp))
				break;

            strncpy(tmp, str+4, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].urai = atof(tmp);

            strncpy(tmp, str+23, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].sath1 = atof(tmp);

            strncpy(tmp, str+42, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].tgd1 = atof(tmp);

            strncpy(tmp, str+61, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].tgd2 = atof(tmp);
		
			// BROADCAST ORBIT - 7
			if (NULL == fgets(str, MAX_CHAR, fp))
				break;

            strncpy(tmp, str+23, 19);
            tmp[19] = 0;
            navmssg->eph[index_eph][svid].aodc = atof(tmp);

			// Set valid flag
			navmssg->eph[index_eph][svid].vflg = 1;

			// Update the working variables
			// reference: link: https://github.com/globsky/SignalSim/blob/main/src/Rinex.cpp
			// lines between: 321-325
			navmssg->eph[index_eph][svid].A       = navmssg->eph[index_eph][svid].sqrt_a*navmssg->eph[index_eph][svid].sqrt_a;
			navmssg->eph[index_eph][svid].n       = sqrt(GM_EARTH/(navmssg->eph[index_eph][svid].A*navmssg->eph[index_eph][svid].A*navmssg->eph[index_eph][svid].A)) + navmssg->eph[index_eph][svid].delta_n;
			navmssg->eph[index_eph][svid].sq1e2   = sqrt(1.0 - navmssg->eph[index_eph][svid].e*navmssg->eph[index_eph][svid].e);
			// double omega_t						  = navmssg->eph[index_eph][svid].omega0 - OMEGA_EARTH * navmssg->eph[index_eph][svid].toe.sec; 
			navmssg->eph[index_eph][svid].omgkdot = ((svid+1) <= 5) ? navmssg->eph[index_eph][svid].omega_dot : (navmssg->eph[index_eph][svid].omega_dot - OMEGA_EARTH);
		}
    }

	fclose(fp);
	if (b0.week >= 0)
	{
		index_eph += 1; // Number of sets of ephemerides
	}

	return index_eph;
}

/*! \brief Compute Satellite position, velocity and clock at given time
 *  \param[in]  eph Ephemeris data of the satellite
 *  \param[in]  b BeiDou time at which position is to be computed
 *  \param[out] pos Computed position (vector)
 *  \param[out] vel Computed velocity (vector)
 *  \param[clk] clk Computed clock
 */
void satpos(Ephemeris eph, beidoutime_t b, double *pos, double *vel, double *clk, int svid)
{
	// Computing Satellite Velocity using the Broadcast Ephemeris
	// http://www.ngs.noaa.gov/gps-toolbox/bc_velo.htm

	double tk,mk;
	double ek,ekold,ekdot,cek,sek;
	double pk,pkdot,c2pk,s2pk;
	double uk,ukdot,cuk,suk,ok,sok,cok;
	double ik,ikdot,sik,cik,rk,rkdot;
	double xpk,ypk,xpkdot,ypkdot;
	double relativistic,OneMinusecosE,tmp;

	// computed time from ephemeris reference epoch
	tk = b.sec - eph.toe.sec;

	if(tk > SECONDS_IN_HALF_WEEK)
	{
		tk -= SECONDS_IN_WEEK;
	}
	else if(tk < -SECONDS_IN_HALF_WEEK)
	{
		tk += SECONDS_IN_WEEK;
	}

	// computed mean anomaly
	mk = eph.m0 + eph.n*tk;
	ek = mk;
	ekold = ek + 1.0;

	OneMinusecosE = 0; 								  // Suppress the uninitialized warning.
	while(fabs(ek-ekold)>1.0E-14)
	{
		ekold = ek;
		OneMinusecosE = 1.0-eph.e*cos(ekold);
		ek = ek + (mk-ekold+eph.e*sin(ekold))/OneMinusecosE;
	}

	sek    = sin(ek);
	cek    = cos(ek);
	ekdot  = eph.n/OneMinusecosE;

	relativistic = CGCS2000_F_GTR*eph.e*eph.sqrt_a*sek;

	pk     = atan2(eph.sq1e2*sek,cek-eph.e) + eph.omega;
	pkdot  = eph.sq1e2*ekdot/OneMinusecosE;

	s2pk   = sin(2.0*pk);
	c2pk   = cos(2.0*pk);

	uk     = pk + eph.cus*s2pk + eph.cuc*c2pk;
	suk    = sin(uk);
	cuk    = cos(uk);
	ukdot  = pkdot*(1.0 + 2.0*(eph.cus*c2pk - eph.cuc*s2pk));

	rk     = eph.A*OneMinusecosE + eph.crc*c2pk + eph.crs*s2pk;
	rkdot  = eph.A*eph.e*sek*ekdot + 2.0*pkdot*(eph.crs*c2pk - eph.crc*s2pk);

	ik     = eph.i0 + eph.idot*tk + eph.cic*c2pk + eph.cis*s2pk;
	sik    = sin(ik);
	cik    = cos(ik);
	ikdot  = eph.idot + 2.0*pkdot*(eph.cis*c2pk - eph.cic*s2pk);

	xpk    = rk*cuk;
	ypk    = rk*suk;
	xpkdot = rkdot*cuk - ypk*ukdot;
	ypkdot = rkdot*suk + xpk*ukdot;

	ok     = eph.omega0 + tk*eph.omgkdot - OMEGA_EARTH*eph.toe.sec;
	sok    = sin(ok);
	cok    = cos(ok);

	pos[0] = xpk*cok - ypk*cik*sok;
	pos[1] = xpk*sok + ypk*cik*cok;
	pos[2] = ypk*sik;

	tmp    = ypkdot*cik - ypk*sik*ikdot;

	vel[0] = -eph.omgkdot*pos[1] + xpkdot*cok - tmp*sok;
	vel[1] = eph.omgkdot*pos[0] + xpkdot*sok + tmp*cok;
	vel[2] = ypk*cik*ikdot + ypkdot*sik;

	// reference: link: https://github.com/globsky/SignalSim/blob/main/src/Coordinate.cpp
	// lines between: 119-134
	// Geostationary satellites' svid between 1 and 5
	if ((svid+1) <= 5)
	{
		const double cos_5 = 0.99619469809174553;
		const double sin_5 = 0.087155742747658173559;
		double omega       = OMEGA_EARTH*tk;

		// Rx(-5 deg): Y' = Y*cos5 + Z*sin5,  Z' = -Y*sin5 + Z*cos5
		double pos1_save = pos[1];
		pos[1]  = pos[1]*cos_5 + pos[2]*sin_5;
		pos[2]  = -pos1_save*sin_5 + pos[2]*cos_5;

		double vel1_save = vel[1];
		vel[1]  = vel[1]*cos_5 + vel[2]*sin_5;
		vel[2]  = -vel1_save*sin_5 + vel[2]*cos_5;

		// Rz(+omega_e*tk): X' = X*cos - Y*sin,  Y' = X*sin + Y*cos
		double pos0_save = pos[0];
		pos[0]  = pos[0]*cos(omega) - pos[1]*sin(omega);
		pos[1]  = pos0_save*sin(omega) + pos[1]*cos(omega);

		double vel0_save = vel[0];
		vel[0]  = vel[0]*cos(omega) - vel[1]*sin(omega);
		vel[1]  = vel0_save*sin(omega) + vel[1]*cos(omega);

		// Earth rotation velocity correction: v += omega_e x r
		vel[0] += -OMEGA_EARTH*pos[1];
		vel[1] +=  OMEGA_EARTH*pos[0];
	}

	// Satellite clock correction
	tk = b.sec - eph.toc.sec;

	if(tk > SECONDS_IN_HALF_WEEK)
	{
		tk -= SECONDS_IN_WEEK;
	}
	else if(tk < -SECONDS_IN_HALF_WEEK)
	{
		tk += SECONDS_IN_WEEK;
	}

	clk[0] = eph.a0 + tk*(eph.a1 + tk*eph.a2) + relativistic - eph.tgd1;  
	clk[1] = eph.a1 + 2.0*tk*eph.a2;
}

int checkSatVisibility(Ephemeris eph, beidoutime_t b, double *xyz, double *azel, int svid)
{
	double llh[3],neu[3];
	double pos[3],vel[3],clk[3],los[3];
	double tmat[3][3];

	xyz2llh(xyz,llh);
	ltcmat(llh, tmat);

	satpos(eph, b, pos, vel, clk, svid);
	subVect(los, pos, xyz);
	ecef2neu(los, tmat, neu);
	neu2azel(azel, neu);

	double elvMask = 10.0;
	if (azel[1]*R2D > elvMask)
	{
		return 1; // Visible
	}
	return 0; 	  // else: Invisible
}

/*!
 * \brief BCH(15,11,1) Error correction code, a total of 15 bits, 11 data information, 4 error correction codes, error correction capability is 1 bit
 * \param[in] n1 Original navagation message, 11 bit or 15 bit
 * \param[in] length 
 * \param[in] word after coded by BCH, 15 bit
 */
void BCHCodeGen(uint32_t *n1, uint32_t length, uint32_t *word)
{
    uint32_t BCH_code[BCH_CORRECT_CODE_LEN] = { 0 };		   // BCH_code initial state 0
	uint32_t temp_d0, temp_d1;
	int i, j;

    for(i = 0; i < length; ++i)
	{
        temp_d0     = BCH_code[0];
        temp_d1     = BCH_code[1];
        BCH_code[0] = n1[i] ^ BCH_code[3];
		BCH_code[1] = temp_d0 ^ BCH_code[0];
        BCH_code[3] = BCH_code[2];
        BCH_code[2] = temp_d1;
    }

    for(i=0; i<length; i++)
    {
		word[i] = n1[i];
	}

	// Combine BCH_code and n1 to synthesize navigation information,
	// the third bit is the first bit of the error correction code
    for(j = BCH_CORRECT_CODE_LEN - 1; j >=0; --j)
	{
		word[i++] = BCH_code[j];
	}
}

void parse_BCH(uint32_t *nav_msg, uint32_t length)
{
    int BCH_code[4] = { 0 };
    int temp_D0, temp_D3;

   for(int i = 0; i < length; ++i)
	{
        temp_D0 = BCH_code[0];
        temp_D3 = BCH_code[3];
        BCH_code[0] = nav_msg[i] ^ BCH_code[3];
        BCH_code[3] = BCH_code[2];
        BCH_code[2] = BCH_code[1];
        BCH_code[1] = temp_D3 ^ temp_D0;
    }

    printf("The parsing of BCH code: ");
    for(int i = 3; i >= 0; --i)
	{
        printf("%d ", BCH_code[i]);
	}

    putchar('\n');
}

uint32_t computeECC(uint32_t word, uint8_t first_word)
{
	uint32_t *word1;
	uint32_t word2[11];
	uint32_t nav_mssg[30];
	uint32_t nav_mssg1[15], nav_mssg2[15];

	uint32_t mask_11 = 0x7FFUL;
	uint32_t word_hex;

	// The first word in a frame, the first 15 bits of the first word are not checked
	if (first_word)
	{
		// remove the last four check digits
		word_hex = word >> 4;
		word1 = (uint32_t*)malloc(sizeof(uint32_t)*15);
		// convert to binary form
		hex2bin(word_hex >> 11, word1, 15);
		// navigation data
		for (int i=0;i<15;i++)
		{
			nav_mssg1[i] = word1[i];
		}
	}
	else
	{
		// remove the last eight check digits
		word_hex = word >> 8;
		word1 = (uint32_t*)malloc(sizeof(uint32_t)*11);
		// convert to binary form
		hex2bin(word_hex >> 11, word1, 11);
		// generate the first 11 check digits
		BCHCodeGen(word1, 11, nav_mssg1);
	}
	// 11 bits after processing
	hex2bin((word_hex & mask_11), word2, 11);
	BCHCodeGen(word2, 11, nav_mssg2);

	// synthesize 30 bit navigation message
	// the first word is not interleaved coding
	if (first_word)
	{
		for (int i=0;i<15;i++)
		{
			nav_mssg[i]    = nav_mssg1[i];
			nav_mssg[i+15] = nav_mssg2[i];
		}
	}
	else
	{
		for(int i=0,j=0,k=0; i<WORD_BIT_LEN; ++i){
			// even
			if((i & 1) == 0)
				nav_mssg[i] = nav_mssg1[j++];
			else
				nav_mssg[i] = nav_mssg2[k++];
		}
	}

	word = 0;
	for (int i=0;i<WORD_BIT_LEN;i++)
	{
		word = word << 1;
		word |= nav_mssg[i];
	}

	free(word1);
	return word;
}

void generateNavMsg(beidoutime_t b, channel_t *chan, int init)
{
	beidoutime_t b0;
	uint32_t wn,sow;
	uint32_t sbfwrd;
	uint32_t prevwrd;
	int first_word = 0;
	uint32_t word_list[10] = { 0 };

	b0.week  = b.week;
	b0.sec 	 = (double)(((uint32_t)(b.sec+0.5))/30UL) * 30.0; // Align with the full frame length = 30 sec
	chan->b0 = b0; 									  // Data bit reference time
	wn 		 = (uint32_t)(b0.week);
	sow 	 = (uint32_t)b0.sec;

	if (init == 1) 									  // Initialize subframe 5
	{
		prevwrd = 0UL;

		for (int iwrd=0; iwrd<N_DWRD_SBF; iwrd++)
		{
			first_word = (iwrd == 0);
			sbfwrd = chan->sbf[4][iwrd];
			chan->dwrd[iwrd] = computeECC(sbfwrd, first_word);
			prevwrd = chan->dwrd[iwrd];
		}
	}
	else 											  // Save subframe 5
	{
		for (int iwrd=0; iwrd<N_DWRD_SBF; iwrd++)
		{
			chan->dwrd[iwrd] = chan->dwrd[N_DWRD_SBF*N_SBF+iwrd];
			prevwrd = chan->dwrd[iwrd];
		}
	}

	for (int isbf=0; isbf<N_SBF; isbf++)
	{
		for (int iwrd=0; iwrd<N_DWRD_SBF; iwrd++)
		{
			first_word = (iwrd == 0);
			sbfwrd = chan->sbf[isbf][iwrd];

			if (iwrd == 0)
			{
				sbfwrd = (sbfwrd & ~(0xFFUL<<4)) | (((sow>>12)&0xFFUL)<<4);
			}
			else if (iwrd == 1) // Add TOW-count message into HOW
			{
				sbfwrd = (sbfwrd & ~(0xFFFUL<<18)) | (((sow&0xFFFUL)<<18));
			}

			// Add transmission week number to Subframe 1
			if ((isbf == 0) && (iwrd == 2))
			{
				sbfwrd |= ((wn&0x1FFFUL)<<17);
			}

			// printf("\nbefore ecc: %ld", sbfwrd);

			// Compute checksum
			chan->dwrd[(isbf+1)*N_DWRD_SBF+iwrd] = computeECC(sbfwrd, first_word);

			// printf("\nafter ecc: %ld", chan->dwrd[(isbf+1)*N_DWRD_SBF+iwrd]);

			// word_list[iwrd] = chan->dwrd[(isbf+1)*N_DWRD_SBF+iwrd];
			// printf("\niwrd: %d, word: %d, sbfwrd: %d", iwrd, word_list[iwrd], sbfwrd);

			prevwrd = chan->dwrd[(isbf+1)*N_DWRD_SBF+iwrd];
		}
		// printf("\nsow: %d, subframe: %d, svid: %d", sow, isbf, chan->prn);
		// catch_subframe_data_D1(word_list, chan->prn, &data);

		sow += 6; // time difference between sequential subframes
	}
}

double ionosphericDelay(const NavMessage *navmssg, beidoutime_t b, double *llh, double *azel, int index_eph, int svid)
{
	double iono_delay = 0.0;
	// h is the height of ionosphere (375km)
	double h     = 375000.0;
	// R is the mean radius of the Earth (6378km)
	double R     = CGCS2000_RADIUS;

	// A is the satellite azimuth from the user location in radians.
	double A     = azel[0];
	// E is the satellite elevation from the user's location in radians
	double E     = azel[1];
	// phi_u is the user's geographic latitude in radians
	double phi_u = llh[0];
	double lam_u = llh[1];

	// psi is the Earth's central angle in radians
	double psi   = PI/2 - E - asin(cos(E)*R/(R+h));
	// phi_M is in radians
	double phi_M = asin(sin(phi_u)*cos(psi)+cos(phi_u)*sin(psi)*cos(A));
	// lam_M is in radians
	double lam_M = lam_u + asin(sin(psi)*sin(A)/cos(phi_M));

	// t_E = SOW in BDT (receiver time, not toe)
	double t_E   = b.sec;
	int32_t t_i  = (int32_t)(t_E + lam_M*43200.0/PI);
	double t     = t_i % STATIC_MAX_DURATION;
	if (t < 0) t += STATIC_MAX_DURATION;

	double A2 = navmssg->iono[index_eph].alpha0 
		+ navmssg->iono[index_eph].alpha1*fabs(phi_M/PI)
		+ navmssg->iono[index_eph].alpha2*pow(fabs(phi_M/PI),2)
		+ navmssg->iono[index_eph].alpha3*pow(fabs(phi_M/PI),3);

	if (A2 < 0)
	{
		A2 = 0;
	}

	double A4 = navmssg->iono[index_eph].beta0 
		+ navmssg->iono[index_eph].beta1*fabs(phi_M/PI)
		+ navmssg->iono[index_eph].beta2*pow(fabs(phi_M/PI),2)
		+ navmssg->iono[index_eph].beta3*pow(fabs(phi_M/PI),3);

	if (A4 < 72000)
	{
		A4 = 72000;
	}
	else if (A4 >= 172800)
	{
		A4 = 172800;
	}

	// Iz is the vertical iosnopheric delay in seconds for B1I.
	double Iz = 5.0e-9;
	if (fabs(t-50400) < A4/4)
	{
		Iz += A2*cos((2*PI*(t-50400))/A4);
	}

	// B1I ionospheric delay
	double obliq = R*cos(E)/(R+h);
	iono_delay = Iz / sqrt(1.0 - obliq*obliq);
	iono_delay *= SPEED_OF_LIGHT;
	return iono_delay;
}

/*! \brief Compute range between a satellite and the receiver
 *  \param[out] rho The computed range
 *  \param[in] eph Ephemeris data of the satellite
 *  \param[in] b BeiDou time at time of receiving the signal
 *  \param[in] xyz position of the receiver
 */
double computeRange(range_t *rho, NavMessage *navmssg, beidoutime_t b, double xyz[], int index_eph, int svid)
{
	double pos[3],vel[3],clk[2];
	double los[3];
	double tau;
	double range,rate;
	double xrot,yrot;

	double llh[3],neu[3];
	double tmat[3][3];

	// SV position at time of the pseudorange observation.
	satpos(navmssg->eph[index_eph][svid], b, pos, vel, clk, svid);

	// Receiver to satellite vector and light-time.
	subVect(los, pos, xyz);
	tau = normVect(los)/SPEED_OF_LIGHT;

	// Extrapolate the satellite position backwards to the transmission time.
	pos[0] -= vel[0]*tau;
	pos[1] -= vel[1]*tau;
	pos[2] -= vel[2]*tau;

	// Earth rotation correction. The change in velocity can be neglected.
	xrot   = pos[0] + pos[1]*OMEGA_EARTH*tau;
	yrot   = pos[1] - pos[0]*OMEGA_EARTH*tau;
	pos[0] = xrot;
	pos[1] = yrot;

/* 
	xyz2llh(pos,llh);
	printf("\nTime: %f\n", navmssg->eph[index_eph][svid].toe.sec);
	printf("\nsvid: %d - pos: %.3lf, %.3lf, %.3lf",(svid+1),llh[0]*R2D,llh[1]*R2D,llh[2]);

*/

	// New observer to satellite vector and satellite range.
	subVect(los, pos, xyz);
	range  = normVect(los);
	rho->d = range;

	// Pseudorange.
	rho->range = range - SPEED_OF_LIGHT*clk[0];

	// Relative velocity of SV and receiver.
	rate = dotProd(vel, los)/range;

	// Pseudorange rate.
	rho->rate = rate; // - SPEED_OF_LIGHT*clk[1];

	// Time of application.
	rho->b = b;

	// Azimuth and elevation angles.
	xyz2llh(xyz, llh);
	ltcmat(llh, tmat);
	ecef2neu(los, tmat, neu);
	neu2azel(rho->azel, neu);

	// Add ionospheric delay
	if (!ionoDisable) {
		rho->iono_delay = ionosphericDelay(navmssg, b, llh, rho->azel, index_eph, svid);
		rho->range += rho->iono_delay;
	} else {
		rho->iono_delay = 0.0;
	}

	xyz2llh(pos,llh);
	// return altitude
	return llh[2];
}

// Bu fonksiyon her görünür uydu için bir channel tahsis etmek ve görünür olmadığında o channel'ı sıfırlamak için kullanılır.
// Uydu görünür olduğunda bir channel'a atanır ve görünür kaldığı süre boyunca channel tutulur.
// Uydu görünür alandan çıkarsa channel sıfırlanır.
int allocateChannel(channel_t *chan, NavMessage *navmssg, int index_eph, beidoutime_t grx, double *xyz)
{
	int nsat = 0;
	int i,svid;
	double azel[2];

	range_t rho;
	double ref[3] = {0.0};
	double r_ref, r_xyz;
	double phase_ini;

	for (svid=0; svid<MAX_SAT; svid++)
	{
		if(checkSatVisibility(navmssg->eph[index_eph][svid], grx, xyz, azel, svid) == 1)
		{
			nsat++; // Number of visible satellites

			if (allocatedSat[svid] == -1) // Visible but not allocated
			{
				// Allocated new satellite
				for (i=0; i<MAX_CHAN; i++)
				{
					if (chan[i].prn == 0)
					{
						// Initialize channel
						chan[i].prn     = svid+1;
						chan[i].azel[0] = azel[0];
						chan[i].azel[1] = azel[1]; 

						// Ranging code generation
						codegen(chan[i].rc, chan[i].prn);

						// Generate subframe
						eph2sbf(navmssg, chan[i].sbf, index_eph, svid);

						// Generate navigation message
						generateNavMsg(grx, &chan[i], 1);

						// Initialize pseudorange
						computeRange(&rho, navmssg, grx, xyz, index_eph, svid);
						chan[i].rho0 = rho;

						// Initialize carrier phase
						r_xyz = rho.range;

						computeRange(&rho, navmssg, grx, ref, index_eph, svid);
						r_ref = rho.range;

						phase_ini = (2.0*r_ref - r_xyz)/LAMBDA_B1;
#ifdef FLOAT_CARR_PHASE
						chan[i].carr_phase = phase_ini - floor(phase_ini);
#else
						phase_ini -= floor(phase_ini);
						chan[i].carr_phase = (unsigned int)(512.0 * 65536.0 * phase_ini);
#endif
						break;
					}
				}

				// Set satellite allocation channel
				if (i < MAX_CHAN)
					allocatedSat[svid] = i;
			}
		}
		else if (allocatedSat[svid] >= 0) // Not visible but allocated
		{
			// Clear channel
			chan[allocatedSat[svid]].prn = 0;

			// Clear satellite allocation flag
			allocatedSat[svid] = -1;
		}
	}

	return nsat;
}

void usage(void)
{
	fprintf(stderr, "Usage: beidou-sdr-sim [options]\n"
		"Options:\n"
		"  -e <gps_nav>     RINEX V3.x navigation file for gps ephemerides (required)\n"
		"  -u <user_motion> User motion file (dynamic mode)\n"
		"  -g <nmea_gga>    NMEA GGA stream (dynamic mode)\n"
		"  -c <location>    ECEF X,Y,Z in meters (static mode) e.g. 3967283.154,1022538.181,4872414.484\n"
		"  -l <location>    Lat,Lon,Hgt (static mode) e.g. 35.681298,139.766247,10.0\n"
		"  -t <date,time>   Scenario start time YYYY/MM/DD,hh:mm:ss\n"
		"  -T <date,time>   Overwrite TOC and TOE to scenario start time\n"
		"  -d <duration>    Duration [sec] (dynamic mode max: %.0f, static mode max: %d)\n"
		"  -o <output>      I/Q sampling data file (default: beidousim.bin)\n"
		"  -s <frequency>   Sampling frequency [Hz] (default: 2600000)\n"
		"  -b <iq_bits>     I/Q data format [1/8/16] (default: 16)\n"
		"  -i               Disable ionospheric delay for spacecraft scenario\n"
		"  -v               Show details about simulated channels\n",
		((double)USER_MOTION_SIZE) / 10.0, STATIC_MAX_DURATION);
}

/*! \brief Compute the code phase for a given channel (satellite)
 *  \param chan Channel on which we operate (is updated)
 *  \param[in] rho1 Current range, after \a dt has expired
 *  \param[in dt delta-t (time difference) in seconds
 */
void computeCodePhase(channel_t *chan, range_t rho1, double dt)
{
	double ms;
	int ims;
	double rhorate;

	// Pseudorange rate.
	rhorate = (rho1.range - chan->rho0.range)/dt;

	// Carrier and code frequency.
	chan->f_carr = -rhorate/LAMBDA_B1;				  // change of the carrier phase measurement ??
	chan->f_code = CODE_FREQ + chan->f_carr*CARR_TO_CODE;

	// Initial code phase and data bit counters.
	ms  = ((subBeiDouTime(chan->rho0.b,chan->b0)+6.0) - chan->rho0.range/SPEED_OF_LIGHT)*1000.0;
	ims = (int) ms;
	chan->code_phase = (ms-(double)ims)*RC_SEQ_LEN;   // in chip

	chan->iword = ims/600; 							  // 1 word = 30 bits = 600 ms
	ims -= chan->iword*600;
	chan->ibit  = ims/20; 							  // 1 bit = 20 code = 20 ms
	ims -= chan->ibit*20;
	chan->icode = ims; 								  // 1 code = 1 ms

	chan->rangingCode = chan->rc[(int)chan->code_phase]*2-1;
	chan->dataBit = (int)((chan->dwrd[chan->iword]>>(29-chan->ibit)) & 0x1UL)*2-1;

	// Save current pseudorange
	chan->rho0 = rho1;
}

int main(int argc, char *argv[])
{
	FILE *fp;

	srand(42); // Fixed seed for reproducible noise

	int svid;
	int neph, index_eph;
	NavMessage navmssg;
	beidoutime_t b0;

	double llh[3];

	channel_t chan[MAX_CHAN];

	int ip, qp;
	int iTable;
	short *iq_buff = NULL;
	signed char *iq8_buff = NULL;

	beidoutime_t grx;
	double delt;
	int isamp;

	int iumd;
	int numd;
	char umfile[MAX_CHAR];
	double xyz[USER_MOTION_SIZE][3];

	int staticLocationMode = FALSE;
	int nmeaGGA = FALSE;

	char navfile[MAX_CHAR];
	char outfile[MAX_CHAR];

	double samp_freq;
	int iq_buff_size;
	int data_format;

	int result;

	int gain[MAX_CHAN];
	double path_loss;
	double ant_gain;
	double ant_pat[37];
	int ibs; // boresight angle index

	datetime_t t0,tmin,tmax;
	beidoutime_t bmin,bmax;
	double dt;
	int igrx;

	double duration;
	int iduration;
	int verb;
	int timeoverwrite = FALSE; 						  // Overwrite the TOC and TOE in the RINEX file

	////////////////////////////////////////////////////////////
	// Read options
	////////////////////////////////////////////////////////////

	// Default options
	navfile[0] = 0;
	umfile[0] = 0;
	strcpy(outfile, "beidousim.bin");
	samp_freq = 2.6e6;
	data_format = SC16;
	b0.week = -1; 					 	// Invalid start time
	iduration = USER_MOTION_SIZE;
	duration = (double)iduration/10.0;  // Default duration
	verb = FALSE;

	if (argc<3)
	{
		usage();
		exit(1);
	}

	while ((result = getopt(argc,argv,"e:u:g:c:l:o:s:b:T:t:d:iv")) != -1)
	{
		switch (result)
		{
		case 'e':
			strcpy(navfile, optarg);
			break;
		case 'u':
			strcpy(umfile, optarg);
			nmeaGGA = FALSE;
			break;
		case 'g':
			strcpy(umfile, optarg); 
			nmeaGGA = TRUE;
			break;
		case 'c':
			staticLocationMode = TRUE;				  // Static ECEF coordinates input mode
			sscanf(optarg,"%lf,%lf,%lf",&xyz[0][0],&xyz[0][1],&xyz[0][2]);
			break;
		case 'l':
			// Static geodetic coordinates input mode | Added by scateu@gmail.com
			staticLocationMode = TRUE;
			sscanf(optarg,"%lf,%lf,%lf",&llh[0],&llh[1],&llh[2]);
			llh[0] = llh[0] / R2D; 					  // convert to RAD
			llh[1] = llh[1] / R2D; 					  // convert to RAD
			llh2xyz(llh,xyz[0]); 					  // Convert llh to xyz
			break;
		case 'o':
			strcpy(outfile, optarg);
			break;
		case 's':
			samp_freq = atof(optarg);
			if (samp_freq<1.0e6)
			{
				fprintf(stderr, "ERROR: Invalid sampling frequency.\n");
				exit(1);
			}
			break;
		case 'b':
			data_format = atoi(optarg);
			if (data_format!=SC01 && data_format!=SC08 && data_format!=SC16)
			{
				fprintf(stderr, "ERROR: Invalid I/Q data format.\n");
				exit(1);
			}
			break;
		case 'T':
			timeoverwrite = TRUE;
			if (strncmp(optarg, "now", 3)==0)
			{
				time_t timer;
				struct tm *gmt;

				time(&timer);
				gmt = gmtime(&timer);

				t0.y = gmt->tm_year+1900;
				t0.m = gmt->tm_mon+1;
				t0.d = gmt->tm_mday;
				t0.hh = gmt->tm_hour;
				t0.mm = gmt->tm_min;
				t0.sec = (double)gmt->tm_sec - 14;
				// https://openrtk.readthedocs.io/en/latest/algorithms/TimeSystem.html

				date2bdt(&t0, &b0);
				t0.sec -= 14;
			}
			break;
		case 't':
			sscanf(optarg, "%d/%d/%d,%d:%d:%lf", &t0.y, &t0.m, &t0.d, &t0.hh, &t0.mm, &t0.sec);
			if (t0.y<=2006 || t0.m<1 || t0.m>12 || t0.d<1 || t0.d>31 ||
				t0.hh<0 || t0.hh>23 || t0.mm<0 || t0.mm>59 || t0.sec<0.0 || t0.sec>=60.0)
			{
				fprintf(stderr, "ERROR: Invalid date and time.\n");
				exit(1);
			}
			t0.sec = floor(t0.sec);
			date2bdt(&t0, &b0);
			break;
		case 'd':
			duration = atof(optarg);
			break;
		case 'i':
			ionoDisable = TRUE;
			break;
		case 'v':
			verb = TRUE;
			break;
		case ':':
		case '?':
			usage();
			exit(1);
		default:
			break;
		}
	}

	if (navfile[0] == 0)
	{
		fprintf(stderr, "ERROR: Ephemeris file is not specified.\n");
		exit(1);
	}

	if (umfile[0] == 0 && !staticLocationMode)
	{	// Default static location; Tokyo
		staticLocationMode = TRUE;
		llh[0] = 35.681298/R2D;
		llh[1] = 139.766247/R2D;
		llh[2] = 10.0;
	}

	if (duration<0.0 || (duration>((double)USER_MOTION_SIZE)/10.0 && !staticLocationMode) || (duration>STATIC_MAX_DURATION && staticLocationMode))
	{
		fprintf(stderr, "ERROR: Invalid duration.\n");
		exit(1);
	}
	iduration = (int)(duration*10.0 + 0.5);

	// Buffer size
	samp_freq    = floor(samp_freq/10.0);
	iq_buff_size = (int)samp_freq; 					  // samples per 0.1sec
	samp_freq   *= 10.0;
	delt         = 1.0/samp_freq;

	////////////////////////////////////////////////////////////
	// Receiver position
	////////////////////////////////////////////////////////////

	if (!staticLocationMode)
	{
		// Read user motion file
		numd = readUserMotion(xyz, umfile);

		if (numd == -1 || numd == 0)
		{
			exit(1);
		}

		if (numd > iduration)						  // Set simulation duration
		{
			numd = iduration;
		}
	}
	else 
	{ 
		// Static geodetic coordinates input mode: "-l" | Added by scateu@gmail.com 
		fprintf(stderr, "Using static location mode.\n");
		numd = iduration;
	}

	////////////////////////////////////////////////////////////
	// Read ephemeris
	////////////////////////////////////////////////////////////

	// neph: number of ephemeris
	neph = readRinexNavAll(&navmssg, navfile);

	if (neph == 0)
	{
		fprintf(stderr, "ERROR: No ephemeris available.\n");
		exit(1);
	}

	for (svid=0; svid<MAX_SAT; svid++) 
	{
		if (navmssg.eph[0][svid].vflg == 1)
		{
			bmin = navmssg.eph[0][svid].toc;
			tmin = navmssg.eph[0][svid].t;
			break;
		}
	}

	for (svid=0; svid<MAX_SAT; svid++)
	{
		if (navmssg.eph[neph-1][svid].vflg == 1)
		{
			bmax = navmssg.eph[neph-1][svid].toc;
			tmax = navmssg.eph[neph-1][svid].t;
			break;
		}
	}

	// Senaryo başlangıç zamanı verildiği durum test edilmedi.
	if (b0.week >= 0) // Scenario start time has been set.
	{
		if (timeoverwrite == TRUE)
		{
			beidoutime_t btmp;
			datetime_t ttmp;
			double dsec;

			btmp.week = b0.week;
			// btmp.sec = (double)(((int)(b0.sec))/7200)*7200.0;
			btmp.sec = (double)(((int)(b0.sec))/3600)*3600.0;

			dsec = subBeiDouTime(btmp,bmin);

			// Overwrite the UTC reference week number
			// kullanılmıyor
			// navmssg->tp.wnt = btmp.week;
			// tot ?= (int) btmp.sec;

			// Overwrite the TOC and TOE to the scenario start time
			for (svid=0; svid<MAX_SAT; svid++)
			{
				for (int i=0; i<neph; i++)
				{
					if (navmssg.eph[i][svid].vflg == 1)
					{
						btmp = incBeiDouTime(navmssg.eph[i][svid].toc, dsec);
						bdt2date(&btmp,&ttmp);
						navmssg.eph[i][svid].toc = btmp;
						navmssg.eph[i][svid].t = ttmp;

						btmp = incBeiDouTime(navmssg.eph[i][svid].toe, dsec);
						navmssg.eph[i][svid].toe = btmp;
					}
				}
			}
		}
		else
		{
			if (subBeiDouTime(b0, bmin)<0.0 || subBeiDouTime(bmax, b0)<0.0)
			{
				exit(1);
			}
		}
	}
	else
	{
		b0 = bmin;
		t0 = tmin;
	}

	fprintf(stderr, "Start time = %4d/%02d/%02d,%02d:%02d:%02.0f (%d:%.0f)", 
		t0.y, t0.m, t0.d, t0.hh, t0.mm, t0.sec, b0.week, b0.sec);

	// Select the current set of ephemerides
	index_eph = -1;

	for (int i=0; i<neph; i++)
	{
		for (svid=0; svid<MAX_SAT; svid++)
		{
			if (navmssg.eph[i][svid].vflg == 1)
			{
				dt = subBeiDouTime(b0, navmssg.eph[i][svid].toc);
				if (dt >= -SECONDS_IN_HOUR && dt < SECONDS_IN_HOUR)
				{
					index_eph = i;
					break;
				}
			}
		}
		if (index_eph >= 0) 						  // index_eph has been set
			break;
	}

	if (index_eph == -1)
	{
		printf("ERROR: No current set of ephemerides has been found.\n");
		exit(1);
	}

	////////////////////////////////////////////////////////////
	// Baseband signal buffer and output file
	////////////////////////////////////////////////////////////

	// Allocate I/Q buffer
	iq_buff = calloc(2*iq_buff_size, 2);

	if (iq_buff==NULL)
	{
		fprintf(stderr, "ERROR: Failed to allocate 16-bit I/Q buffer.\n");
		exit(1);
	}

	if (data_format==SC08)
	{
		iq8_buff = calloc(2*iq_buff_size, 1);
		if (iq8_buff==NULL)
		{
			fprintf(stderr, "ERROR: Failed to allocate 8-bit I/Q buffer.\n");
			exit(1);
		}
	}
	else if (data_format==SC01)
	{
		iq8_buff = calloc(iq_buff_size/4, 1); // byte = {I0, Q0, I1, Q1, I2, Q2, I3, Q3}
		if (iq8_buff==NULL)
		{
			fprintf(stderr, "ERROR: Failed to allocate compressed 1-bit I/Q buffer.\n");
			exit(1);
		}
	}

	// Open output file
	// "-" can be used as name for stdout
	if(strcmp("-", outfile))
	{
		if (NULL == (fp = fopen(outfile,"wb")))
		{
			fprintf(stderr, "ERROR: Failed to open output file.\n");
			exit(1);
		}
	}
	else
	{
		fp = stdout;
	}

	////////////////////////////////////////////////////////////
	// Initialize channels
	////////////////////////////////////////////////////////////

	// Clear all channels
	for (int i=0; i<MAX_CHAN; i++)
	{
		chan[i].prn = 0;
	}

	// Clear satellite allocation flag
	for (svid=0; svid<MAX_SAT; svid++)
	{
		allocatedSat[svid] = -1;
	}

	// Initial reception time
	grx = incBeiDouTime(b0, 0.0);

	// Allocate visible satellites
	allocateChannel(chan, &navmssg, index_eph, grx, xyz[0]);

    fprintf(stderr, "\nPRN Azim   Elev  Pseudorange  IonoDelay\n");
	for(int i=0; i<MAX_CHAN; i++)
	{
		if (chan[i].prn>0)
			fprintf(stderr, "%02d %6.1f %5.1f %11.1f %5.1f\n", chan[i].prn, 
				chan[i].azel[0]*R2D, chan[i].azel[1]*R2D, chan[i].rho0.d, chan[i].rho0.iono_delay);
	}

	////////////////////////////////////////////////////////////
	// Receiver antenna gain pattern
	////////////////////////////////////////////////////////////

	for (int i=0; i<37; i++)
	{
		ant_pat[i] = pow(10.0, -ant_pat_db[i]/20.0);
	}

	////////////////////////////////////////////////////////////
	// Generate baseband signals
	////////////////////////////////////////////////////////////

	// Update receiver time
	double alt =0.0;
	grx = incBeiDouTime(grx, 0.1);
	for (iumd=1; iumd<numd; iumd++)
	{
		for (int i=0; i<MAX_CHAN; i++)
		{
			if (chan[i].prn > 0)
			{
				// Refresh code phase and data bit counters
				range_t rho;
				svid = chan[i].prn-1;

				// Current pseudorange
				if (!staticLocationMode)
					alt = computeRange(&rho, &navmssg, grx, xyz[iumd], index_eph, svid);
				else
					alt = computeRange(&rho, &navmssg, grx, xyz[0], index_eph, svid);

				chan[i].azel[0] = rho.azel[0];
				chan[i].azel[1] = rho.azel[1];

				// Update code phase and data bit counters
				computeCodePhase(&chan[i], rho, 0.1);

#ifndef FLOAT_CARR_PHASE
				chan[i].carr_phasestep = (int)round(512.0 * 65536.0 * chan[i].f_carr * delt);
#endif
				// Path loss
				// gps satellites alltitudes: 20200km 
				// path_loss = 20200000.0/rho.d;
				// beidou satellite altitudes are much varying than gps satellites altitude
				path_loss = alt/rho.d;

				// Receiver antenna gain
				ibs = (int)((90.0-rho.azel[1]*R2D)/5.0);   // convert elevation to boresight
				ant_gain = ant_pat[ibs];

				// Signal gain | maximum signal amplitude is 128 
				gain[i] = (int)(path_loss*ant_gain*128.0); // scaled by 2^7
			}
		}

		for (isamp=0; isamp<iq_buff_size; isamp++)
		{
			int i_acc = 0, q_acc = 0;

			for (int i=0; i<MAX_CHAN; i++)
			{
				if (chan[i].prn > 0)
				{
	#ifdef FLOAT_CARR_PHASE
					iTable = ((int) floor(chan[i].carr_phase*512.0)) & 0x1ff;
	#else
					iTable = (chan[i].carr_phase >> 16) & 0x1ff; // 9-bit index
	#endif

					ip = chan[i].dataBit * chan[i].rangingCode * cosTable512[iTable] * gain[i];
					qp = chan[i].dataBit * chan[i].rangingCode * sinTable512[iTable] * gain[i];

					// NH modulations is used for D1 Navigation message type
					// PRN > 5 are D1 Nav Mssgs
					if (chan[i].prn > 5)
					{
						ip = ip  * NH[chan[i].icode];
						qp = qp  * NH[chan[i].icode];
					}

					// Accumulate for all visible satellites
					q_acc += qp;
					i_acc += ip;

					// Update code phase
					chan[i].code_phase += chan[i].f_code * delt;

					if (chan[i].code_phase >= RC_SEQ_LEN)
					{
						chan[i].code_phase -= RC_SEQ_LEN;
						chan[i].icode++;

						 // 20 RC codes = 1 navigation data bit for D1
						 //  2 RC codes = 1 navigation data bit for D2
						if (chan[i].icode >= 20 || 
							(chan[i].prn <= 5 && chan[i].icode >= 2))
						{
							chan[i].icode = 0;
							chan[i].ibit++;

							if (chan[i].ibit >= 30) // 30 navigation data bits = 1 word
							{
								chan[i].ibit = 0;
								chan[i].iword++;
								if (chan[i].iword >= N_DWRD)
									chan[i].iword = N_DWRD_SBF; // Wrap to SF1, aligning 50-word cycle with 30s data update
							}

							// Set new navigation data bit
							chan[i].dataBit = (int)((chan[i].dwrd[chan[i].iword]>>(29-chan[i].ibit)) & 0x1UL)*2-1;
						}
					}

					// Set current code chip
					// !W: two times rec shape pulse conversion 
					chan[i].rangingCode = chan[i].rc[(int)chan[i].code_phase];  //*2-1;

					// Update carrier phase
	#ifdef FLOAT_CARR_PHASE
					chan[i].carr_phase += chan[i].f_carr * delt;
					chan[i].carr_phase -= floor(chan[i].carr_phase);
	#else
					chan[i].carr_phase += chan[i].carr_phasestep;
	#endif
				}
			}

			// Scaled by 2^7
			i_acc = (i_acc+64)>>7;
			q_acc = (q_acc+64)>>7;

			// Add Gaussian noise to simulate realistic receiver conditions
			// Noise sigma ~30 gives realistic SNR for GNSS baseband simulation
			i_acc += (int)(gaussrand() * 30.0);
			q_acc += (int)(gaussrand() * 30.0);

			// Store I/Q samples into buffer
			iq_buff[isamp*2]   = (short)i_acc;
			iq_buff[isamp*2+1] = (short)q_acc;
		}

		if (data_format==SC01)
		{
			for (isamp=0; isamp<2*iq_buff_size; isamp++)
			{
				if (isamp%8==0)
					iq8_buff[isamp/8] = 0x00;

				iq8_buff[isamp/8] |= (iq_buff[isamp]>0?0x01:0x00)<<(7-isamp%8);
			}

			fwrite(iq8_buff, 1, iq_buff_size/4, fp);
		}
		else if (data_format==SC08)
		{
			for (isamp=0; isamp<2*iq_buff_size; isamp++)
				iq8_buff[isamp] = iq_buff[isamp]>>4; // 12-bit bladeRF -> 8-bit HackRF

			fwrite(iq8_buff, 1, 2*iq_buff_size, fp);
		} 
		else // data_format==SC16
		{
			fwrite(iq_buff, 2, 2*iq_buff_size, fp);
		}

		//
		// Update navigation message and channel allocation every 30 seconds
		//

		igrx = (int)(grx.sec*10.0+0.5);
		if (igrx%300 == 0) // Every 30 seconds
		{
			// Update navigation message
			for (int i=0; i<MAX_CHAN; i++)
			{
				if (chan[i].prn>0)
				{
					generateNavMsg(grx, &chan[i], 0);
				}
			}

			// Refresh ephemeris and subframes - Quick and dirty fix. Need more elegant way.
			for (svid=0; svid<MAX_SAT && (index_eph+1)<EPHEM_ARRAY_SIZE; svid++)
			{
				if (navmssg.eph[index_eph+1][svid].vflg == 1)
				{
					dt = subBeiDouTime(navmssg.eph[index_eph+1][svid].toc, grx);
					if (dt < SECONDS_IN_HOUR)
					{
						index_eph++;
						if (index_eph >= EPHEM_ARRAY_SIZE)
							index_eph = 0;

						for (int i=0; i<MAX_CHAN; i++)
						{
							// Generate new subframes if allocated
							if (chan[i].prn != 0) 
								eph2sbf(&navmssg, chan[i].sbf, index_eph, svid);
						}
					}
					break;
				}
			}

			// Update channel allocation
			if (!staticLocationMode)
				allocateChannel(chan, &navmssg, index_eph, grx, xyz[iumd]);
			else
				allocateChannel(chan, &navmssg, index_eph, grx, xyz[0]);

			// Show details about simulated channels
			if (verb == TRUE)
			{
				fprintf(stderr, "\n");
				for (int i=0; i<MAX_CHAN; i++)
				{
					if (chan[i].prn>0)
						fprintf(stderr, "%02d %6.1f %5.1f %11.1f %5.1f\n", chan[i].prn,
							chan[i].azel[0]*R2D, chan[i].azel[1]*R2D, chan[i].rho0.d, chan[i].rho0.iono_delay);
				}
			}
		}

		// Update receiver time
		grx = incBeiDouTime(grx, 0.1);

		// Update time counter
		fprintf(stderr, "\rTime into run = %4.1f", subBeiDouTime(grx, b0));
		fflush(stderr);
	}

	fprintf(stderr, "\nDone!\n");
	// Free I/Q buffers
	free(iq_buff);
	if (iq8_buff)
		free(iq8_buff);
	// Close file
	fclose(fp);

	return 0;
}
