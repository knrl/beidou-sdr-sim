/*------------------------------------------------------------------------------
*
* @author: Mehmet Kaan Erol
*
------------------------------------------------------------------------------*/

#include "../include/beidou_subframe.h"
#include <math.h>

uint32_t toe1_s2;

void BeiDouD1Subframe1_decode(BeiDouNavData *data, uint8_t svId, BeiDouD1Subframe1 *b1_data)
{
    const double PI = 3.14159265358979323846;
    data->eph1[svId-1].Toc            = exp2_3   * 
        merge_two_u(b1_data->word3.toc_msb, b1_data->word4.toc_lsb, 8);
    data->eph1[svId-1].a0_s_f64       = exp2_n33 * 
        merge_two_s(b1_data->word8.a0_msb, b1_data->word9.a0_lsb, 17);
    data->eph1[svId-1].a1_ss_f64      = exp2_n50 * 
        merge_two_s(b1_data->word9.a1_msb,b1_data->word10.a1_lsb, 17);
    data->eph1[svId-1].a2_ss2_f64     = exp2_n66 * b1_data->word8.a2;
    data->eph1[svId-1].AODE_f64       = b1_data->word10.aode;
    data->eph1[svId-1].BDTweek_s32    = b1_data->word3.wn;
    data->eph1[svId-1].uraIndex_u8    = b1_data->word2.urai;
    data->eph1[svId-1].ura_f64        = get_ura_from_urai(data->eph1[svId-1].uraIndex_u8);
    data->eph1[svId-1].svHealth_u8    = b1_data->word2.sath1;
    data->eph1[svId-1].tgd1_s_f64     = exp1_n1  * exp1_n9 * b1_data->word4.tgd1;
    data->eph1[svId-1].tgd2_s_f64     = exp1_n1  * exp1_n9 *
        merge_two_s(b1_data->word4.tgd2_msb, b1_data->word5.tgd2_lsb, 6);
    data->eph1[svId-1].AODC_u16       = b1_data->word2.aodc;
    data->eph1[svId-1].Sow            = merge_two_u(b1_data->word1.sow_msb, b1_data->word2.sow_lsb, 12);

    // Ionospheric delay model parameters
    data->iono.alpha0_f64          = exp2_n30 * b1_data->word5.alpha0;
    data->iono.alpha1_f64          = exp2_n27 * b1_data->word5.alpha1;
    data->iono.alpha2_f64          = exp2_n24 * b1_data->word6.alpha2;
    data->iono.alpha3_f64          = exp2_n24 * b1_data->word6.alpha3;
    data->iono.beta0_f64           = exp2_11  * merge_two_u(b1_data->word6.beta0_msb, b1_data->word7.beta0_lsb, 2);
    data->iono.beta1_f64           = exp2_14  * b1_data->word7.beta1;
    data->iono.beta2_f64           = exp2_16  * b1_data->word7.beta2;
    data->iono.beta3_f64           = exp2_16  * merge_two_u(b1_data->word7.beta3_msb, b1_data->word8.beta3_lsb, 4);
}

void BeiDouD1Subframe2_decode(BeiDouNavData *data, uint8_t svId, BeiDouD1Subframe2 *b2_data)
{
    const double PI = 3.14159265358979323846;
    data->eph1[svId-1].Crs_m_f64           = exp2_n6  *
        merge_two_s(b2_data->word8.crs_msb, b2_data->word9.crs_lsb, 10);
    data->eph1[svId-1].deltaN_rad_sec_f64  = exp2_n43 * PI *
        merge_two_s(b2_data->word2.delta_n_msb, b2_data->word3.delta_n_lsb, 6);
    data->eph1[svId-1].m0_rad_f64          = exp2_n31 * PI *
        merge_two_s(b2_data->word4.m0_msb, b2_data->word5.m0_lsb,12);
    data->eph1[svId-1].Cuc_rad_f64         = exp2_n31 * 
        merge_two_s(b2_data->word3.cuc_msb, b2_data->word4.cuc_lsb, 2);
    data->eph1[svId-1].ecc_f64             = exp2_n33 *
        merge_two_u(b2_data->word5.e_msb, b2_data->word6.e_lsb, 22);
    data->eph1[svId-1].Cus_rad_f64         = exp2_n31 * b2_data->word7.cus;
    data->eph1[svId-1].sqrtA_f64           = exp2_n19 *
        merge_two_u(b2_data->word9.sqrt_a_msb, b2_data->word10.sqrt_a_lsb, 20);
    data->eph1[svId-1].Crc_m_f64           = exp2_n6  *
        merge_two_s(b2_data->word7.crc_msb, b2_data->word8.crc_lsb, 14);
    data->eph1[svId-1].toe1 = b2_data->word10.toe;
}

void BeiDouD1Subframe3_decode(BeiDouNavData *data, uint8_t svId, BeiDouD1Subframe3 *b3_data)
{
    const double PI = 3.14159265358979323846;
    data->eph1[svId-1].Toe                 = exp2_3   * merge_two_u(
        merge_two_u(data->eph1[svId-1].toe1, b3_data->word2.toe_msb, 10), b3_data->word3.toe_lsb, 5);
    data->eph1[svId-1].Cic_rad_f64         = exp2_n31 * 
        merge_two_s(b3_data->word4.cic_msb, b3_data->word5.cic_lsb, 11);
    data->eph1[svId-1].omega0_rad_f64      = exp2_n31 * PI *
        merge_two_s(b3_data->word8.omega0_msb, b3_data->word9.omega0_lsb, 11);
    data->eph1[svId-1].Cis_rad_f64         = exp2_n31 *
        merge_two_s(b3_data->word6.cis_msb, b3_data->word7.cis_lsb, 9);
    data->eph1[svId-1].i0_rad_f64          = exp2_n31 * PI *
        merge_two_u(b3_data->word3.i0_msb, b3_data->word4.i0_lsb, 15);
    data->eph1[svId-1].omega_rad_f64       = exp2_n31 * PI *
        merge_two_s(b3_data->word9.w_msb, b3_data->word10.w_lsb, 21);
    data->eph1[svId-1].OMGdot_rad_f64      = exp2_n43 * PI *
        merge_two_s(b3_data->word5.omega_msb, b3_data->word6.omega_lsb, 13);
    data->eph1[svId-1].IDOT_rad_sec_f64    = exp2_n43 * PI *
        merge_two_s(b3_data->word7.idot_msb, b3_data->word8.idot_lsb, 1);
}

void BeiDouD1Subframe1_parse(uint32_t *word, BeiDouD1Subframe1 *b1_data)
{
    b1_data->word1.word = word[0];
    b1_data->word2.word = word[1];
    b1_data->word3.word = word[2];
    b1_data->word4.word = word[3];
    b1_data->word5.word = word[4];
    b1_data->word6.word = word[5];
    b1_data->word7.word = word[6];
    b1_data->word8.word = word[7];
    b1_data->word9.word = word[8];
    b1_data->word10.word = word[9];
}

void BeiDouD1Subframe2_parse(uint32_t *word, BeiDouD1Subframe2 *b2_data)
{
    b2_data->word1.word = word[0];
    b2_data->word2.word = word[1];
    b2_data->word3.word = word[2];
    b2_data->word4.word = word[3];
    b2_data->word5.word = word[4];
    b2_data->word6.word = word[5];
    b2_data->word7.word = word[6];
    b2_data->word8.word = word[7];
    b2_data->word9.word = word[8];
    b2_data->word10.word = word[9];
}

void BeiDouD1Subframe3_parse(uint32_t *word, BeiDouD1Subframe3 *b3_data)
{
    b3_data->word1.word = word[0];
    b3_data->word2.word = word[1];
    b3_data->word3.word = word[2];
    b3_data->word4.word = word[3];
    b3_data->word5.word = word[4];
    b3_data->word6.word = word[5];
    b3_data->word7.word = word[6];
    b3_data->word8.word = word[7];
    b3_data->word9.word = word[8];
    b3_data->word10.word = word[9];
}

uint32_t merge_two_u(uint32_t a, uint32_t b, int n)
{
    return (a << n) + b;
}

int32_t merge_two_s(int32_t a, uint32_t b, int n)
{
    return (a << n) + b;
}

double get_ura_from_urai(uint8_t urai)
{
    if (urai >= 0 && urai < 6){
            if (urai == 1){
                return (double) 2.8;
            } 
            else if (urai == 3){
                return (double) 5.7;
            }
            else if (urai == 5){
                return (double) 11.3;
            }
            else{
                return (double) pow(2, (urai / 2) + 1);
            }
        }
        else if (urai >= 6 && urai < 15){
            return (double) pow(2, (urai - 2));
        } // If urai=15, it means the satellite is in maneuver or there is no accuracy prediction
        else if (urai == 15){
            return 0;
        }
    return -1;
}

gtime_t bdt2gpst(gtime_t t, double sec){
    double tt;
    t.sec += 14.0; 
    tt = floor(t.sec); 
    t.time += (int) tt; 
    t.sec -= tt;
    return t;
}

gtime_t bdt2time(int week, double sec){
    double bdt0[6] = {2006,1,1,0,0,0};

    gtime_t t = epoch2time(bdt0);

    if (sec < -1e9 || 1e9 < sec) sec = 0.0;
    t.time += 86400 * 7 * week + (int)sec;
    t.sec = sec - (int)sec;
    return t;
}

gtime_t epoch2time(const double *ep){
    const int doy[] = {1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335};
    gtime_t time = { 0 };
    int days, sec, year = (int)ep[0], mon = (int)ep[1], day = (int)ep[2];
    
    if (year < 1970 || 2099 < year || mon < 1 || 12 < mon) return time;
    
    /* leap year if year%4==0 in 1901-2099 */
    days = (year - 1970) * 365 + (year - 1969) / 4 + doy[mon - 1] + day - 2 + (year % 4 == 0 && mon >= 3 ? 1 : 0);
    sec = (int) floor(ep[5]);
    time.time = (time_t)days * 86400 + (int)ep[3] * 3600 + (int)ep[4] * 60 + sec;
    time.sec = ep[5] - sec;
    return time;
}
