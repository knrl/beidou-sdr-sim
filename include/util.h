
#ifndef UTIL_H
#define UTIL_H

#include <string.h>
#include <math.h>
#include <time.h>
#include "simcore.h"

void hex2bin(uint32_t hex, uint32_t *bin, uint8_t bin_length);
void separate_bits(uint32_t n, uint32_t *msb, uint32_t *lsb, int lsb_len);
void xyz2llh(const double *xyz, double *llh);
void llh2xyz(const double *llh, double *xyz);
void ltcmat(const double *llh, double t[3][3]);
void ecef2neu(const double *xyz, double t[3][3], double *neu);
void neu2azel(double *azel, const double *neu);
void subVect(double *y, const double *x1, const double *x2);
double normVect(const double *x);
double dotProd(const double *x1, const double *x2);

#endif //UTIL_H