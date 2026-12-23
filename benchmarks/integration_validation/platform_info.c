#include <float.h>

void llkr_platform_info(int *out)
{
    out[0] = sizeof(double);
    out[1] = DBL_MANT_DIG;
    out[2] = DBL_MIN_EXP;
    out[3] = DBL_MAX_EXP;
    out[4] = sizeof(long double);
    out[5] = LDBL_MANT_DIG;
    out[6] = LDBL_MIN_EXP;
    out[7] = LDBL_MAX_EXP;
#ifdef DBL_HAS_SUBNORM
    out[8] = DBL_HAS_SUBNORM;
#else
    out[8] = -1;
#endif
#ifdef LDBL_HAS_SUBNORM
    out[9] = LDBL_HAS_SUBNORM;
#else
    out[9] = -1;
#endif
    out[10] = FLT_RADIX;
}
