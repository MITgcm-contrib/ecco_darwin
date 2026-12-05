#ifndef SHELFICE_OPTIONS_H
#define SHELFICE_OPTIONS_H
#include "PACKAGES_CONFIG.h"
#include "CPP_OPTIONS.h"

#ifdef ALLOW_SHELFICE
C     Package-specific Options & Macros go here

C     wetdry_shelfice: no remeshing (r* coordinate), no ISOMIP melt
#undef ALLOW_ISOMIP_TD
#undef SHI_ALLOW_GAMMAFRICT
#undef ALLOW_SHELFICE_REMESHING

#endif /* ALLOW_SHELFICE */
#endif /* SHELFICE_OPTIONS_H */
