#ifdef GEOSTATS_INLINE
#undef GEOSTATS_INLINE
#endif

// hacky trick to define uint in windows systems.
// NOTE: this belongs elsewhere!
#ifdef _WIN32
typedef unsigned int uint;
#endif

#ifndef STATIC_GEOSTATSLIB
#define GEOSTATS_INLINE inline
#else
#define GEOSTATS_INLINE
#endif
