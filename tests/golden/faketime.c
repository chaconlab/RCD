/* faketime.c: pin time() so rcd's seed = time(0)+pid is reproducible.
   gcc -O2 -fPIC -shared -o faketime.so faketime.c */
#include <time.h>
#ifndef FIXED
#define FIXED 1700000000
#endif
time_t time(time_t *t) { if (t) *t = (time_t) FIXED; return (time_t) FIXED; }
