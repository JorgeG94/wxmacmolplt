// Compile-only check: Internals.h is the first include, so it must bring in
// everything it uses (see core_headers_test in CMakeLists.txt).
#include "Internals.h"

int HeaderFirst_Internals(void) {return 0;}
