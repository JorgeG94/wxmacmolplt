// Compile-only check: Gradient.h is the first include, so it must bring in
// everything it uses (see core_headers_test in CMakeLists.txt).
#include "Gradient.h"

int HeaderFirst_Gradient(void) {return 0;}
