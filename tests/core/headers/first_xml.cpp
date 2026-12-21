// Compile-only check: XML.hpp is the first include, so it must bring in
// everything it uses (see core_headers_test in CMakeLists.txt).
#include "XML.hpp"

int HeaderFirst_XML(void) {return 0;}
