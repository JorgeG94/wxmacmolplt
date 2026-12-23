/*
 * (c) 2006 Iowa State University
 *     see the LICENSE file in the top level directory
 */

#include "Progress.h"

static std::unique_ptr<Progress> MakePlainProgress(void) { return std::make_unique<Progress>(); }
static Progress::Factory gProgressFactory = MakePlainProgress;

std::unique_ptr<Progress> Progress::Create(void) { return gProgressFactory(); }

void Progress::SetFactory(Factory f) {
	gProgressFactory = f ? f : MakePlainProgress;
}
