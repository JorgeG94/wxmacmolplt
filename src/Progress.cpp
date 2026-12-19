/*
 * (c) 2006 Iowa State University
 *     see the LICENSE file in the top level directory
 */

#include "Progress.h"

static Progress * MakePlainProgress(void) { return new Progress; }
static Progress::Factory gProgressFactory = MakePlainProgress;

Progress * Progress::Create(void) {
	return gProgressFactory();
}

void Progress::SetFactory(Factory f) {
	gProgressFactory = f ? f : MakePlainProgress;
}
