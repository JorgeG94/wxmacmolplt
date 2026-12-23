/*
 * The preferences of a core test program: the core has no global ones, so each
 * test executable owns this set and passes gPreferences to what it tests.
 */
#ifndef TEST_PREFS_H
#define TEST_PREFS_H

#include "Prefs.h"

inline PreferenceSet gTestPreferences;
inline WinPrefs * const gPreferences = &gTestPreferences.current;

/// Reads the defaults file and makes it the current preferences.
inline bool LoadTestPreferences(const char * defaultsFile) {
	return gTestPreferences.Load(defaultsFile);
}

#endif
