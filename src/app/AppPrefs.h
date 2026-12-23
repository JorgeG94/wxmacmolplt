/*
 * The application's preferences, created and destroyed by MpApp (main.cpp).
 * The core takes the preferences it uses as arguments.
 */
#ifndef APP_PREFS_H
#define APP_PREFS_H

class WinPrefs;

/// The preferences in use: the factory defaults with the user's file read over them.
extern WinPrefs * gPreferences;
/// The factory defaults, from the MacMolPlt.Prefs.xml resource.
extern WinPrefs * gPrefDefaults;

#endif
