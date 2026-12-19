/*
 * Conversions between the core library's plain types and wxWidgets types,
 * for app code that passes core data to wx or back.
 */

#ifndef MMP_WX_CORE_CONVERT_H
#define MMP_WX_CORE_CONVERT_H

#include "Globals.h"
#include "Prefs.h"
#include <wx/gdicmn.h>
#include <wx/string.h>

inline wxRect ToWx(const WindowRect & r) { return wxRect(r.x, r.y, r.width, r.height); }

inline WindowRect FromWx(const wxRect & r) {
	WindowRect w;
	w.x = r.x; w.y = r.y; w.width = r.width; w.height = r.height;
	return w;
}

inline ScreenPoint ToScreenPoint(const wxPoint & p) { return ScreenPoint(p.x, p.y); }

/// The element symbol for atom type n (0-based), as a wxString.
inline wxString AtomLabel(const WinPrefs * prefs, long n) {
	return wxString::FromUTF8(prefs->GetAtomLabel(n).c_str());
}

inline std::string ToStd(const wxString & s) { return std::string(s.mb_str(wxConvUTF8)); }

#endif
