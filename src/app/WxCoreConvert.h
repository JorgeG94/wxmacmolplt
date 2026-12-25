/*
 * Conversions between the core library's plain types and wxWidgets types,
 * for app code that passes core data to wx or back.
 */

#ifndef MMP_WX_CORE_CONVERT_H
#define MMP_WX_CORE_CONVERT_H

#include "Globals.h"
#include "Prefs.h"
#include "RenderedImage.h"
#include <wx/gdicmn.h>
#include <wx/image.h>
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

/// The pixels of a rendered image as a wxImage, with its alpha channel only if
/// asked for. Invalid if the image is, or if there is no memory for it.
inline wxImage ToWxImage(const RenderedImage & image, bool withAlpha = false) {
	if (!image.IsValid()) return wxImage();
	wxImage result(image.width, image.height, false);
	if (!result.IsOk()) return result;
	if (withAlpha) result.InitAlpha();
	unsigned char * rgb = result.GetData();
	unsigned char * alpha = withAlpha ? result.GetAlpha() : nullptr;
	const size_t pixels = static_cast<size_t>(image.width) * image.height;
	for (size_t i = 0; i < pixels; i++) {
		rgb[3 * i] = image.rgba[4 * i];
		rgb[3 * i + 1] = image.rgba[4 * i + 1];
		rgb[3 * i + 2] = image.rgba[4 * i + 2];
		if (alpha) alpha[i] = image.rgba[4 * i + 3];
	}
	return result;
}

inline std::string ToStd(const wxString & s) { return std::string(s.mb_str(wxConvUTF8)); }

#endif
