/*
 * Where the metalquicha and terco executables are: one setting for the whole
 * application, kept in wxConfig under /Programs, and who is to hear of a change.
 * Used from the GUI thread only.
 */
#ifndef PROGRAMPATHS_H
#define PROGRAMPATHS_H

#include "ProgramInput.h"

#include <wx/wx.h>

#include <functional>

/// "metalquicha" or "terco".
wxString ProgramName(mmp::InputProgram program);

/// The saved path without surrounding blanks; empty when there is none.
wxString ProgramPath(mmp::InputProgram program);

enum class ProgramPathState { Empty, NotFullPath, NotExecutable, Usable };

/// Whether a program can be started from path; surrounding blanks do not count.
ProgramPathState CheckProgramPath(const wxString & path);

/**
 * Hears of changed paths while it exists. It must not be destroyed, nor another
 * one be made, from inside a callback.
 */
class ProgramPathWatch {
public:
	using Changed = std::function<void(mmp::InputProgram)>;

	explicit ProgramPathWatch(Changed changed);
	~ProgramPathWatch();

	ProgramPathWatch(const ProgramPathWatch &) = delete;
	ProgramPathWatch & operator=(const ProgramPathWatch &) = delete;

	void Notify(mmp::InputProgram program) const { changed_(program); }

private:
	Changed changed_;
};

/**
 * Saves a path, without surrounding blanks, and writes the configuration out.
 * When it differs from the saved one, every watch but source hears of it.
 */
void SetProgramPath(mmp::InputProgram program, const wxString & path,
					const ProgramPathWatch * source = nullptr);

/// Asks for a program's executable, starting at path; path is the choice when
/// true is returned.
bool BrowseForProgram(wxWindow * parent, mmp::InputProgram program, wxString & path);

#endif
