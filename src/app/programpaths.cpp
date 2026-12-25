#include "programpaths.h"

#include <wx/config.h>
#include <wx/filename.h>

#include <algorithm>
#include <utility>
#include <vector>

namespace {

wxString Key(mmp::InputProgram program) {
	return program == mmp::InputProgram::Terco ? wxT("/Programs/terco")
											   : wxT("/Programs/metalquicha");
}

wxString Trimmed(wxString text) {
	text.Trim(true).Trim(false);
	return text;
}

/// The watches that exist; they add and remove themselves.
std::vector<const ProgramPathWatch *> & Watches() {
	static std::vector<const ProgramPathWatch *> watches;
	return watches;
}

} // namespace

wxString ProgramName(mmp::InputProgram program) {
	return program == mmp::InputProgram::Terco ? wxT("terco") : wxT("metalquicha");
}

wxString ProgramPath(mmp::InputProgram program) {
	return Trimmed(wxConfigBase::Get()->Read(Key(program), wxEmptyString));
}

ProgramPathState CheckProgramPath(const wxString & path) {
	const wxString trimmed = Trimmed(path);
	if (trimmed.empty()) return ProgramPathState::Empty;
	const wxFileName file(trimmed);
	if (!file.IsAbsolute()) return ProgramPathState::NotFullPath;
	if (!file.FileExists() || !file.IsFileExecutable()) return ProgramPathState::NotExecutable;
	return ProgramPathState::Usable;
}

ProgramPathWatch::ProgramPathWatch(Changed changed) : changed_(std::move(changed)) {
	Watches().push_back(this);
}

ProgramPathWatch::~ProgramPathWatch() {
	Watches().erase(std::remove(Watches().begin(), Watches().end(), this), Watches().end());
}

void SetProgramPath(mmp::InputProgram program, const wxString & path,
					const ProgramPathWatch * source) {
	const wxString trimmed = Trimmed(path);
	if (trimmed == ProgramPath(program)) return;
	wxConfigBase::Get()->Write(Key(program), trimmed);
	wxConfigBase::Get()->Flush();
	for (const ProgramPathWatch * watch : Watches())
		if (watch != source) watch->Notify(program);
}

bool BrowseForProgram(wxWindow * parent, mmp::InputProgram program, wxString & path) {
	const wxFileName current(Trimmed(path));
	wxFileDialog dialog(parent,
						wxString::Format(_("Choose the %s executable"), ProgramName(program)),
						current.GetPath(), current.GetFullName(), wxFileSelectorDefaultWildcardStr,
						wxFD_OPEN | wxFD_FILE_MUST_EXIST);
	if (dialog.ShowModal() != wxID_OK) return false;
	path = dialog.GetPath();
	return true;
}
