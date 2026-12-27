#include "workflowcontrols.h"

#include "FileReader.h"
#include "Fragmentation.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "WxCoreConvert.h"

#include <algorithm>
#include <cstddef>

namespace {

/// Bonds named one by one; the rest are only counted.
const std::size_t kNamed = 6;

} // namespace

WorkflowStep::WorkflowStep(wxWindow * panel, wxSizer * sizer, const wxString & title)
	: box_(new wxStaticBoxSizer(wxVERTICAL, panel, title)) {
	sizer->Add(box_, 0, wxEXPAND | wxLEFT | wxRIGHT | wxTOP, 6);
}

wxStaticText * WorkflowStep::Text(int lines) {
	wxStaticText * text = new wxStaticText(
		Parent(), wxID_ANY, wxEmptyString, wxDefaultPosition,
		wxSize(kWorkflowTextWidth, lines * (Parent()->GetCharHeight() + 5)), wxST_NO_AUTORESIZE);
	box_->Add(text, 0, wxEXPAND | wxALL, 4);
	return text;
}

void WorkflowStep::Row(std::initializer_list<wxWindow *> controls) {
	wxBoxSizer * row = new wxBoxSizer(wxHORIZONTAL);
	for (wxWindow * control : controls) row->Add(control, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 8);
	box_->Add(row, 0, wxEXPAND | wxALL, 4);
}

void WorkflowStep::Wide(wxWindow * control) {
	box_->Add(control, 0, wxEXPAND | wxLEFT | wxRIGHT, 4);
}

wxButton * WorkflowStep::Button(const wxString & label, const wxString & tip) const {
	wxButton * button = new wxButton(Parent(), wxID_ANY, label);
	button->SetToolTip(tip);
	return button;
}

wxStaticText * WorkflowStep::Label(const wxString & label) const {
	return new wxStaticText(Parent(), wxID_ANY, label);
}

void SetWrapped(wxStaticText & text, const wxString & label) {
	text.SetLabel(label);
	text.Wrap(std::max(text.GetSize().GetWidth(), kWorkflowTextWidth));
}

wxString NamedList(const std::vector<wxString> & names) {
	wxString text;
	for (std::size_t i = 0; i < names.size() && i < kNamed; i++)
		text += (i ? wxT(", ") : wxT("")) + names[i];
	if (names.size() > kNamed) text += wxString::Format(_(" and %zu more"), names.size() - kNamed);
	return text;
}

wxString AtomName(const WinPrefs & prefs, const Frame & frame, long atom) {
	return AtomLabel(&prefs, frame.GetAtomType(atom) - 1).Trim() +
		   wxString::Format(wxT("%ld"), atom + 1);
}

long FrameIndex(const MoleculeData & data, const Frame * frame) {
	for (long i = 0; frame && i < data.GetNumFrames(); i++)
		if (data.GetFrame(i) == frame) return i;
	return -1;
}

wxString DescribeFrame(const MoleculeData & data, const Frame * frame) {
	if (!frame) return wxEmptyString;
	const long atoms = frame->GetNumAtoms();
	wxString text = wxString::Format(_("Frame %ld: "), FrameIndex(data, frame) + 1);
	if (atoms == 0) return text + _("no atoms yet");
	std::vector<int> elements;
	for (const mpAtom & atom : frame->GetAtoms()) elements.push_back(atom.GetType());
	text += wxString::FromUTF8(mmp::HillFormula(elements).c_str()) + wxT(", ") +
			wxString::Format(wxPLURAL("%ld atom", "%ld atoms", atoms), atoms);
	if (frame == data.GetCurrentFramePtr()) text += _(" (shown)");
	return text;
}

std::unique_ptr<MoleculeData> ReadMolecule(const wxString & path, const WinPrefs & prefs,
										   wxString & problem) {
	const wxBusyCursor busy;
	auto file = std::make_unique<MoleculeData>(nullptr);
	Progress progress;
	WinPrefs own(prefs); // a CML file may bring its own
	FileReader reader(file.get(), &own, &progress);
	if (reader.ReadFile(ToStd(path)) <= 0) {
		const char * const reason = reader.AbortMessage();
		problem = reason ? wxString::FromUTF8(reason) : wxString(_("The file could not be read."));
		return nullptr;
	}
	return file;
}
