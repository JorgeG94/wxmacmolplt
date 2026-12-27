/*
 * What the windows of the Workflows menu that go in steps have in common: the
 * box of a step, and how frames and atoms are named.
 */

#ifndef WORKFLOWCONTROLS_H
#define WORKFLOWCONTROLS_H

#include <wx/wx.h>

#include <initializer_list>
#include <memory>
#include <vector>

class Frame;
class MoleculeData;
class WinPrefs;

/// The width of the texts of a step, which wrap.
const int kWorkflowTextWidth = 560;

/// The box of one step: rows of controls below each other.
class WorkflowStep {
public:
	WorkflowStep(wxWindow * panel, wxSizer * sizer, const wxString & title);
	wxWindow * Parent() const { return box_->GetStaticBox(); }

	wxStaticText * Text(int lines);
	void Row(std::initializer_list<wxWindow *> controls);
	void Wide(wxWindow * control);

	/// A button and a label to put in a row.
	wxButton * Button(const wxString & label, const wxString & tip) const;
	wxStaticText * Label(const wxString & label) const;

private:
	wxStaticBoxSizer * box_; ///< owned by the sizer it is in
};

/// Sets a text of WorkflowStep::Text, in as many lines as it takes.
void SetWrapped(wxStaticText & text, const wxString & label);

/// The first few names with commas between, and how many more there are.
wxString NamedList(const std::vector<wxString> & names);
/// The label and number of an atom, such as C1.
wxString AtomName(const WinPrefs & prefs, const Frame & frame, long atom);

/// The place of the frame in the molecule, from 0; -1 for null or one that is not there.
long FrameIndex(const MoleculeData & data, const Frame * frame);
/// Number, formula and size of a frame of the molecule; empty for null.
wxString DescribeFrame(const MoleculeData & data, const Frame * frame);

/// Reads a file. Null if that fails, with the reason in problem.
std::unique_ptr<MoleculeData> ReadMolecule(const wxString & path, const WinPrefs & prefs,
										   wxString & problem);

#endif
