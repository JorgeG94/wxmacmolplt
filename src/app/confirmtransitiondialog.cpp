#include "Globals.h"
#include "mmp_gl.h"

#include "wx/wxprec.h"

#include "wx/wx.h"

#include "Frame.h"
#include "MolDisplayWin.h"
#include "MoleculeData.h"
#include "confirmtransitiondialog.h"
#include "workflowcontrols.h"

#include <wx/listctrl.h>

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <memory>

namespace {

/// An imaginary mode below this, in cm^-1, may be noise of the calculation.
const float kSmall = 50.0f;

bool HasModes(const Frame & frame) { return frame.GetNumberNormalModes() > 0; }

} // namespace

ConfirmTransitionDialog::ConfirmTransitionDialog(MolDisplayWin * parent)
	: wxFrame(parent, wxID_ANY, _("Confirm Transition State"), wxDefaultPosition, wxDefaultSize,
			  wxCAPTION | wxRESIZE_BORDER | wxSYSTEM_MENU | wxCLOSE_BOX),
	  parent_(parent) {
	CreateMenus();
	CreateControls();
	Bind(wxEVT_CLOSE_WINDOW, &ConfirmTransitionDialog::OnCloseWindow, this);
	UpdateWindowTitle();
	parent_->StopAnimations();

	// A document saved from this workflow has the reactant first, the product last and the
	// transition state between them
	const MoleculeData & data = *parent_->GetData();
	const long last = data.GetNumFrames() - 1;
	for (long i = last; i >= 0 && !transition_; i--)
		if (HasModes(*data.GetFrame(i))) transition_ = data.GetFrame(i);
	const Frame * const first = data.GetFrame(0);
	const Frame * const end = data.GetFrame(last);
	if (end != first && !HasModes(*first) && !HasModes(*end) && mmp::CanStartPath(*first) &&
		mmp::CanStartPath(*end) && mmp::SameAtoms(*first, *end)) {
		reactant_ = first;
		product_ = end;
	}
	FindModes();
	FrameChanged();
	Fit();
	SetMinSize(GetSize());
	Centre();
}

void ConfirmTransitionDialog::CreateMenus() {
	wxMenuBar * menuBar = new wxMenuBar;
	wxMenu * file = new wxMenu;
	file->Append(wxID_NEW, _("&New\tCtrl+N"));
	file->Append(wxID_OPEN, _("&Open ...\tCtrl+O"));
	file->Append(wxID_CLOSE, _("&Close Window\tCtrl+W"));
	file->AppendSeparator();
	file->Append(wxID_EXIT, _("&Quit\tCtrl+Q"));
	menuBar->Append(file, _("&File"));
	wxMenu * edit = new wxMenu;
	edit->Append(wxID_PREFERENCES, _("Global Pr&eferences"));
	menuBar->Append(edit, _("&Edit"));
	wxMenu * window = new wxMenu;
	window->Append(MMP_MOLECULEDISPLAYWINDOW, _("&Molecule Display"));
	window->Append(MMP_FREQUENCIESWINDOW, _("&Frequencies"));
	window->Append(MMP_INPUTBUILDERWINDOW, _("&Input Builder"));
	menuBar->Append(window, _("&Subwindow"));
	SetMenuBar(menuBar);

	Bind(wxEVT_MENU, &ConfirmTransitionDialog::OnClose, this, wxID_CLOSE);
}

void ConfirmTransitionDialog::CreateControls() {
	panel_ = new wxPanel(this);
	wxBoxSizer * outer = new wxBoxSizer(wxVERTICAL);
	panel_->SetSizer(outer);
	CreateEndControls(outer);
	CreateSearchControls(outer);
	CreateResultControls(outer);
	CreateModeControls(outer);
	// Two lines high, so that a message does not change the window
	message_ =
		new wxStaticText(panel_, wxID_ANY, wxEmptyString, wxDefaultPosition,
						 wxSize(kWorkflowTextWidth, 2 * (GetCharHeight() + 5)), wxST_NO_AUTORESIZE);
	outer->Add(message_, 0, wxEXPAND | wxALL, 10);

	wxBoxSizer * frameSizer = new wxBoxSizer(wxVERTICAL);
	frameSizer->Add(panel_, 1, wxEXPAND);
	SetSizer(frameSizer);
}

void ConfirmTransitionDialog::CreateEndControls(wxSizer * sizer) {
	WorkflowStep step(panel_, sizer, _("1. Reactant and product"));
	reactantText_ = step.Text(1);
	showReactant_ = step.Button(_("Show"), _("Show the reactant in the molecule window"));
	useAsReactant_ = step.Button(_("Use Frame Shown"),
								 _("Take the frame the molecule window shows as the reactant"));
	step.Row({showReactant_, useAsReactant_});
	productText_ = step.Text(1);
	showProduct_ = step.Button(_("Show"), _("Show the product in the molecule window"));
	useAsProduct_ = step.Button(_("Use Frame Shown"),
								_("Take the frame the molecule window shows as the product"));
	step.Row({showProduct_, useAsProduct_});
	showReactant_->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { ShowFrame(reactant_); });
	showProduct_->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { ShowFrame(product_); });
	useAsReactant_->Bind(wxEVT_BUTTON, &ConfirmTransitionDialog::OnUseAsReactant, this);
	useAsProduct_->Bind(wxEVT_BUTTON, &ConfirmTransitionDialog::OnUseAsProduct, this);
}

void ConfirmTransitionDialog::CreateSearchControls(wxSizer * sizer) {
	WorkflowStep step(panel_, sizer, _("2. Saddle search and frequencies"));
	searchText_ = step.Text(1);
	saddleSearch_ = step.Button(_("Set Up Saddle Search..."),
								_("Open the Input Builder on the structure shown, set to search "
								  "for a transition state and compute its frequencies. "
								  "metalquicha does the frequencies in a run of their own: open "
								  "the result of the search below, then set them up there"));
	step.Row({saddleSearch_});
	saddleSearch_->Bind(wxEVT_BUTTON, &ConfirmTransitionDialog::OnSaddleSearch, this);
}

void ConfirmTransitionDialog::CreateResultControls(wxSizer * sizer) {
	WorkflowStep step(panel_, sizer, _("3. Result"));
	resultText_ = step.Text(1);
	openResult_ = step.Button(_("Open Result..."),
							  _("Read the structure found and its normal modes from the output of "
								"the calculation into a frame of this molecule"));
	useAsTransition_ =
		step.Button(_("Use Frame Shown"),
					_("Take the frame the molecule window shows as the transition state"));
	frequencies_ = step.Button(_("Set Up Frequencies..."),
							   _("Open the Input Builder on the structure found, set to compute "
								 "its frequencies"));
	step.Row({openResult_, useAsTransition_, frequencies_});
	openResult_->Bind(wxEVT_BUTTON, &ConfirmTransitionDialog::OnOpenResult, this);
	useAsTransition_->Bind(wxEVT_BUTTON, &ConfirmTransitionDialog::OnUseAsTransition, this);
	frequencies_->Bind(wxEVT_BUTTON, &ConfirmTransitionDialog::OnFrequencies, this);
}

void ConfirmTransitionDialog::CreateModeControls(wxSizer * sizer) {
	WorkflowStep step(panel_, sizer, _("4. Imaginary mode"));
	modeChoice_ = new wxChoice(step.Parent(), wxID_ANY, wxDefaultPosition,
							   wxSize(GetTextExtent(wxT("00000.00i cm-1")).GetWidth() + 60, -1));
	showMode_ = step.Button(_("Show Arrows"),
							_("Show the transition state with the arrows of the mode, which point "
							  "towards the product"));
	animate_ = step.Button(_("Animate"), _("Move the atoms along the mode, or stop them"));
	step.Row({step.Label(_("Mode")), modeChoice_, showMode_, animate_});
	verdictLabel_ = step.Text(1);
	verdictLabel_->SetFont(verdictLabel_->GetFont().Bold());
	verdictText_ = step.Text(4);
	bondList_ = new wxListCtrl(step.Parent(), wxID_ANY, wxDefaultPosition,
							   wxSize(kWorkflowTextWidth, 6 * (GetCharHeight() + 8)),
							   wxLC_REPORT | wxLC_SINGLE_SEL);
	const wxString angstrom = wxString::FromUTF8(" (\xC3\x85)");
	int column = 0;
	for (const wxString & title :
		 {wxString(_("Bond")), wxString(_("Reaction")), _("Reactant") + angstrom,
		  _("Found") + angstrom, _("Product") + angstrom})
		bondList_->InsertColumn(column++, title, wxLIST_FORMAT_LEFT, kWorkflowTextWidth * 2 / 13);
	bondList_->InsertColumn(column, _("Along the mode"), wxLIST_FORMAT_LEFT,
							kWorkflowTextWidth * 3 / 13);
	step.Wide(bondList_);
	modeChoice_->Bind(wxEVT_CHOICE, [this](wxCommandEvent &) { ShowMode(); });
	showMode_->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { ShowMode(); });
	animate_->Bind(wxEVT_BUTTON, &ConfirmTransitionDialog::OnAnimate, this);
}

wxString ConfirmTransitionDialog::EndsProblem() const {
	if (!reactant_ || !product_)
		return _("The reactant and the product must be frames of this molecule: show each and "
				 "press Use Frame Shown.");
	if (!mmp::CanStartPath(*reactant_) || !mmp::CanStartPath(*product_))
		return _("The reactant and the product need atoms, none of them of effective fragments or "
				 "SIMOMM.");
	if (!mmp::SameAtoms(*reactant_, *product_))
		return _("The reactant and the product must have the same atoms in the same order. "
				 "Transition State Setup can match them.");
	return wxEmptyString;
}

wxString ConfirmTransitionDialog::ModeProblem() const {
	const wxString ends = EndsProblem();
	if (!ends.empty()) return ends;
	if (!transition_) return _("Open the result of the saddle search first.");
	if (!mmp::CanStartPath(*transition_) || !mmp::SameAtoms(*reactant_, *transition_))
		return _("The structure found must have the reactant's atoms in the same order.");
	if (!HasModes(*transition_))
		return _("The structure found has no normal modes. Next, set up its frequencies and open "
				 "their result.");
	if (modes_.empty())
		return _("No mode is imaginary, so the structure is a minimum, not a transition state. "
				 "Start the search from another structure of the path.");
	if (Mode() < 0 ||
		!transition_->GetFrequencies()->GetModeVectors(Mode(), transition_->GetNumAtoms()))
		return _("The file gives the imaginary mode without its vectors.");
	return wxEmptyString;
}

long ConfirmTransitionDialog::Mode() const {
	const int entry = modeChoice_->GetSelection();
	return entry >= 0 && static_cast<std::size_t>(entry) < modes_.size()
			   ? modes_[static_cast<std::size_t>(entry)]
			   : -1;
}

wxString ConfirmTransitionDialog::ModeName(long mode) const {
	return wxString::Format(
		wxT("%.0fi cm-1"), static_cast<double>(-transition_->GetFrequencies()->GetFrequency(mode)));
}

wxString ConfirmTransitionDialog::Headline(const mmp::ModeCheck & check) const {
	if (modes_.size() > 1) return _("Not a transition state yet");
	switch (check.match) {
		case mmp::ModeMatch::Connects:
			return _("Connects the reactant and the product");
		case mmp::ModeMatch::Partly:
			return _("Connects the reactant and the product only partly");
		case mmp::ModeMatch::Unrelated:
			break;
	}
	return _("Does not connect the reactant and the product");
}

wxString ConfirmTransitionDialog::Explanation(const mmp::ModeCheck & check) const {
	const wxString name = ModeName(Mode());
	wxString text;
	if (modes_.size() > 1) {
		text = wxString::Format(_("%zu modes are imaginary where a transition state has one. "),
								modes_.size());
		if (-transition_->GetFrequencies()->GetFrequency(modes_.back()) < kSmall)
			text += wxString::Format(
				_("One below %.0fi may be noise: converge the structure more tightly. "),
				static_cast<double>(kSmall));
	}
	switch (check.match) {
		case mmp::ModeMatch::Connects:
			text += wxString::Format(_("One way the mode at %s leads towards the reactant, the "
									   "other way towards the product."),
									 name);
			break;
		case mmp::ModeMatch::Partly: {
			std::vector<wxString> still;
			for (const mmp::ModeBond & bond : check.bonds)
				if (!bond.moves) still.push_back(BondName(bond.change));
			text += wxString::Format(_("The mode at %s goes between them"), name);
			text += still.empty() ? wxString(_(", but not in every way they differ."))
								  : _(" but hardly changes ") + NamedList(still) +
										_(", which may take another step.");
			break;
		}
		case mmp::ModeMatch::Unrelated:
			return text +
				   wxString::Format(_("The mode at %s is another motion. Animate it to see which, "
									  "and start the search from another structure of the path."),
									name);
	}
	if (check.bonds.empty())
		text += _(" No bond breaks or forms, so this compares where the atoms go.");
	return text + _(" This is the direction at this structure; a reaction path (IRC) from it "
					"shows where both ways end.");
}

wxString ConfirmTransitionDialog::BondName(const mmp::BondChange & bond) const {
	return AtomName(*parent_->GetPrefs(), *transition_, bond.atom1) + wxT("-") +
		   AtomName(*parent_->GetPrefs(), *transition_, bond.atom2);
}

void ConfirmTransitionDialog::ShowState() {
	const MoleculeData & data = *parent_->GetData();
	const Frame * const shown = data.GetCurrentFramePtr();
	const auto describe = [&data](const Frame * frame) {
		return frame ? DescribeFrame(data, frame) : wxString(_("none yet"));
	};
	reactantText_->SetLabel(_("Reactant: ") + describe(reactant_));
	productText_->SetLabel(_("Product: ") + describe(product_));
	showReactant_->Enable(reactant_ && reactant_ != shown);
	showProduct_->Enable(product_ && product_ != shown);
	useAsReactant_->Enable(reactant_ != shown);
	useAsProduct_->Enable(product_ != shown);

	const bool isEnd = shown == reactant_ || shown == product_;
	searchText_->SetLabel(isEnd ? wxString(_("Show the guess, a frame between the two, to start "
											 "from it."))
								: _("Starts from ") + DescribeFrame(data, shown));
	saddleSearch_->Enable(!isEnd && shown->GetNumAtoms() > 0);

	resultText_->SetLabel(transition_ ? _("Structure found: ") + DescribeFrame(data, transition_)
									  : wxString(_("None yet")));
	openResult_->Enable(EndsProblem().empty());
	useAsTransition_->Enable(transition_ != shown && !isEnd);
	frequencies_->Enable(transition_ != nullptr);
	ShowCheck();
}

void ConfirmTransitionDialog::ShowCheck() {
	const wxString problem = ModeProblem();
	modeChoice_->Enable(modes_.size() > 1);
	const bool hasMode =
		transition_ && Mode() >= 0 &&
		transition_->GetFrequencies()->GetModeVectors(Mode(), transition_->GetNumAtoms());
	showMode_->Enable(hasMode);
	animate_->Enable(hasMode);
	animate_->SetLabel(_("Animate"));

	bondList_->DeleteAllItems();
	if (!problem.empty()) {
		const bool minimum = transition_ && HasModes(*transition_) && modes_.empty();
		verdictLabel_->SetLabel(minimum ? wxString(_("Not a transition state")) : wxString());
		SetWrapped(*verdictText_, problem);
		return;
	}
	const mmp::ModeCheck check =
		mmp::CheckMode(*reactant_, *product_, *transition_, Mode(), *parent_->GetPrefs());
	verdictLabel_->SetLabel(Headline(check));
	SetWrapped(*verdictText_, Explanation(check));
	for (const mmp::ModeBond & bond : check.bonds) {
		const long row = bondList_->InsertItem(bondList_->GetItemCount(), BondName(bond.change));
		bondList_->SetItem(row, 1, bond.change.forms ? _("forms") : _("breaks"));
		int column = 2;
		for (double length : {bond.reactant, bond.transition, bond.product})
			bondList_->SetItem(row, column++, wxString::Format(wxT("%.2f"), length));
		bondList_->SetItem(row, column,
						   !bond.moves       ? _("hardly changes")
						   : bond.rate > 0.0 ? _("grows")
											 : _("shrinks"));
	}
}

void ConfirmTransitionDialog::ShowMessage(const wxString & message) {
	SetWrapped(*message_, message);
}

void ConfirmTransitionDialog::UpdateWindowTitle() {
	SetTitle(parent_->GetTitle() + wxT(" ") + _("Confirm Transition State"));
}

void ConfirmTransitionDialog::FrameChanged() {
	// The atoms are away from their places, and this comes for every step of them
	if (parent_->IsModeAnimated()) return;
	const MoleculeData & data = *parent_->GetData();
	for (const Frame ** frame : {&reactant_, &product_, &guess_})
		if (FrameIndex(data, *frame) < 0) *frame = nullptr;
	if (transition_ && FrameIndex(data, transition_) < 0) SetTransition(nullptr, false);
	ShowState();
	GetMenuBar()->UpdateMenus();
}

void ConfirmTransitionDialog::SetEnds(const Frame * reactant, const Frame * product) {
	reactant_ = reactant;
	product_ = product;
	if (transition_ == reactant_ || transition_ == product_) SetTransition(nullptr, false);
	FrameChanged();
}

void ConfirmTransitionDialog::ShowFrame(const Frame * frame) {
	const long index = FrameIndex(*parent_->GetData(), frame);
	if (index < 0) return;
	parent_->StopAnimations();
	if (frame == parent_->GetData()->GetCurrentFramePtr()) return;
	// Atoms that are not selected are dimmed, but not where none is
	parent_->SetHighliteMode(frame->GetNumAtomsSelected() > 0);
	parent_->ChangeFrames(index + 1);
}

void ConfirmTransitionDialog::FindModes() {
	modes_ = transition_ && mmp::CanStartPath(*transition_)
				 ? mmp::ImaginaryModes(*transition_, *parent_->GetPrefs())
				 : std::vector<long>();
	modeChoice_->Clear();
	for (long mode : modes_) modeChoice_->Append(ModeName(mode));
	if (!modes_.empty()) modeChoice_->SetSelection(0);
}

void ConfirmTransitionDialog::SetTransition(const Frame * frame, bool made) {
	transition_ = frame;
	transitionMade_ = made;
	FindModes();
}

void ConfirmTransitionDialog::ShowMode() {
	const long mode = Mode();
	if (mode < 0) return;
	ShowFrame(transition_);
	parent_->ChangeModes(mode); // shows the arrows
	if (ModeProblem().empty() &&
		!mmp::CheckMode(*reactant_, *product_, *transition_, mode, *parent_->GetPrefs()).forward) {
		wxCommandEvent unused;
		parent_->menuMoleculeInvertNormalMode(unused);
	}
	ShowState();
}

void ConfirmTransitionDialog::OnUseAsReactant(wxCommandEvent & WXUNUSED(event)) {
	parent_->StopAnimations();
	const Frame * const shown = parent_->GetData()->GetCurrentFramePtr();
	SetEnds(shown, product_ == shown ? nullptr : product_);
}

void ConfirmTransitionDialog::OnUseAsProduct(wxCommandEvent & WXUNUSED(event)) {
	parent_->StopAnimations();
	const Frame * const shown = parent_->GetData()->GetCurrentFramePtr();
	SetEnds(reactant_ == shown ? nullptr : reactant_, shown);
}

void ConfirmTransitionDialog::OnSaddleSearch(wxCommandEvent & WXUNUSED(event)) {
	parent_->StopAnimations();
	guess_ = parent_->GetData()->GetCurrentFramePtr();
	parent_->SetUpSaddleSearch();
	ShowMessage(_("Run the input, then open its result here."));
}

void ConfirmTransitionDialog::OnOpenResult(wxCommandEvent & WXUNUSED(event)) {
	wxFileDialog dialog(this, _("Choose the output of the calculation"), wxEmptyString,
						wxEmptyString, wxFileSelectorDefaultWildcardStr,
						wxFD_OPEN | wxFD_FILE_MUST_EXIST);
	if (dialog.ShowModal() != wxID_OK || !EndsProblem().empty()) return;
	wxString problem;
	const std::unique_ptr<MoleculeData> file =
		ReadMolecule(dialog.GetPath(), *parent_->GetPrefs(), problem);
	if (!file) {
		ShowMessage(problem);
		return;
	}
	const Frame * found = file->GetFrame(file->GetNumFrames() - 1);
	for (long i = file->GetNumFrames() - 1; i >= 0; i--)
		if (HasModes(*file->GetFrame(i))) {
			found = file->GetFrame(i);
			break;
		}
	if (!mmp::CanStartPath(*found) || !mmp::SameAtoms(*reactant_, *found)) {
		ShowMessage(_("The file does not have the reactant's atoms in the same order."));
		return;
	}

	parent_->StopAnimations();
	MoleculeData & data = *parent_->GetData();
	// Next to what it came from: the structure that is replaced, the guess or half way
	const Frame * const old = transitionMade_ ? transition_ : nullptr;
	long after = FrameIndex(data, old ? old : guess_);
	if (after < 0) after = (FrameIndex(data, reactant_) + FrameIndex(data, product_)) / 2;
	const Frame * const added = mmp::InsertStructure(data, after, *found);
	SetTransition(added, true);
	if (old) {
		if (guess_ == old) guess_ = nullptr;
		parent_->RemoveFrames({old});
		data.SetCurrentFrame(FrameIndex(data, added) + 1);
	}
	parent_->SetHighliteMode(false);
	parent_->ResetAllWindows();
	parent_->Dirtify();
	ShowMessage(HasModes(*added)
					? wxString(_("The structure found is a frame of this molecule now. Its "
								 "energy and orbitals stay in the file."))
					: wxString(_("The file has no normal modes. Set Up Frequencies computes them "
								 "for this structure.")));
	ShowMode();
}

void ConfirmTransitionDialog::OnUseAsTransition(wxCommandEvent & WXUNUSED(event)) {
	parent_->StopAnimations();
	SetTransition(parent_->GetData()->GetCurrentFramePtr(), false);
	ShowMessage(wxEmptyString);
	ShowState();
}

void ConfirmTransitionDialog::OnFrequencies(wxCommandEvent & WXUNUSED(event)) {
	ShowFrame(transition_);
	parent_->SetUpFrequencies();
	ShowMessage(_("Use the method and basis set of the search. Run the input, then open its "
				  "result here."));
}

void ConfirmTransitionDialog::OnAnimate(wxCommandEvent & WXUNUSED(event)) {
	if (parent_->IsModeAnimated()) {
		parent_->StopAnimations();
		return;
	}
	ShowMode();
	wxCommandEvent unused;
	parent_->menuViewAnimateMode(unused);
	if (parent_->IsModeAnimated()) animate_->SetLabel(_("Stop"));
}

void ConfirmTransitionDialog::OnClose(wxCommandEvent & WXUNUSED(event)) {
	parent_->CloseConfirmTransitionWindow();
}

void ConfirmTransitionDialog::OnCloseWindow(wxCloseEvent & WXUNUSED(event)) {
	parent_->CloseConfirmTransitionWindow();
}
