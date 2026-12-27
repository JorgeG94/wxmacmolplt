#include "inputbuilderframe.h"

#include "Globals.h"
#include "mmp_gl.h"
#include "MolDisplayWin.h"
#include "inputbuilder.h"
#include "programinputdialog.h"

#include <wx/config.h>

#include <algorithm>

namespace {

/// Where the program chosen last is remembered, and how its choices are written.
const wxChar * const kProgramKey = wxT("/InputBuilder/program");
const wxChar * const kProgramValues[] = {wxT("gamess"), wxT("metalquicha"), wxT("terco")};

} // namespace

InputBuilderFrame::InputBuilderFrame(MolDisplayWin * parent)
	: wxFrame(parent, wxID_ANY, _("Input Builder"), wxDefaultPosition, wxDefaultSize,
			  wxCAPTION | wxRESIZE_BORDER | wxSYSTEM_MENU | wxCLOSE_BOX | wxTAB_TRAVERSAL),
	  molecule_(parent) {
	wxBoxSizer * sizer = new wxBoxSizer(wxVERTICAL);
	wxBoxSizer * top = new wxBoxSizer(wxHORIZONTAL);
	wxPanel * bar = new wxPanel(this);
	bar->SetSizer(top);
	sizer->Add(bar, 0, wxEXPAND);
	top->Add(new wxStaticText(bar, wxID_ANY, _("Program")), 0, wxALIGN_CENTER_VERTICAL | wxALL, 6);
	wxArrayString programs;
	programs.Add(wxT("GAMESS"));
	programs.Add(wxT("metalquicha"));
	programs.Add(wxT("terco"));
	choice_ = new wxChoice(bar, wxID_ANY, wxDefaultPosition, wxDefaultSize, programs);
	top->Add(choice_, 0, wxALIGN_CENTER_VERTICAL | wxTOP | wxBOTTOM, 4);
	SetSizer(sizer);

	const wxString remembered = wxConfigBase::Get()->Read(kProgramKey, kProgramValues[kGamess]);
	int chosen = kGamess;
	for (int entry = kGamess; entry <= kTerco; ++entry)
		if (remembered == kProgramValues[entry]) chosen = entry;
	choice_->SetSelection(chosen);

	choice_->Bind(wxEVT_CHOICE, &InputBuilderFrame::OnChoice, this);
	Bind(wxEVT_CLOSE_WINDOW, &InputBuilderFrame::OnCloseWindow, this);
	Bind(wxEVT_ACTIVATE, &InputBuilderFrame::OnActivate, this);
	// Handled here: they would otherwise reach the molecule window, which has
	// its own, and close or save that.
	Bind(wxEVT_MENU, &InputBuilderFrame::OnSave, this, wxID_SAVE);
	Bind(wxEVT_MENU, &InputBuilderFrame::OnClose, this, wxID_CLOSE);
	Bind(wxEVT_UPDATE_UI, &InputBuilderFrame::OnUpdateSave, this, wxID_SAVE);
	Bind(wxEVT_UPDATE_UI, [](wxUpdateUIEvent & event) { event.Enable(true); }, wxID_CLOSE);
	for (int id : {wxID_UNDO, wxID_CUT, wxID_COPY, wxID_PASTE, wxID_SELECTALL}) {
		Bind(wxEVT_MENU, &InputBuilderFrame::OnEdit, this, id);
		Bind(wxEVT_UPDATE_UI, &InputBuilderFrame::OnUpdateEdit, this, id);
	}

	Choose(static_cast<Choice>(chosen));
	UpdateWindowTitle();
	Centre();
}

bool InputBuilderFrame::GamessShown() const { return choice_->GetSelection() == kGamess; }

template <class Builder> void InputBuilderFrame::ApplyPreset(Builder & builder) const {
	if (preset_ == Preset::SaddleSearch) builder.SetUpSaddleSearch();
	if (preset_ == Preset::Frequencies) builder.SetUpFrequencies();
}

void InputBuilderFrame::Choose(Choice choice) {
	const bool gamess = choice == kGamess;
	wxWindow * shown = nullptr;
	if (gamess_ && gamess_->IsShown()) shown = gamess_;
	if (programs_ && programs_->IsShown()) shown = programs_;

	const mmp::InputProgram program =
		choice == kTerco ? mmp::InputProgram::Terco : mmp::InputProgram::Metalquicha;
	// metalquicha and terco share a builder: nothing else changes between them.
	if (!gamess && shown && shown == programs_) {
		programs_->SetProgram(program);
		return;
	}
	if (shown) (shown == gamess_ ? gamessSize_ : programsSize_) = GetSize();

	wxWindow * next = nullptr;
	if (gamess) {
		if (!gamess_) {
			gamess_ = new InputBuilderWindow(this, molecule_);
			GetSizer()->Add(gamess_, 1, wxEXPAND);
			ApplyPreset(*gamess_);
		}
		next = gamess_;
	} else {
		molecule_->StopAnimations(); // the input takes the geometry at rest
		if (!programs_) {
			programs_ = new ProgramInputDialog(this, molecule_, program);
			GetSizer()->Add(programs_, 1, wxEXPAND);
			ApplyPreset(*programs_);
		} else {
			programs_->SetProgram(program);
		}
		next = programs_;
	}

	if (shown && shown != next) shown->Hide();
	next->Show();
	SetMenus(gamess);
	Resize(gamess ? gamessSize_ : programsSize_);
}

void InputBuilderFrame::SetMenus(bool gamess) {
	wxMenuBar * menuBar = new wxMenuBar;
	wxMenu * file = new wxMenu;
	file->Append(wxID_NEW, _("&New\tCtrl+N"));
	file->Append(wxID_OPEN, _("&Open ...\tCtrl+O"));
	file->Append(wxID_SAVE, _("&Save Input ...\tCtrl+S"));
	file->Append(wxID_CLOSE, _("&Close Window\tCtrl+W"));
	file->AppendSeparator();
	file->Append(wxID_EXIT, _("&Quit\tCtrl+Q"));
	menuBar->Append(file, _("&File"));

	// The metalquicha and terco fields do their own editing from the keyboard,
	// which menu items with the same keys would take from the spin controls.
	wxMenu * edit = new wxMenu;
	if (gamess) {
		edit->Append(wxID_UNDO, _("&Undo\tCtrl+Z"));
		edit->AppendSeparator();
		edit->Append(wxID_CUT, _("Cu&t\tCtrl+X"));
	}
	edit->Append(wxID_COPY, _("&Copy\tCtrl+C"));
	if (gamess) {
		edit->Append(wxID_PASTE, _("&Paste\tCtrl+V"));
		edit->AppendSeparator();
		edit->Append(wxID_SELECTALL, _("&Select all\tCtrl+A"));
	}
	edit->AppendSeparator();
	edit->Append(wxID_PREFERENCES, _("Global Pr&eferences"));
	menuBar->Append(edit, _("&Edit"));

	wxMenu * window = new wxMenu;
	window->Append(MMP_MOLECULEDISPLAYWINDOW, _("&Molecule Display"),
				   _("The primary molecule display"));
	window->Append(MMP_BONDSWINDOW, _("&Bonds"), _("View/edit the bonding within the molecule"));
	window->Append(MMP_COORDSWINDOW, _("&Coordinates"),
				   _("View/edit cartesian or internal coordinates"));
	window->Append(MMP_ENERGYPLOTWINDOW, _("&Energy Plot"),
				   _("A plot of the energy for each geometry"));
	window->Append(MMP_FREQUENCIESWINDOW, _("&Frequencies"), _("Plot the vibrational frequencies"));
	window->Append(MMP_SPECTRAWINDOW, _("S&pectra"), _("Plot the UV-vis and NMR spectra"));
	window->Append(MMP_SURFACESWINDOW, _("&Surfaces"), _("Add/Edit/Remove various surface types"));
	window->Append(MMP_ZMATRIXCALC, _("&Z-Matrix Calculator"),
				   _("Compute bond lengths/angles or dihedrals between any set of atoms"));
	window->Append(MMP_LOCAL_PREFERENCES, _("Pr&eferences"),
				   _("Edit the preferences for this window"));
	menuBar->Append(window, _("&Subwindow"));

	wxMenu * help = new wxMenu;
	help->Append(wxID_ABOUT, _("&About MacMolPlt..."), _("Learn about MacMolPlt"));
	help->Append(wxID_HELP, _("&MacMolPlt Manual..."), _("Brief documentation"));
	menuBar->Append(help, _("&Help"));

	wxMenuBar * old = GetMenuBar();
	SetMenuBar(menuBar);
	delete old;
}

void InputBuilderFrame::Resize(wxSize wanted) {
	SetMinSize(wxDefaultSize);
	const wxSize smallest = GetSizer()->ComputeFittingWindowSize(this);
	SetMinSize(smallest);
	const wxRect screen = wxGetClientDisplayRect();
	if (!wanted.IsFullySpecified()) {
		wanted = GamessShown() ? smallest : wxSize(1000, 900);
		wanted.DecTo(screen.GetSize());
	}
	wanted.IncTo(smallest);
	SetSize(wanted);
	Layout();
	if (!IsShown()) return;
	// A window that grew is moved back onto the screen, its top left first.
	wxPoint at = GetPosition();
	at.x = std::max(screen.x, std::min(at.x, screen.x + screen.width - wanted.x));
	at.y = std::max(screen.y, std::min(at.y, screen.y + screen.height - wanted.y));
	if (at != GetPosition()) Move(at);
}

void InputBuilderFrame::GamessFitted() {
	// While it is being made it is not yet ours to size; Choose does that.
	// The size it has is kept, and grows only for content that no longer fits.
	if (gamess_ && GamessShown()) Resize(GetSize());
}

void InputBuilderFrame::FrameChanged() {
	if (programs_) programs_->FrameChanged();
}

void InputBuilderFrame::SetUpSaddleSearch() {
	preset_ = Preset::SaddleSearch;
	if (gamess_) ApplyPreset(*gamess_);
	if (programs_) ApplyPreset(*programs_);
}

void InputBuilderFrame::SetUpFrequencies() {
	preset_ = Preset::Frequencies;
	if (gamess_) ApplyPreset(*gamess_);
	if (programs_) ApplyPreset(*programs_);
}

void InputBuilderFrame::UpdateWindowTitle() {
	SetTitle(molecule_->GetTitle() + wxT(" ") + _("Input Builder"));
	// A new title means the file may have a new name.
	if (programs_) programs_->FileNameChanged();
}

bool InputBuilderFrame::ConfirmClose(bool canVeto) {
	return !programs_ || programs_->ConfirmClose(canVeto);
}

void InputBuilderFrame::OnChoice(wxCommandEvent & WXUNUSED(event)) {
	const int chosen = choice_->GetSelection();
	if (chosen < kGamess || chosen > kTerco) return;
	wxConfigBase::Get()->Write(kProgramKey, wxString(kProgramValues[chosen]));
	wxConfigBase::Get()->Flush();
	Choose(static_cast<Choice>(chosen));
}

void InputBuilderFrame::OnSave(wxCommandEvent & event) {
	if (GamessShown())
		gamess_->OnWritefilebuttonClick(event);
	else
		programs_->SaveInput();
}

void InputBuilderFrame::OnEdit(wxCommandEvent & event) {
	// In a text field the field is meant.
	if (wxTextEntry * entry = dynamic_cast<wxTextEntry *>(FindFocus())) {
		switch (event.GetId()) {
			case wxID_UNDO:
				entry->Undo();
				return;
			case wxID_CUT:
				entry->Cut();
				return;
			case wxID_PASTE:
				entry->Paste();
				return;
			case wxID_SELECTALL:
				entry->SelectAll();
				return;
			default:
				// Without a selection, metalquicha and terco copy the file.
				if (GamessShown() || entry->CanCopy()) {
					entry->Copy();
					return;
				}
		}
	}
	if (!GamessShown() && event.GetId() == wxID_COPY)
		programs_->CopyPreview();
	else
		event.Skip(); // to the molecule window, as from its other subwindows
}

void InputBuilderFrame::OnClose(wxCommandEvent & WXUNUSED(event)) {
	if (ConfirmClose(true)) molecule_->CloseInputBuilderWindow();
}

void InputBuilderFrame::OnUpdateSave(wxUpdateUIEvent & event) {
	event.Enable(GamessShown() || (programs_ && programs_->CanSave()));
}

void InputBuilderFrame::OnUpdateEdit(wxUpdateUIEvent & event) {
	if (!GamessShown() || dynamic_cast<wxTextEntry *>(FindFocus()))
		event.Enable(true);
	else
		event.Skip();
}

void InputBuilderFrame::OnCloseWindow(wxCloseEvent & event) {
	if (ConfirmClose(event.CanVeto()))
		molecule_->CloseInputBuilderWindow();
	else
		event.Veto();
}

void InputBuilderFrame::OnActivate(wxActivateEvent & event) {
	if (event.GetActive() && GamessShown()) molecule_->StopAnimations();
	event.Skip();
}
