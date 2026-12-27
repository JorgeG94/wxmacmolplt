#include "Globals.h"
#include "mmp_gl.h"

#include "wx/wxprec.h"

#include "wx/wx.h"

#include "Frame.h"
#include "Log.h"
#include "MolDisplayWin.h"
#include "MoleculeData.h"
#include "Progress.h"
#include "SurfaceTypes.h"
#include "WxCoreConvert.h"
#include "orbitalsdialog.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <new>
#include <string>

namespace {

enum Column { kNumber, kName, kOccupation, kEnergy, kSymmetry };

const double kHartreeInElectronVolts = 27.211386;

/// The label of the surface the window draws, which tells it from the user's own
/// surfaces when the window or a CML file is opened again.
const char * const kSurfaceLabel = "Orbitals window";

/// The slider covers these isovalues evenly on a logarithmic scale.
const double kLowestIsovalue = 0.005, kHighestIsovalue = 0.5;
const int kSliderSteps = 200;

int SliderPosition(double isovalue) {
	const double fraction =
		std::log(isovalue / kLowestIsovalue) / std::log(kHighestIsovalue / kLowestIsovalue);
	return static_cast<int>(std::lround(kSliderSteps * std::clamp(fraction, 0.0, 1.0)));
}

double SliderIsovalue(int position) {
	return kLowestIsovalue * std::pow(kHighestIsovalue / kLowestIsovalue,
									  static_cast<double>(position) / kSliderSteps);
}

} // namespace

class OrbitalsDialog::List : public wxListCtrl {
public:
	List(wxWindow * parent, const OrbitalsDialog & owner)
		: wxListCtrl(parent, wxID_ANY, wxDefaultPosition, wxSize(440, 300),
					 wxLC_REPORT | wxLC_VIRTUAL | wxLC_SINGLE_SEL),
		  owner_(owner) {
		empty_.SetTextColour(wxSystemSettings::GetColour(wxSYS_COLOUR_GRAYTEXT));
	}

private:
	wxString OnGetItemText(long item, long column) const override {
		return owner_.RowText(item, column);
	}
	/// Empty orbitals are gray.
	wxItemAttr * OnGetItemAttr(long item) const override {
		const std::size_t level = owner_.LevelOf(item);
		if (level >= owner_.levels_.levels.size()) return nullptr;
		const std::optional<double> & occupation = owner_.levels_.levels[level].occupation;
		return occupation && *occupation < 0.01 ? &empty_ : nullptr;
	}

	const OrbitalsDialog & owner_;
	mutable wxItemAttr empty_; ///< wx wants a pointer to change from a const method
};

OrbitalsDialog::OrbitalsDialog(MolDisplayWin * parent)
	: wxFrame(parent, wxID_ANY, _("Orbitals"), wxDefaultPosition, wxDefaultSize,
			  wxCAPTION | wxRESIZE_BORDER | wxSYSTEM_MENU | wxCLOSE_BOX),
	  parent_(parent) {
	CreateMenus();
	CreateControls();
	Bind(wxEVT_CLOSE_WINDOW, &OrbitalsDialog::OnCloseWindow, this);
	Bind(wxEVT_ACTIVATE, &OrbitalsDialog::OnActivate, this);
	UpdateWindowTitle();
	FrameChanged();
	Fit();
	SetMinSize(GetSize());

	// Beside the molecule, where it does not cover the orbital, if there is room.
	const wxRect molecule = parent->GetRect(), screen = wxGetClientDisplayRect();
	const int right = molecule.GetRight() + 10;
	if (right + GetSize().x <= screen.GetRight())
		SetPosition(wxPoint(right, molecule.y));
	else
		Centre();

	if (!FindSurface() && levels_.start) {
		SelectRow(RowOf(*levels_.start));
		drawPending_ = true;
		CallAfter(&OrbitalsDialog::DrawSelected);
	}
}

void OrbitalsDialog::CreateMenus() {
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
	window->Append(MMP_SURFACESWINDOW, _("&Surfaces"));
	menuBar->Append(window, _("&Subwindow"));
	SetMenuBar(menuBar);

	Bind(wxEVT_MENU, &OrbitalsDialog::OnClose, this, wxID_CLOSE);
}

void OrbitalsDialog::CreateControls() {
	panel_ = new wxPanel(this);
	wxBoxSizer * outer = new wxBoxSizer(wxVERTICAL);
	panel_->SetSizer(outer);

	wxBoxSizer * sets = new wxBoxSizer(wxHORIZONTAL);
	setLabel_ = new wxStaticText(panel_, wxID_ANY, _("Orbitals"));
	setChoice_ = new wxChoice(panel_, wxID_ANY);
	sets->Add(setLabel_, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 8);
	sets->Add(setChoice_, 1, wxALIGN_CENTER_VERTICAL);
	outer->Add(sets, 0, wxEXPAND | wxLEFT | wxRIGHT | wxTOP, 10);
	const wxString spins[] = {_("Alpha"), _("Beta")};
	spinBox_ = new wxRadioBox(panel_, wxID_ANY, _("Spin"), wxDefaultPosition, wxDefaultSize, 2,
							  spins, 1, wxRA_SPECIFY_ROWS);
	outer->Add(spinBox_, 0, wxLEFT | wxRIGHT | wxTOP, 10);

	list_ = new List(panel_, *this);
	list_->AppendColumn(_("#"), wxLIST_FORMAT_LEFT, 50);
	list_->AppendColumn(wxEmptyString, wxLIST_FORMAT_LEFT, 90);
	list_->AppendColumn(_("Occupation"), wxLIST_FORMAT_RIGHT, 95);
	list_->AppendColumn(_("Energy (Hartree)"), wxLIST_FORMAT_RIGHT, 130);
	outer->Add(list_, 1, wxEXPAND | wxALL, 10);
	gapText_ = new wxStaticText(panel_, wxID_ANY, wxEmptyString);
	outer->Add(gapText_, 0, wxLEFT | wxRIGHT | wxBOTTOM, 10);

	wxBoxSizer * steps = new wxBoxSizer(wxHORIZONTAL);
	const auto button = [this, steps](const wxString & name, const wxString & tip) {
		wxButton * result = new wxButton(panel_, wxID_ANY, name);
		result->SetToolTip(tip);
		steps->Add(result, 1, wxRIGHT, 4);
		return result;
	};
	previousButton_ = button(_("Previous"), _("The next orbital down in energy"));
	homoButton_ = button(_("HOMO"), _("The highest occupied orbital"));
	lumoButton_ = button(_("LUMO"), _("The lowest empty orbital"));
	nextButton_ = button(_("Next"), _("The next orbital up in energy"));
	outer->Add(steps, 0, wxEXPAND | wxLEFT | wxRIGHT | wxBOTTOM, 10);

	wxBoxSizer * isovalue = new wxBoxSizer(wxHORIZONTAL);
	isovalueSlider_ = new wxSlider(panel_, wxID_ANY, 0, 0, kSliderSteps);
	isovalueSlider_->SetToolTip(_("Lower values draw a larger surface"));
	isovalueText_ = new wxTextCtrl(panel_, wxID_ANY, wxEmptyString, wxDefaultPosition,
								   wxSize(80, wxDefaultCoord), wxTE_PROCESS_ENTER);
	isovalue->Add(new wxStaticText(panel_, wxID_ANY, _("Isovalue")), 0, wxALIGN_CENTER_VERTICAL);
	isovalue->Add(isovalueSlider_, 1, wxALIGN_CENTER_VERTICAL | wxLEFT | wxRIGHT, 8);
	isovalue->Add(isovalueText_, 0, wxALIGN_CENTER_VERTICAL);
	outer->Add(isovalue, 0, wxEXPAND | wxLEFT | wxRIGHT | wxBOTTOM, 10);

	wxBoxSizer * look = new wxBoxSizer(wxHORIZONTAL);
	const wxString styles[] = {_("Solid"), _("Mesh")};
	styleBox_ = new wxRadioBox(panel_, wxID_ANY, _("Draw as"), wxDefaultPosition, wxDefaultSize, 2,
							   styles, 1, wxRA_SPECIFY_ROWS);
	look->Add(styleBox_, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 12);
	wxBoxSizer * checks = new wxBoxSizer(wxVERTICAL);
	showCheck_ = new wxCheckBox(panel_, wxID_ANY, _("Show orbital"));
	swapCheck_ = new wxCheckBox(panel_, wxID_ANY, _("Swap colors"));
	swapCheck_->SetToolTip(_("The sign of an orbital is arbitrary"));
	checks->Add(showCheck_, 0, wxBOTTOM, 4);
	checks->Add(swapCheck_);
	look->Add(checks, 1, wxALIGN_CENTER_VERTICAL);
	moreButton_ = new wxButton(panel_, wxID_ANY, _("More Options..."));
	moreButton_->SetToolTip(_("Colors, transparency and grid, in the Surfaces window"));
	look->Add(moreButton_, 0, wxALIGN_CENTER_VERTICAL);
	outer->Add(look, 0, wxEXPAND | wxLEFT | wxRIGHT | wxBOTTOM, 10);

	status_ = new wxStaticText(panel_, wxID_ANY, wxEmptyString);
	outer->Add(status_, 0, wxEXPAND | wxLEFT | wxRIGHT | wxBOTTOM, 10);

	wxBoxSizer * frameSizer = new wxBoxSizer(wxVERTICAL);
	frameSizer->Add(panel_, 1, wxEXPAND);
	SetSizer(frameSizer);

	list_->Bind(wxEVT_LIST_ITEM_SELECTED, &OrbitalsDialog::OnSelected, this);
	setChoice_->Bind(wxEVT_CHOICE, &OrbitalsDialog::OnSet, this);
	spinBox_->Bind(wxEVT_RADIOBOX, &OrbitalsDialog::OnSpin, this);
	previousButton_->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { GoToRow(SelectedRow() + 1); });
	nextButton_->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { GoToRow(SelectedRow() - 1); });
	homoButton_->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { GoToFrontier(0); });
	lumoButton_->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { GoToFrontier(1); });
	isovalueSlider_->Bind(wxEVT_SLIDER, &OrbitalsDialog::OnSlider, this);
	isovalueText_->Bind(wxEVT_TEXT_ENTER, &OrbitalsDialog::OnIsovalueEntered, this);
	styleBox_->Bind(wxEVT_RADIOBOX, &OrbitalsDialog::OnStyle, this);
	swapCheck_->Bind(wxEVT_CHECKBOX, &OrbitalsDialog::OnSwapColors, this);
	showCheck_->Bind(wxEVT_CHECKBOX, &OrbitalsDialog::OnShow, this);
	moreButton_->Bind(wxEVT_BUTTON,
					  [this](wxCommandEvent & event) { parent_->menuWindowSurfaces(event); });
}

void OrbitalsDialog::UpdateWindowTitle() {
	SetTitle(parent_->GetTitle() + wxT(" ") + _("Orbitals"));
}

const OrbitalRec * OrbitalsDialog::OrbitalSet() const {
	const auto & sets = parent_->GetData()->GetCurrentFramePtr()->GetOrbitalSetVector();
	const int chosen = setChoice_->GetSelection();
	if (chosen < 0 || static_cast<std::size_t>(chosen) >= sets.size()) return nullptr;
	return sets[static_cast<std::size_t>(chosen)].get();
}

Orb3DSurface * OrbitalsDialog::FindSurface() {
	Frame & frame = *parent_->GetData()->GetCurrentFramePtr();
	for (long i = 0; i < frame.GetNumSurfaces(); i++) {
		Orb3DSurface * surface = dynamic_cast<Orb3DSurface *>(frame.GetSurface(i));
		// Surfaces on all frames have an ID; changing one frame's would leave the rest behind.
		if (!surface || surface->GetSurfaceID() != 0) continue;
		if (surface->DefaultLabel() || std::string(surface->GetLabel()) != kSurfaceLabel) continue;
		return surface;
	}
	return nullptr;
}

void OrbitalsDialog::FrameChanged() {
	FillSets();
	FillLevels();
	ShowSurfaceState();
}

void OrbitalsDialog::FillSets() {
	const auto & sets = parent_->GetData()->GetCurrentFramePtr()->GetOrbitalSetVector();
	const int before = setChoice_->GetSelection();
	setChoice_->Clear();
	int first = wxNOT_FOUND;
	for (std::size_t i = 0; i < sets.size(); i++) {
		setChoice_->Append(wxString::FromUTF8(sets[i]->getOrbitalTypeText()));
		if (first == wxNOT_FOUND && sets[i]->getOrbitalType() != TypeOfOrbital::GuessOrbital)
			first = static_cast<int>(i);
	}
	int chosen = first == wxNOT_FOUND ? 0 : first;
	bool beta = spinBox_->GetSelection() == 1;
	if (before != wxNOT_FOUND) chosen = before;
	const Orb3DSurface * surface = FindSurface();
	if (surface && !surface->UseAOs() && surface->GetTargetSet() >= 0) {
		chosen = static_cast<int>(surface->GetTargetSet());
		beta = surface->UseBetaSet();
	}
	if (static_cast<std::size_t>(chosen) >= sets.size()) chosen = 0;
	if (!sets.empty()) setChoice_->SetSelection(chosen);
	spinBox_->SetSelection(beta ? 1 : 0);

	setLabel_->Show(sets.size() > 1);
	setChoice_->Show(sets.size() > 1);
}

void OrbitalsDialog::FillLevels() {
	const OrbitalRec * set = OrbitalSet();
	const bool hasBeta = set && mmp::HasBetaOrbitals(*set);
	if (!hasBeta) spinBox_->SetSelection(0);
	spinBox_->Show(hasBeta);
	levels_ = set ? mmp::LevelsOf(*set, spinBox_->GetSelection() == 1 ? mmp::OrbitalSpin::Beta
																	  : mmp::OrbitalSpin::Alpha)
				  : mmp::OrbitalLevels();

	// A column of the same label for every orbital ("A" without symmetry) says nothing.
	const std::vector<mmp::OrbitalLevel> & levels = levels_.levels;
	const bool symmetries =
		std::any_of(levels.begin(), levels.end(), [&](const mmp::OrbitalLevel & level) {
			return level.symmetry != levels.front().symmetry;
		});
	if (symmetries && !hasSymmetries_)
		list_->AppendColumn(_("Symmetry"), wxLIST_FORMAT_LEFT, 90);
	else if (!symmetries && hasSymmetries_)
		list_->DeleteColumn(kSymmetry);
	hasSymmetries_ = symmetries;

	selecting_ = true;
	list_->SetItemCount(static_cast<long>(levels.size()));
	selecting_ = false;
	list_->Refresh();

	if (levels.empty())
		gapText_->SetLabel(_("This frame has no molecular orbitals."));
	else if (levels_.gap)
		gapText_->SetLabel(wxString::Format(_("HOMO-LUMO gap: %.3f Hartree (%.2f eV)"),
											*levels_.gap, *levels_.gap * kHartreeInElectronVolts));
	else
		gapText_->SetLabel(wxEmptyString);

	const auto hasFrontier = [&](int frontier) {
		return std::any_of(levels.begin(), levels.end(), [frontier](const mmp::OrbitalLevel & l) {
			return l.frontier == frontier;
		});
	};
	homoButton_->Enable(hasFrontier(0));
	lumoButton_->Enable(hasFrontier(1));
	previousButton_->Enable(!levels.empty());
	nextButton_->Enable(!levels.empty());
	panel_->Layout();
}

void OrbitalsDialog::ShowSurfaceState() {
	const Orb3DSurface * surface = FindSurface();
	for (wxWindow * control : std::initializer_list<wxWindow *>{
			 isovalueSlider_, isovalueText_, styleBox_, swapCheck_, showCheck_, moreButton_})
		control->Enable(surface != nullptr);
	long row = -1;
	if (surface) {
		isovalueSlider_->SetValue(SliderPosition(surface->GetContourValue()));
		isovalueText_->ChangeValue(wxString::Format(wxT("%.3f"), surface->GetContourValue()));
		styleBox_->SetSelection(surface->SolidSurface() ? 0 : 1);
		swapCheck_->SetValue(surface->GetPhaseChange());
		showCheck_->SetValue(surface->GetVisibility());
		if (!surface->UseAOs() && surface->GetTargetSet() == setChoice_->GetSelection() &&
			surface->UseBetaSet() == (spinBox_->GetSelection() == 1)) {
			for (std::size_t i = 0; i < levels_.levels.size(); i++)
				if (levels_.levels[i].index == surface->GetTargetOrb()) row = RowOf(i);
		}
	}
	SelectRow(row);
	ShowStatus(surface);
}

void OrbitalsDialog::ShowStatus(const Orb3DSurface * surface) {
	wxString text;
	if (surface && surface->GetVisibility() && surface->GridAvailable() &&
		surface->GetContourValue() >= surface->GetGridMax())
		text = wxString::Format(_("Nothing to draw: the orbital reaches only %.3f. "
								  "Lower the isovalue."),
								surface->GetGridMax());
	if (status_->GetLabel() != text) status_->SetLabel(text);
}

long OrbitalsDialog::RowOf(std::size_t level) const {
	return static_cast<long>(levels_.levels.size()) - 1 - static_cast<long>(level);
}

long OrbitalsDialog::SelectedRow() const {
	return list_->GetNextItem(-1, wxLIST_NEXT_ALL, wxLIST_STATE_SELECTED);
}

void OrbitalsDialog::SelectRow(long row) {
	const long before = SelectedRow();
	if (row == before) return;
	selecting_ = true;
	const long state = wxLIST_STATE_SELECTED | wxLIST_STATE_FOCUSED;
	if (before >= 0) list_->SetItemState(before, 0, state);
	if (row >= 0 && row < list_->GetItemCount()) {
		list_->SetItemState(row, state, state);
		// Some rows around it, so that the other side of the gap shows too
		list_->EnsureVisible(std::min<long>(row + 4, list_->GetItemCount() - 1));
		list_->EnsureVisible(std::max<long>(row - 4, 0));
	}
	selecting_ = false;
}

void OrbitalsDialog::GoToFrontier(int frontier) {
	for (std::size_t i = 0; i < levels_.levels.size(); i++)
		if (levels_.levels[i].frontier == frontier) GoToRow(RowOf(i));
}

void OrbitalsDialog::GoToRow(long row) {
	if (row < 0 || row >= list_->GetItemCount()) return;
	SelectRow(row);
	DrawSelected();
}

wxString OrbitalsDialog::RowText(long row, long column) const {
	const std::size_t entry = LevelOf(row);
	if (row < 0 || entry >= levels_.levels.size()) return wxEmptyString;
	const mmp::OrbitalLevel & level = levels_.levels[entry];
	switch (column) {
		case kNumber: {
			const OrbitalRec * set = OrbitalSet();
			const long offset = set ? set->getStartingOrbitalOffset() : 0;
			return wxString::Format(wxT("%ld"), level.index + offset + 1);
		}
		case kName:
			return level.frontier ? wxString(mmp::FrontierName(*level.frontier)) : wxString();
		case kOccupation:
			if (!level.occupation) return wxT("-");
			return std::fabs(*level.occupation - std::round(*level.occupation)) < 0.0005
					   ? wxString::Format(wxT("%.0f"), std::fabs(*level.occupation))
					   : wxString::Format(wxT("%.3f"), *level.occupation);
		case kEnergy:
			return level.energy ? wxString::Format(wxT("%.3f"), *level.energy) : wxString(wxT("-"));
		case kSymmetry:
			return wxString::FromUTF8(level.symmetry.c_str());
		default:
			return wxEmptyString;
	}
}

void OrbitalsDialog::DrawSelected() {
	drawPending_ = false;
	const long row = SelectedRow();
	const std::size_t entry = LevelOf(row);
	if (row < 0 || entry >= levels_.levels.size()) return;
	Orb3DSurface * surface = FindSurface();
	if (!surface) {
		surface = parent_->GetData()->GetCurrentFramePtr()->AppendSurface(
			std::make_unique<Orb3DSurface>(parent_->GetPrefs()));
		surface->SetLabel(kSurfaceLabel);
		surface->UseSurfaceNormals(true); // a solid surface looks smooth
	}
	surface->SetTargetSet(setChoice_->GetSelection());
	surface->UseAOs(false);
	surface->UseSphericalHarmonics(false);
	surface->UseBetaSet(spinBox_->GetSelection() == 1);
	surface->SetTargetOrb(levels_.levels[entry].index);
	surface->SetVisibility(true); // choosing an orbital asks to see it
	Compute(*surface, true);
}

void OrbitalsDialog::Compute(Orb3DSurface & surface, bool newGrid) {
	if (surface.GetVisibility()) {
		const wxBusyCursor busy;
		std::unique_ptr<Progress> progress = Progress::Create();
		try {
			if (newGrid || !surface.GridAvailable()) {
				progress->ChangeText("Calculating the orbital...");
				progress->SetScaleFactor(0.9f);
				surface.CalculateMOGrid(parent_->GetData(), progress.get());
				progress->SetBaseValue(90);
				progress->SetScaleFactor(0.1f);
			}
			surface.Contour3DGrid(progress.get());
		} catch (const std::bad_alloc &) {
			surface.FreeGrid();
			surface.FreeContour();
			MessageAlert("There is not enough memory to draw this orbital.");
		} catch (...) {
			MMP_LOG_CAUGHT("Drawing an orbital");
			surface.FreeGrid();
			surface.FreeContour();
			MessageAlert("This orbital could not be drawn.");
		}
	} else if (newGrid) { // computed when it is shown again
		surface.FreeGrid();
		surface.FreeContour();
	}
	ShowSurfaceState();
	parent_->OrbitalSurfaceChanged();
}

void OrbitalsDialog::SetIsovalue(double value) {
	Orb3DSurface * surface = FindSurface();
	if (!surface) return;
	surface->SetContourValue(static_cast<float>(value));
	Compute(*surface, false);
}

void OrbitalsDialog::OnSelected(wxListEvent & event) {
	event.Skip();
	// Holding an arrow key down sends rows faster than they can be drawn.
	if (selecting_ || drawPending_) return;
	drawPending_ = true;
	CallAfter(&OrbitalsDialog::DrawSelected);
}

void OrbitalsDialog::OnSet(wxCommandEvent & WXUNUSED(event)) {
	FillLevels();
	SelectRow(-1);
	if (levels_.start) GoToRow(RowOf(*levels_.start));
}

void OrbitalsDialog::OnSpin(wxCommandEvent & event) { OnSet(event); }

void OrbitalsDialog::OnSlider(wxCommandEvent & WXUNUSED(event)) {
	if (isovaluePending_) return;
	isovaluePending_ = true;
	CallAfter([this] {
		isovaluePending_ = false;
		SetIsovalue(SliderIsovalue(isovalueSlider_->GetValue()));
	});
}

void OrbitalsDialog::OnIsovalueEntered(wxCommandEvent & WXUNUSED(event)) {
	double value = 0.0;
	if (isovalueText_->GetValue().ToDouble(&value) && value > 0.0)
		SetIsovalue(value);
	else
		ShowSurfaceState(); // back to the value in use
}

void OrbitalsDialog::OnStyle(wxCommandEvent & WXUNUSED(event)) {
	Orb3DSurface * surface = FindSurface();
	if (!surface) return;
	surface->SolidSurface(styleBox_->GetSelection() == 0);
	parent_->OrbitalSurfaceChanged();
}

void OrbitalsDialog::OnSwapColors(wxCommandEvent & WXUNUSED(event)) {
	Orb3DSurface * surface = FindSurface();
	if (!surface) return;
	surface->SetPhaseChange(swapCheck_->GetValue());
	Compute(*surface, true);
}

void OrbitalsDialog::OnShow(wxCommandEvent & WXUNUSED(event)) {
	Orb3DSurface * surface = FindSurface();
	if (!surface) return;
	surface->SetVisibility(showCheck_->GetValue());
	Compute(*surface, false);
}

void OrbitalsDialog::OnActivate(wxActivateEvent & event) {
	event.Skip();
	// The Surfaces window may have changed or deleted the surface.
	if (event.GetActive() && !drawPending_) ShowSurfaceState();
}

void OrbitalsDialog::OnClose(wxCommandEvent & WXUNUSED(event)) { Close(); }

void OrbitalsDialog::OnCloseWindow(wxCloseEvent & WXUNUSED(event)) {
	parent_->CloseOrbitalsWindow();
}
